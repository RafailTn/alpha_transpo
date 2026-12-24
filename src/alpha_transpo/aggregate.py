"""Replicate aggregation, matched-null empirical calibration, tissue specificity, and subfamily enrichment.

Statistical design (see README section 5 for the rationale):

* Every TE copy that enters the analysis must have exactly the same number of shuffle seeds (K);
  discovery copies and null controls are therefore summarised by the same statistic.
* A (TE, track) row is identified by scorer + track name + strand + gene + junction, so distinct
  tracks are never merged. A row missing from the Stage 2 cache in a given seed was below the
  storage floor and is counted as an effect of 0 in that seed.
* The per-TE, per-functionality test statistic is the largest replicated (sign-consistent) mean
  effect over all tracks; for local chromatin/promoter scorers only native-activating effects count.
* Strata are repeat family x catalog compartment x perturbed
  length. Discovery copies whose stratum has too few controls, or controls of clearly different
  length, are reported as not testable and are left out of every family rather than compared
  with a mismatched null.
* These are screening comparisons. Model-based selection precludes a discovery FDR claim.
  1. Group level (``group_level_tests``): stratified rank test of discovery vs. controls per
     functionality. Powerful, but only says that the group is shifted.
  2. ``empirical_hit``: exact empirical p-value of the statistic against the controls of the
     stratum + Benjamini-Hochberg FDR across all testable discovery TE x functionality tests.
     Rank validity requires exchangeability and BH requires suitable dependence; its resolution is 1 / (controls + 1), so it
     has power only with very many controls.
  3. ``tail_model_hit``: the same, but copies that exceed every control get a model-based
     p-value from a generalised-Pareto fit of the control tail (capped at 20x below the
     stratum's resolution). EXPLORATORY: not a guaranteed-valid p-value, see ``_fit_tail_model``.
* A track/tissue row of a called copy is itself called only if its own effect reaches the
  smallest copy-level statistic called in the same functionality and stratum.
"""

from __future__ import annotations

import logging
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import polars as pl
from scipy.stats import genpareto, hypergeom, norm, spearmanr

from alpha_transpo.diagnostics import atlas_sensitivity, chromosome_sensitivity
from alpha_transpo.config import (
    ALL_FUNCTIONALITIES,
    CACHE_DIR,
    RESULTS_DIR,
    build_atlas_locus_url,
    ensure_dirs,
)

logger = logging.getLogger(__name__)

# Minimum effect size (mean raw score across seeds) for a row / TE to be reported as a hit.
# Keep subthreshold tests in the BH family with adjustment input one.
MODALITY_MIN_MAGNITUDE: dict[str, float] = {
    "gene_expression": 0.10,
    "tss_promoter": 0.25,
    "chromatin_accessibility": 0.25,
    "tf_binding": 0.25,
    "histone_marks": 0.25,
    "chromatin_3d": 0.025,
    "splicing": 0.10,
    "polyadenylation": 0.10,
}

# Local chromatin/promoter scorers where a random shuffle can create a de novo motif
# (ALT > REF -> positive raw_score). Only native ACTIVATING effects (ALT < REF) are tested.
ACTIVATING_PREFERRED_FUNCTIONALITIES: frozenset[str] = frozenset(
    {"tss_promoter", "chromatin_accessibility", "tf_binding", "histone_marks"}
)

# Scorers that return an unsigned magnitude (max |difference|); no direction can be inferred.
UNSIGNED_FUNCTIONALITIES: frozenset[str] = frozenset(
    {"splicing", "chromatin_3d", "polyadenylation"}
)

NEGATIVE_CONTROL_GROUP = "negative_control"

# Columns that together identify one scored track for one TE.
TRACK_KEY_COLS: tuple[str, ...] = (
    "te_id",
    "functionality",
    "output_type_str",
    "variant_scorer",
    "biosample_name",
    "biosample_type",
    "ontology_curie",
    "gene_name",
    "gene_id",
    "gene_type",
    "histone_mark",
    "transcription_factor",
    "track_name",
    "track_strand",
    "junction",
)

_META_COLS: tuple[str, ...] = (
    "te_id",
    "pilot_group",
    "pilot_label",
    "tier5_stratum",
    "stage2_selection_reason",
    "expected_mechanism",
    "chrom",
    "start",
    "end",
    "length",
    "strand",
    "repName",
    "repClass",
    "repFamily",
    "milliDiv",
    "low_mappability_risk",
    "genomic_compartment",
    "ccre_class",
    "nearest_gene_name",
    "nearest_tss_dist",
    "n_genes_within_500kb",
)

_TABLE_NAMES: tuple[str, ...] = (
    "by_tissue_and_functionality",
    "by_functionality",
    "by_te_summary",
    "tissue_summary",
    "functionality_summary",
    "subfamily_enrichment",
)


# ----------------------------------------------------------------------------------------------
# Small statistical helpers
# ----------------------------------------------------------------------------------------------
def compute_tau(values: np.ndarray, n_total: int | None = None) -> float:
    """Yanai et al. (2005) tissue-specificity index Tau in [0, 1].

    ``values`` are per-tissue effect magnitudes. ``n_total`` is the number of tissues that were
    *measured*; tissues absent from ``values`` are treated as 0 (measured, no effect). Returns NaN
    when fewer than two tissues were measured or there is no signal at all, because specificity
    is undefined in those cases.
    """
    arr = np.abs(np.asarray(values, dtype=np.float64))
    arr = arr[~np.isnan(arr)]
    n = int(n_total) if n_total is not None else len(arr)
    if n < len(arr):
        raise ValueError(f"n_total={n} is smaller than the number of observed tissues ({len(arr)})")
    if n <= 1 or len(arr) == 0:
        return float("nan")
    vmax = float(np.max(arr))
    if vmax <= 0.0:
        return float("nan")
    return float((n - np.sum(arr / vmax)) / (n - 1))


def _bh_fdr(pvals: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR adjustment."""
    pvals = np.asarray(pvals, dtype=np.float64)
    n = len(pvals)
    if n == 0:
        return np.array([], dtype=np.float64)
    order = np.argsort(pvals)
    ranked = pvals[order]
    q = ranked * n / np.arange(1, n + 1, dtype=np.float64)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    out = np.empty(n, dtype=np.float64)
    out[order] = q
    return out


def assign_length_bins(
    perturbed_len: np.ndarray,
    is_null: np.ndarray,
    *,
    n_bins: int = 8,
    min_null_per_bin: int = 80,
) -> np.ndarray:
    """Assign each TE to a perturbed-length stratum that contains enough null controls.

    Bin edges are quantiles of the discovery copies' perturbed lengths. Adjacent bins are merged
    until every bin holds at least ``min_null_per_bin`` controls (or a single bin remains).
    """
    plen = np.asarray(perturbed_len, dtype=np.float64)
    is_null = np.asarray(is_null, dtype=bool)
    ref = plen[~is_null] if (~is_null).any() else plen
    if len(ref) == 0 or n_bins <= 1:
        return np.zeros(len(plen), dtype=np.int64)
    edges = np.unique(np.quantile(ref, np.linspace(0, 1, n_bins + 1)[1:-1]))
    bins = np.searchsorted(edges, plen, side="left")

    while True:
        labels = np.unique(bins)
        if len(labels) <= 1:
            break
        counts = np.array([int(np.sum(is_null & (bins == b))) for b in labels])
        if counts.min() >= min_null_per_bin:
            break
        i = int(np.argmin(counts))
        if i == 0:
            j = 1
        elif i == len(labels) - 1:
            j = i - 1
        else:
            j = i - 1 if counts[i - 1] <= counts[i + 1] else i + 1
        bins[bins == labels[i]] = labels[j]
    # Relabel to 0..B-1 in increasing-length order.
    _, relabelled = np.unique(bins, return_inverse=True)
    return relabelled.astype(np.int64)


# EXPLORATORY tail model for statistics beyond the resolution of the empirical null
# (Knijnenburg et al. 2009, "Fewer permutations, more accurate P-values"). The empirical p-value
# of a copy that exceeds every control of its stratum is stuck at 1 / (n + 1); only for those
# copies a generalised Pareto distribution (GPD) fitted to the control tail gives a smaller,
# MODEL-BASED p-value. Each stratum keeps its own threshold and scale (mean excess); the tail
# shape is estimated once from the standardised exceedances pooled over strata and inflated by
# GPD_SHAPE_SE_INFLATION standard errors.
#
# This is NOT a guaranteed-valid p-value. Simulations (independent review, 2026-12): for smooth
# nulls with a common tail shape it is conservative (observed/nominal false-positive ratio
# 0.15-0.75 at the floor); when the tail shape differs between strata, or the null is a mixture
# with a few very large values, it can be anti-conservative by up to the extrapolation factor
# (ratios of 2.6-6 were observed at the floor). Hits that rely on it are therefore reported
# separately ("tail_model_*" columns) and never as FDR-controlled discoveries.
GPD_TAIL_FRACTION = 0.25
GPD_MIN_BIN_TAIL = 20
GPD_MIN_POOLED_TAIL = 100
GPD_SHAPE_SE_INFLATION = 2.0
# The tail p-value of a copy is never smaller than 1 / (20 x controls in ITS OWN stratum).
GPD_MAX_EXTRAPOLATION = 20.0

TailModel = dict[str, Any]


def _bin_tail(null_sorted: np.ndarray) -> tuple[float, float, np.ndarray] | None:
    """(threshold, tail probability, exceedances) of one stratum, or None if not modellable."""
    n = len(null_sorted)
    n_exc = min(int(GPD_TAIL_FRACTION * n), int((null_sorted > 0).sum()))
    if n_exc < GPD_MIN_BIN_TAIL or n_exc >= n:
        return None
    u = 0.5 * (null_sorted[n - n_exc - 1] + null_sorted[n - n_exc])
    y = null_sorted[n - n_exc :] - u
    if (y <= 0).any() or len(np.unique(y)) < n_exc // 2:
        return None
    return float(u), n_exc / n, y


def _fit_tail_model(
    nulls: dict[Any, np.ndarray], *, min_pooled: int = GPD_MIN_POOLED_TAIL
) -> TailModel | None:
    """Fit the pooled-shape GPD tail model to the sorted null values of every stratum.

    The shape is inflated by ``GPD_SHAPE_SE_INFLATION`` asymptotic standard errors before the scale is re-estimated, so
    estimation uncertainty errs towards a HEAVIER null tail (larger, conservative p-values).
    Returns None when the tail cannot be modelled; callers then keep the empirical p-value.
    """
    per_bin: dict[Any, tuple[float, float, float, float]] = {}
    pooled: list[np.ndarray] = []
    for b, vals in nulls.items():
        t = _bin_tail(vals)
        if t is None:
            continue
        u, tail_prob, y = t
        mean_excess = float(y.mean())
        per_bin[b] = (u, tail_prob, mean_excess, 1.0 / (GPD_MAX_EXTRAPOLATION * len(vals)))
        pooled.append(y / mean_excess)
    if not pooled:
        return None
    r = np.concatenate(pooled)
    if len(r) < min_pooled:
        return None
    try:
        shape_hat, _, _ = genpareto.fit(r, floc=0.0)
        shape_hat = float(np.clip(shape_hat, -0.3, 1.0))
        se = (1.0 + max(shape_hat, 0.0)) / np.sqrt(len(r))
        shape = float(min(1.0, shape_hat + GPD_SHAPE_SE_INFLATION * se))
        _, _, scale = genpareto.fit(r, fc=shape, floc=0.0)
    except Exception:  # noqa: BLE001 - numerical failure -> fall back to the empirical p
        return None
    if not np.isfinite(scale) or scale <= 0:
        return None
    return {
        "bins": per_bin,
        "shape": shape,
        "scale": float(scale),
    }


def _tail_p(x: float, b: Any, model: TailModel | None) -> float | None:
    if model is None or b not in model["bins"]:
        return None
    u, tail_prob, mean_excess, p_floor = model["bins"][b]
    if x <= u:
        return None
    sf = float(genpareto.sf((x - u) / mean_excess, model["shape"], loc=0.0, scale=model["scale"]))
    return max(tail_prob * sf, p_floor)


def empirical_pvalues(
    stat: np.ndarray, is_null: np.ndarray, bins: np.ndarray
) -> dict[str, np.ndarray]:
    """One-sided p-values of ``stat`` against the null controls in the same bin.

    Returned arrays (aligned with ``stat``):

    * ``p``: the empirical p-value, exact under exchangeability of a copy with the controls of
      its bin. Discovery copies: (1 + #{null >= x}) / (n_null + 1). Null copies: leave-one-out
      (each control against the other controls). A statistic of exactly 0 always gets p = 1.
    * ``p_tail``: equal to ``p`` except for copies that exceed EVERY control of their bin, where
      the exploratory GPD tail model (see ``_fit_tail_model``) supplies a model-based value in
      [1 / (20 n), 1 / (n + 1)]. For controls the model is refitted without the control itself.
    * ``used_tail``: where ``p_tail`` came from the model.
    * ``tail_available``: whether the bin has a tail model at all (if not, 1 / (n + 1) is the
      smallest value either p can take).
    * ``exceeds_all``: the statistic is positive and larger than every (other) control.
    * ``null_median`` / ``null_mad_sd``: location and robust scale of the bin's controls.
    """
    stat = np.asarray(stat, dtype=np.float64)
    is_null = np.asarray(is_null, dtype=bool)
    bins = np.asarray(bins)
    n_all = len(stat)
    p = np.ones(n_all, dtype=np.float64)
    used = np.zeros(n_all, dtype=bool)
    exceeds = np.zeros(n_all, dtype=bool)
    avail = np.zeros(n_all, dtype=bool)
    med = np.zeros(n_all, dtype=np.float64)
    mad_sd = np.full(n_all, np.nan, dtype=np.float64)

    nulls: dict[Any, np.ndarray] = {}
    for b in np.unique(bins):
        vals = np.sort(stat[(bins == b) & is_null])
        if len(vals) == 0:
            continue
        nulls[b] = vals
        m = float(np.median(vals))
        med[bins == b] = m
        mad_sd[bins == b] = 1.4826 * float(np.median(np.abs(vals - m)))

    for b, vals in nulls.items():
        n = len(vals)
        idx = np.flatnonzero(bins == b)
        x = stat[idx]
        loo = is_null[idx]
        n_ge = n - np.searchsorted(vals, x, side="left")
        n_other = np.where(loo, n - 1, n)
        n_ge_other = np.where(loo, n_ge - 1, n_ge)
        pe = np.where(n_other > 0, (n_ge_other + 1.0) / (n_other + 1.0), 1.0)
        p[idx] = np.where(x <= 0.0, 1.0, np.clip(pe, 0.0, 1.0))
        exceeds[idx] = (n_ge_other == 0) & (x > 0.0) & (n_other > 0)
    p_tail = p.copy()

    shared = _fit_tail_model(nulls) if nulls else None
    if shared is not None:
        avail = np.isin(bins, list(shared["bins"].keys()))
    for i in np.flatnonzero(exceeds):
        b = bins[i]
        if is_null[i]:
            vals = nulls[b]
            j = int(np.searchsorted(vals, stat[i], side="left"))
            # One fewer control must not switch the model off for the leave-one-out refit.
            model = _fit_tail_model(
                {**nulls, b: np.delete(vals, j)}, min_pooled=GPD_MIN_POOLED_TAIL - 2
            )
        else:
            model = shared
        pt = _tail_p(float(stat[i]), b, model)
        if pt is None:
            continue
        p_tail[i] = min(pt, p[i])
        used[i] = True
    return {
        "p": p,
        "p_tail": p_tail,
        "used_tail": used,
        "tail_available": avail,
        "exceeds_all": exceeds,
        "null_median": med,
        "null_mad_sd": mad_sd,
    }


def stratified_exact_enrichment(
    in_group: np.ndarray, hit: np.ndarray, strata: np.ndarray
) -> tuple[float, float, int]:
    """Exact one-sided stratified (conditional, Cochran-Mantel-Haenszel-type) enrichment test.

    Under the null, the number of hits inside the group in each stratum is hypergeometric given
    the stratum margins; the total is the convolution of those distributions.
    Returns (p_value for observed >= expected, expected hits, observed hits).
    """
    in_group = np.asarray(in_group, dtype=bool)
    hit = np.asarray(hit, dtype=bool)
    strata = np.asarray(strata)
    pmf = np.array([1.0])
    expected = 0.0
    observed = 0
    for s in np.unique(strata[in_group]):
        m = strata == s
        n_total = int(m.sum())
        k_hits = int((m & hit).sum())
        n_grp = int((m & in_group).sum())
        observed += int((m & in_group & hit).sum())
        expected += n_grp * k_hits / n_total
        support = np.arange(0, n_grp + 1)
        pmf = np.convolve(pmf, hypergeom.pmf(support, n_total, k_hits, n_grp))
    p_val = float(np.clip(pmf[observed:].sum(), 0.0, 1.0))
    return p_val, float(expected), int(observed)


def _ccre_stratum(ccre_class: pd.Series) -> pd.Series:
    """Collapse ENCODE cCRE classes into coarse strata for stratified enrichment tests."""
    s = ccre_class.fillna("none").astype(str)
    out = pd.Series("other_cCRE", index=s.index, dtype=object)
    out[s == "none"] = "none"
    out[s.str.contains("PLS")] = "PLS"
    out[s.str.contains("pELS")] = "pELS"
    out[s.str.contains("dELS")] = "dELS"
    out[s.str.contains("CTCF")] = "CTCF"
    return out


def compute_subfamily_enrichment(by_func: pd.DataFrame) -> pd.DataFrame:
    """Per-subfamily hit enrichment per functionality.

    Uses an exact test stratified by cCRE class x null stratum (context x length), because these strongly
    affect the hit rate and are unevenly distributed across subfamilies. BH FDR is applied over
    every (functionality, subfamily) with >= 3 tested copies, including subfamilies with no hits.
    """
    if by_func.empty or "repName" not in by_func.columns:
        return pd.DataFrame()

    df = by_func.copy()
    if "pilot_group" in df.columns:
        df = df[df["pilot_group"] != NEGATIVE_CONTROL_GROUP]
    if df.empty:
        return pd.DataFrame()
    ccre = _ccre_stratum(df["ccre_class"]) if "ccre_class" in df.columns else "all"
    if "testable" in df.columns:
        df = df[df["testable"]]
        if df.empty:
            return pd.DataFrame()
        ccre = ccre.loc[df.index] if isinstance(ccre, pd.Series) else ccre
    strat_col = "null_stratum" if "null_stratum" in df.columns else "length_bin"
    lbin = df[strat_col].astype(str) if strat_col in df.columns else "0"
    df["_stratum"] = ccre + "|" + lbin

    rows: list[dict[str, Any]] = []
    for func, fgrp in df.groupby("functionality", sort=False):
        total_n = int(len(fgrp))
        total_hits = int(fgrp["empirical_hit"].sum())
        # A functionality with no hits is untestable: the exact test conditions on the hit totals,
        # so its p-value is 1 with certainty. Dropping such tests from the BH family depends only
        # on those margins and keeps FDR control (Tarone 1990).
        if total_hits == 0 or total_n == 0:
            continue
        base_rate = total_hits / total_n
        hit = fgrp["empirical_hit"].to_numpy(dtype=bool)
        strata = fgrp["_stratum"].to_numpy()
        rep = fgrp["repName"].to_numpy()

        for (rep_name, rep_class, rep_family), sgrp in fgrp.groupby(
            ["repName", "repClass", "repFamily"], sort=False
        ):
            n_sub = int(len(sgrp))
            if n_sub < 3:
                continue
            p_val, expected, k_hits = stratified_exact_enrichment(rep == rep_name, hit, strata)
            top_row = sgrp.sort_values("scoring_magnitude", ascending=False).iloc[0]
            rows.append(
                {
                    "functionality": str(func),
                    "repName": str(rep_name),
                    "repClass": str(rep_class),
                    "repFamily": str(rep_family),
                    "n_tested": n_sub,
                    "n_empirical_hits": k_hits,
                    "expected_hits_stratified": round(expected, 3),
                    "hit_rate": round(k_hits / n_sub, 4),
                    "baseline_hit_rate": round(base_rate, 4),
                    "enrichment_ratio": round(k_hits / expected, 2) if expected > 0 else np.nan,
                    "stratified_exact_p": float(p_val),
                    "max_empirical_z": float(sgrp["empirical_z_score"].max()),
                    "top_biosample": str(top_row["top_biosample"]),
                    "top_target_feature": str(top_row["top_target_feature"]),
                }
            )

    if not rows:
        return pd.DataFrame()
    res = pd.DataFrame(rows)
    res["fdr_q"] = _bh_fdr(res["stratified_exact_p"].to_numpy())
    return res.sort_values(["fdr_q", "stratified_exact_p"]).reset_index(drop=True)


def length_stratified_phred_percentile(
    max_phred: np.ndarray, n_snvs: np.ndarray, *, n_bins: int = 10
) -> np.ndarray:
    """Percentile (0-100) of a copy's maximum Atlas AVI Phred among copies of similar length.

    ``max_avi_phred`` is the maximum over all ~3 x length SNVs of a copy, so longer copies score
    higher by chance. Atlas Phred values are not p-values on a scale that supports an analytic
    multiple-testing correction (a Sidak correction drives almost every copy to ~0 and ends up
    ranking by shortness), so the length effect is removed empirically: copies are ranked within
    deciles of the number of SNVs scanned.
    """
    phred = np.asarray(max_phred, dtype=np.float64)
    n = np.asarray(n_snvs, dtype=np.float64)
    out = np.full(len(phred), np.nan)
    ok = np.isfinite(phred) & np.isfinite(n) & (n > 0)
    if not ok.any():
        return out
    edges = np.unique(np.quantile(n[ok], np.linspace(0, 1, n_bins + 1)[1:-1]))
    bins = np.searchsorted(edges, n, side="left")
    for b in np.unique(bins[ok]):
        m = ok & (bins == b)
        ranks = pd.Series(phred[m]).rank(method="average").to_numpy()
        out[m] = 100.0 * (ranks - 0.5) / m.sum()
    return out


# ----------------------------------------------------------------------------------------------
# Main aggregation
# ----------------------------------------------------------------------------------------------
def _context_classes(cohort: pd.DataFrame) -> np.ndarray:
    """Genomic context class per copy (same definition as ``controls.context_class_expr``)."""
    n = len(cohort)
    if "genomic_compartment" in cohort:
        return cohort["genomic_compartment"].fillna("unknown").astype(str).to_numpy()
    if "context_class" in cohort.columns:
        return cohort["context_class"].fillna("all").astype(str).to_numpy()
    return np.full(n, "all", dtype=object)


def _empty_tables() -> dict[str, pd.DataFrame]:
    return {name: pd.DataFrame() for name in _TABLE_NAMES}


def _prepare_raw(raw_df: pd.DataFrame | pl.DataFrame) -> pl.DataFrame:
    raw = raw_df if isinstance(raw_df, pl.DataFrame) else pl.from_pandas(raw_df)
    for c in TRACK_KEY_COLS:
        if c not in raw.columns:
            raw = raw.with_columns(pl.lit("").alias(c))
    str_cols = [c for c in TRACK_KEY_COLS]
    raw = raw.with_columns(
        [pl.col(c).cast(pl.String).fill_null("") for c in str_cols]
        + [
            pl.col("raw_score").cast(pl.Float64),
            pl.col("quantile_score").cast(pl.Float64),
            pl.col("rep_idx").cast(pl.Int64),
            pl.col("perturbed_len").cast(pl.Int64),
        ]
    ).filter(pl.col("raw_score").is_not_null() & pl.col("raw_score").is_not_nan())
    return raw


def aggregate_replicate_scores(
    raw_df: pd.DataFrame | pl.DataFrame,
    cohort_df: pd.DataFrame,
    *,
    stage1_summary_df: pd.DataFrame | None = None,
    n_seeds: int | None = None,
    rep_indices: Sequence[int] | None = None,
    fdr_alpha: float = 0.05,
    n_length_bins: int = 8,
    min_null_per_bin: int = 80,
    max_length_ratio: float = 1.25,
) -> dict[str, pd.DataFrame]:
    """Aggregate K-seed dinucleotide-shuffle perturbations into tissue x functionality tables.

    Only TE copies with exactly ``n_seeds`` seeds are analysed (default: the largest K present),
    so discovery copies and null controls always share the same statistic. ``rep_indices``
    restricts the analysis to explicit replicate indices (e.g. ``(1, 2, 3)`` to exclude a triage
    seed that was used to select copies); it overrides ``n_seeds``.
    """
    if raw_df is None or len(raw_df) == 0:
        return _empty_tables()

    if not 0 < fdr_alpha <= 1:
        raise ValueError("fdr_alpha must be in (0,1]")
    raw = _prepare_raw(raw_df)
    cohort_df = cohort_df.copy()
    cohort_df["te_id"] = cohort_df["te_id"].astype(str)
    raw = raw.filter(pl.col("te_id").is_in(cohort_df["te_id"].tolist()))
    if raw.height == 0:
        return _empty_tables()

    # ---- 1. Enforce a single K for every analysed copy -------------------------------------
    seeds_per_te = raw.group_by("te_id").agg(pl.col("rep_idx").n_unique().alias("k"))
    if rep_indices is not None:
        reps = sorted({int(r) for r in rep_indices})
        k_use = len(reps)
        raw = raw.filter(pl.col("rep_idx").is_in(reps))
    else:
        k_use = int(n_seeds) if n_seeds is not None else int(seeds_per_te["k"].max())
        raw = raw.filter(pl.col("rep_idx") < k_use)
    if raw.height == 0:
        return _empty_tables()
    seeds_per_te = raw.group_by("te_id").agg(
        pl.col("rep_idx").n_unique().alias("k"),
        pl.col("perturbed_len").first().alias("perturbed_len"),
    )
    keep = seeds_per_te.filter(pl.col("k") == k_use)
    n_dropped = seeds_per_te.height - keep.height
    if n_dropped:
        logger.warning(
            "Dropping %d TE copies with fewer than K=%d seeds (mixed-K analysis is not allowed).",
            n_dropped,
            k_use,
        )
    raw = raw.filter(pl.col("te_id").is_in(keep["te_id"].to_list()))
    if raw.height == 0:
        return _empty_tables()
    plen_by_te = dict(zip(keep["te_id"].to_list(), keep["perturbed_len"].to_list()))
    cohort_used = cohort_df[cohort_df["te_id"].isin(plen_by_te)].drop_duplicates("te_id")
    if k_use < 2:
        logger.warning("K=1: effects are unreplicated; sign consistency cannot be assessed.")

    # ---- 2. One row per (TE, track); a seed missing from the cache counts as effect 0 --------
    key = list(TRACK_KEY_COLS)
    n_dupe = raw.height - raw.select([*key, "rep_idx"]).n_unique()
    if n_dupe:
        logger.warning(
            "%d rows share a track key within a seed (legacy cache without full track identity); "
            "keeping the largest |score| per key.",
            n_dupe,
        )
        raw = (
            raw.with_columns(pl.col("raw_score").abs().alias("_abs"))
            .sort("_abs", descending=True)
            .unique(subset=[*key, "rep_idx"], keep="first", maintain_order=True)
            .drop("_abs")
        )

    kf = float(k_use)
    min_det = max(2, k_use - 1) if k_use >= 2 else 1
    mag_expr = pl.col("functionality").replace_strict(
        MODALITY_MIN_MAGNITUDE, default=0.10, return_dtype=pl.Float64
    )
    grouped = (
        raw.group_by(key)
        .agg(
            pl.len().alias("n_seeds_detected"),
            pl.col("raw_score").sum().alias("_sum"),
            (pl.col("raw_score") ** 2).sum().alias("_sumsq"),
            pl.col("raw_score").min().alias("min_raw_score"),
            pl.col("raw_score").max().alias("max_raw_score"),
            pl.col("quantile_score").mean().alias("mean_quantile_score"),
        )
        .with_columns((pl.col("_sum") / kf).alias("effective_mean_raw"))
        .with_columns(
            pl.col("effective_mean_raw").alias("mean_raw_score"),
            pl.col("effective_mean_raw").abs().alias("abs_mean_raw"),
            (
                ((pl.col("_sumsq") - kf * pl.col("effective_mean_raw") ** 2) / max(kf - 1.0, 1.0))
                .clip(lower_bound=0.0)
                .sqrt()
                if k_use >= 2
                else pl.lit(0.0)
            ).alias("sd_raw_score"),
            pl.lit(k_use).alias("n_seeds_run"),
            (
                (pl.col("n_seeds_detected") >= min_det)
                & ((pl.col("min_raw_score") > 0) | (pl.col("max_raw_score") < 0))
            ).alias("sign_consistent"),
            mag_expr.alias("_min_mag"),
        )
        .with_columns(
            # Rows that may contribute to the test statistic.
            (
                pl.col("sign_consistent")
                & (
                    ~pl.col("functionality").is_in(list(ACTIVATING_PREFERRED_FUNCTIONALITIES))
                    | (pl.col("effective_mean_raw") < 0)
                )
            ).alias("eligible"),
            pl.when(pl.col("functionality").is_in(list(UNSIGNED_FUNCTIONALITIES)))
            .then(pl.lit("disruptive_unsigned"))
            .when(pl.col("effective_mean_raw") < 0)
            .then(pl.lit("activating"))
            .when(pl.col("effective_mean_raw") > 0)
            .then(pl.lit("repressive_or_disruptive"))
            .otherwise(pl.lit("neutral"))
            .alias("inferred_te_effect"),
            pl.col("gene_name")
            .replace("", None)
            .fill_null(pl.col("transcription_factor").replace("", None))
            .fill_null(pl.col("histone_mark").replace("", None))
            .fill_null("")
            .alias("target_feature"),
        )
        .with_columns(
            (pl.col("eligible") & (pl.col("abs_mean_raw") >= pl.col("_min_mag"))).alias(
                "passes_magnitude_filter"
            )
        )
        .drop("_sum", "_sumsq")
    )

    # Descriptive reference panel. Cache retention does not establish assay coverage.
    n_biosamples_total = dict(
        raw.filter(pl.col("biosample_name") != "")
        .group_by("functionality")
        .agg(pl.col("biosample_name").n_unique())
        .iter_rows()
    )

    # ---- 3. Per (TE, functionality) test statistic --------------------------------------------
    elig = grouped.filter(pl.col("eligible"))
    best = (
        elig.sort("abs_mean_raw", descending=True)
        .group_by(["te_id", "functionality"], maintain_order=True)
        .agg(
            pl.col("abs_mean_raw").first().alias("scoring_magnitude"),
            pl.col("effective_mean_raw").first().alias("best_signed_mean_raw"),
            pl.col("sd_raw_score").first().alias("best_sd_raw"),
            pl.col("n_seeds_detected").first().alias("best_n_seeds_detected"),
            pl.col("mean_quantile_score").first().alias("best_quantile_score"),
            pl.col("inferred_te_effect").first().alias("inferred_te_effect"),
            pl.col("output_type_str").first().alias("top_output_type"),
            pl.col("biosample_name").first().alias("top_biosample"),
            pl.col("biosample_type").first().alias("top_biosample_type"),
            pl.col("ontology_curie").first().alias("top_ontology_curie"),
            pl.col("gene_name").first().alias("top_gene_name"),
            pl.col("target_feature").first().alias("top_target_feature"),
            pl.col("track_name").first().alias("top_track_name"),
        )
    )
    per_bio = (
        elig.filter(pl.col("biosample_name") != "")
        .group_by(["te_id", "functionality", "biosample_name"])
        .agg(pl.col("abs_mean_raw").max().alias("x"), pl.col("_min_mag").first())
        .group_by(["te_id", "functionality"])
        .agg(
            pl.len().alias("n_tissues_detected"),
            (pl.col("x") >= pl.col("_min_mag")).sum().alias("n_tissues_active"),
            pl.col("x").sum().alias("_sum_x"),
            pl.col("x").max().alias("_max_x"),
        )
    )

    grid = pd.MultiIndex.from_product(
        [cohort_used["te_id"].tolist(), list(ALL_FUNCTIONALITIES)],
        names=["te_id", "functionality"],
    ).to_frame(index=False)
    by_func = grid.merge(best.to_pandas(), on=["te_id", "functionality"], how="left").merge(
        per_bio.to_pandas(), on=["te_id", "functionality"], how="left"
    )
    for c, default in (
        ("scoring_magnitude", 0.0),
        ("best_signed_mean_raw", 0.0),
        ("best_sd_raw", 0.0),
        ("best_n_seeds_detected", 0),
        ("n_tissues_detected", 0),
        ("n_tissues_active", 0),
        ("inferred_te_effect", "neutral"),
    ):
        by_func[c] = by_func[c].fillna(default)
    for c in (
        "top_output_type",
        "top_biosample",
        "top_biosample_type",
        "top_ontology_curie",
        "top_gene_name",
        "top_target_feature",
        "top_track_name",
    ):
        by_func[c] = by_func[c].fillna("")
    for c in ("best_n_seeds_detected", "n_tissues_detected", "n_tissues_active"):
        by_func[c] = by_func[c].astype(int)

    n_tot = by_func["functionality"].map(lambda f: n_biosamples_total.get(f, 0)).astype(float)
    by_func["n_tissues_in_run"] = n_tot.astype(int)
    available = raw.select(["te_id", "functionality"]).unique().to_pandas()
    by_func["has_cached_scores"] = pd.MultiIndex.from_frame(
        by_func[["te_id", "functionality"]]).isin(pd.MultiIndex.from_frame(available))
    with np.errstate(divide="ignore", invalid="ignore"):
        tau = (n_tot - by_func["_sum_x"] / by_func["_max_x"]) / (n_tot - 1.0)
    tau = tau.where((n_tot >= 2) & (by_func["_max_x"] > 0))
    by_func["tissue_specificity_tau"] = tau.round(4)
    by_func = by_func.drop(columns=["_sum_x", "_max_x"])
    by_func["n_seeds_run"] = k_use
    by_func["perturbed_len"] = by_func["te_id"].map(plen_by_te).astype(int)
    by_func["best_abs_mean_raw"] = by_func["scoring_magnitude"]
    min_mag = by_func["functionality"].map(lambda f: MODALITY_MIN_MAGNITUDE.get(f, 0.10))
    by_func["passes_magnitude_filter"] = by_func["scoring_magnitude"] >= min_mag

    meta_cols = [c for c in _META_COLS if c in cohort_used.columns]
    meta = cohort_used[meta_cols]
    by_func = by_func.merge(meta, on="te_id", how="left")

    # ---- 4. Matched-null empirical calibration + BH FDR ---------------------------------------
    is_null_te = (
        cohort_used.set_index("te_id")["pilot_group"].eq(NEGATIVE_CONTROL_GROUP)
        if "pilot_group" in cohort_used.columns
        else pd.Series(False, index=cohort_used["te_id"])
    )
    te_ids = cohort_used["te_id"].to_numpy()
    te_is_null = is_null_te.reindex(te_ids).to_numpy(dtype=bool)
    te_plen = np.array([plen_by_te[t] for t in te_ids], dtype=np.float64)
    n_null = int(te_is_null.sum())
    has_null = n_null >= 2
    if not has_null:
        logger.warning(
            "No negative controls in the cohort: empirical p-values, FDR and hits are not computed."
        )
    elif n_null < min_null_per_bin:
        logger.warning(
            "Only %d negative controls: smallest attainable p-value is %.3f; FDR has little power.",
            n_null,
            1.0 / (n_null + 1),
        )
    te_ctx = _context_classes(cohort_used)
    family = (cohort_used["repFamily"].fillna("unknown").astype(str).to_numpy()
              if "repFamily" in cohort_used else np.full(len(te_ids), "all"))
    te_len_bin = np.zeros(len(te_ids), dtype=np.int64)
    te_stratum = np.zeros(len(te_ids), dtype=np.int64)
    if has_null:
        next_id = 0
        for ctx, fam in sorted(set(zip(te_ctx, family))):
            m = (te_ctx == ctx) & (family == fam)
            if te_is_null[m].sum() >= 2:
                lb = assign_length_bins(
                    te_plen[m], te_is_null[m], n_bins=n_length_bins, min_null_per_bin=min_null_per_bin
                )
            else:
                lb = np.zeros(int(m.sum()), dtype=np.int64)
            te_len_bin[m] = lb
            te_stratum[m] = next_id + lb
            next_id += int(lb.max()) + 1
    null_per_stratum = pd.Series(te_stratum[te_is_null]).value_counts().to_dict()
    te_testable = np.array(
        [null_per_stratum.get(int(b), 0) >= min_null_per_bin for b in te_stratum], dtype=bool
    ) & has_null
    # A stratum is also not tested when its controls are visibly mismatched on perturbed length
    # (the strongest nuisance variable after context): median length ratio outside
    # [1/max_length_ratio, max_length_ratio]. This happens when a family has too few non-cCRE
    # copies of the required length; comparing against shorter controls would be anti-conservative.
    if has_null:
        for b in np.unique(te_stratum):
            m = te_stratum == b
            d_len = te_plen[m & ~te_is_null]
            c_len = te_plen[m & te_is_null]
            if len(d_len) == 0 or len(c_len) == 0:
                te_testable[m] = False
                continue
            ratio = float(np.median(d_len)) / max(float(np.median(c_len)), 1.0)
            if ratio > max_length_ratio or ratio < 1.0 / max_length_ratio:
                te_testable[m] = False
    n_untestable = int((~te_testable & ~te_is_null).sum())
    if has_null and n_untestable:
        logger.warning(
            "%d discovery copies are in a context x length stratum with < %d controls or with "
            "length-mismatched controls and are not tested (no matched null).",
            n_untestable,
            min_null_per_bin,
        )
    bin_by_te = dict(zip(te_ids, te_stratum))
    by_func["context_class"] = by_func["te_id"].map(dict(zip(te_ids, te_ctx)))
    by_func["length_bin"] = by_func["te_id"].map(dict(zip(te_ids, te_len_bin))).astype(int)
    by_func["null_stratum"] = by_func["te_id"].map(bin_by_te).astype(int)
    by_func["testable"] = by_func["te_id"].map(dict(zip(te_ids, te_testable))).astype(bool)
    by_func["is_null_control"] = by_func["te_id"].map(dict(zip(te_ids, te_is_null))).astype(bool)

    by_func["fdr_alpha"] = fdr_alpha
    by_func["empirical_p"] = np.nan
    by_func["tail_model_p"] = np.nan
    by_func["p_from_tail_model"] = False
    by_func["tail_model_available"] = False
    by_func["exceeds_all_controls"] = False
    by_func["null_median"] = np.nan
    by_func["null_mad_sd"] = np.nan
    by_func["n_null_in_bin"] = 0
    if has_null:
        by_func["n_null_in_bin"] = (
            by_func["null_stratum"].map(null_per_stratum).fillna(0).astype(int)
        )
        for func in ALL_FUNCTIONALITIES:
            m = ((by_func["functionality"] == func) & by_func["testable"]).to_numpy()
            if not m.any():
                continue
            sub = by_func.loc[m]
            pv = empirical_pvalues(
                sub["scoring_magnitude"].to_numpy(),
                sub["is_null_control"].to_numpy(),
                sub["null_stratum"].to_numpy(),
            )
            by_func.loc[m, "empirical_p"] = pv["p"]
            by_func.loc[m, "tail_model_p"] = pv["p_tail"]
            by_func.loc[m, "p_from_tail_model"] = pv["used_tail"]
            by_func.loc[m, "tail_model_available"] = pv["tail_available"]
            by_func.loc[m, "exceeds_all_controls"] = pv["exceeds_all"]
            by_func.loc[m, "null_median"] = pv["null_median"]
            by_func.loc[m, "null_mad_sd"] = pv["null_mad_sd"]

    # Ranking score (display only; NOT used to call hits and NOT a calibrated z-score):
    # (statistic - control median) / scale, where scale is the control MAD-SD of the stratum or,
    # when that is ~0 (most controls score 0), half the effect-size floor. Its scale therefore
    # differs between strata and functionalities; use empirical_p / fdr_q for evidence.
    scale_floor = by_func["functionality"].map(lambda f: 0.5 * MODALITY_MIN_MAGNITUDE.get(f, 0.1))
    scale = np.maximum(by_func["null_mad_sd"].fillna(0.0), scale_floor)
    by_func["null_scale"] = scale
    by_func["empirical_z_score"] = (
        by_func["scoring_magnitude"] - by_func["null_median"].fillna(0.0)
    ) / scale

    # Smallest p-value a copy of this stratum can reach (empirical / with the tail model).
    n_bin = by_func["n_null_in_bin"].to_numpy(dtype=np.float64)
    with np.errstate(divide="ignore"):
        by_func["min_attainable_p"] = np.where(n_bin > 0, 1.0 / (n_bin + 1.0), np.nan)
        by_func["min_attainable_tail_model_p"] = np.where(
            by_func["tail_model_available"], 1.0 / (GPD_MAX_EXTRAPOLATION * n_bin), 1.0 / (n_bin + 1.0)
        )
    by_func.loc[~by_func["testable"], ["min_attainable_p", "min_attainable_tail_model_p"]] = np.nan

    # Two sets of calls over the same family (all testable discovery copy x functionality tests):
    #   empirical_hit   - conditional screen only. Selection and dependence matter.
    #   tail_model_hit  - BH on the model-assisted p-values: EXPLORATORY candidates only.
    disc_mask = (~by_func["is_null_control"] & by_func["testable"]).to_numpy()
    cutoffs: dict[str, float] = {}
    for p_col, q_col, hit_col in (
        ("empirical_p", "fdr_q", "empirical_hit"),
        ("tail_model_p", "tail_model_fdr_q", "tail_model_hit"),
    ):
        by_func[q_col] = np.nan
        p_cut = 0.0
        if has_null and disc_mask.any():
            # Keep every hypothesis in the family. Preserve raw ranks for diagnostics.
            p_disc = by_func[p_col].where(by_func.passes_magnitude_filter, 1.0)[disc_mask].to_numpy()
            q = _bh_fdr(p_disc)
            by_func.loc[disc_mask, q_col] = q
            if (q <= fdr_alpha).any():
                p_cut = float(p_disc[q <= fdr_alpha].max())
        sig = np.where(
            by_func["is_null_control"],
            by_func[p_col] <= p_cut,  # controls: leave-one-out p at the same cutoff
            by_func[q_col] <= fdr_alpha,
        )
        by_func[hit_col] = (
            pd.Series(sig, index=by_func.index).fillna(False).astype(bool)
            & by_func["passes_magnitude_filter"]
            & has_null
        )
        cutoffs[p_col] = p_cut
    by_func["empirical_p_cutoff"] = cutoffs["empirical_p"]
    by_func["tail_model_p_cutoff"] = cutoffs["tail_model_p"]

    # ---- 5. Track-level table (replicated rows above the effect-size floor) -------------------
    by_tf_pl = grouped.filter(pl.col("passes_magnitude_filter")).drop("_min_mag", "eligible")
    by_tf = by_tf_pl.to_pandas()
    by_tf["perturbed_len"] = by_tf["te_id"].map(plen_by_te).astype(int)
    by_tf["length_bin"] = by_tf["te_id"].map(bin_by_te).astype(int)  # null stratum id (renamed below)
    # Track-level calls: a row of a hit copy is itself a hit only if its own replicated effect
    # reaches the smallest statistic that was called at the copy level in the same functionality
    # and stratum, i.e. the row alone would have made the copy significant. (A cutoff taken from
    # a control quantile can fall below the effect-size floor and call every row.)
    parent = by_func[
        ["te_id", "functionality", "fdr_q", "tail_model_fdr_q", "null_median", "null_scale",
         "empirical_hit", "tail_model_hit"]
    ].rename(
        columns={
            "fdr_q": "te_functionality_fdr_q",
            "tail_model_fdr_q": "te_functionality_tail_model_fdr_q",
            "empirical_hit": "_parent_empirical_hit",
            "tail_model_hit": "_parent_tail_model_hit",
        }
    )
    by_tf = by_tf.merge(parent, on=["te_id", "functionality"], how="left")
    by_tf["empirical_z_score"] = (by_tf["abs_mean_raw"] - by_tf["null_median"].fillna(0.0)) / by_tf[
        "null_scale"
    ]
    for hit_col in ("empirical_hit", "tail_model_hit"):
        crit = (
            by_func[by_func[hit_col] & ~by_func["is_null_control"]]
            .groupby(["functionality", "null_stratum"])["scoring_magnitude"]
            .min()
            .rename(f"_crit_{hit_col}")
            .reset_index()
            .rename(columns={"null_stratum": "length_bin"})
        )
        by_tf = by_tf.merge(crit, on=["functionality", "length_bin"], how="left")
        by_tf[hit_col] = by_tf[f"_parent_{hit_col}"].fillna(False).astype(bool) & (
            by_tf["abs_mean_raw"] >= by_tf[f"_crit_{hit_col}"].fillna(np.inf)
        )
        by_tf = by_tf.drop(columns=[f"_parent_{hit_col}", f"_crit_{hit_col}"])
    by_tf = by_tf.rename(columns={"length_bin": "null_stratum"})
    by_tf = by_tf.drop(columns=["null_median", "null_scale"])
    by_tf = by_tf.merge(meta, on="te_id", how="left")

    # ---- 6. Per-TE summary -------------------------------------------------------------------
    te_rows: list[dict[str, Any]] = []
    rank_cols = ["tail_model_p", "empirical_z_score", "scoring_magnitude"]
    for te_id, grp in by_func.groupby("te_id", sort=False):
        ranked_f = grp.sort_values(rank_cols, ascending=[True, False, False])
        top_f = ranked_f.iloc[0]
        active_funcs = ranked_f.loc[ranked_f["passes_magnitude_filter"], "functionality"].tolist()
        emp_funcs = ranked_f.loc[ranked_f["empirical_hit"], "functionality"].tolist()
        tail_funcs = ranked_f.loc[ranked_f["tail_model_hit"], "functionality"].tolist()
        exc_funcs = ranked_f.loc[ranked_f["exceeds_all_controls"], "functionality"].tolist()
        expr_row = grp[grp["functionality"] == "gene_expression"].iloc[0]
        te_rows.append(
            {
                "te_id": te_id,
                "n_seeds_run": k_use,
                "perturbed_len": int(top_f["perturbed_len"]),
                "context_class": str(top_f["context_class"]),
                "testable": bool(top_f["testable"]),
                "top_functionality": str(top_f["functionality"]),
                "top_output_type": str(top_f["top_output_type"]),
                "top_signed_raw": float(top_f["best_signed_mean_raw"]),
                "top_abs_raw": float(top_f["scoring_magnitude"]),
                "top_empirical_z": float(top_f["empirical_z_score"]),
                "top_empirical_p": float(top_f["empirical_p"]),
                "top_tail_model_p": float(top_f["tail_model_p"]),
                "min_fdr_q": float(grp["fdr_q"].min()),
                "top_biosample": str(top_f["top_biosample"]),
                "top_ontology_curie": str(top_f["top_ontology_curie"]),
                "top_target_feature": str(top_f["top_target_feature"]),
                "top_tissue_tau": float(top_f["tissue_specificity_tau"]),
                "n_active_functionalities": len(active_funcs),
                "active_functionalities": ",".join(active_funcs),
                "n_empirical_hit_functionalities": len(emp_funcs),
                "empirical_hit_functionalities": ",".join(emp_funcs),
                "n_tail_model_hit_functionalities": len(tail_funcs),
                "tail_model_hit_functionalities": ",".join(tail_funcs),
                "min_tail_model_fdr_q": float(grp["tail_model_fdr_q"].min()),
                "n_exceeds_all_controls": len(exc_funcs),
                "exceeds_all_controls_functionalities": ",".join(exc_funcs),
                "best_rna_seq_signed_raw": float(expr_row["best_signed_mean_raw"]),
                "best_rna_seq_gene": str(expr_row["top_gene_name"]),
                "best_rna_seq_biosample": str(expr_row["top_biosample"]),
                "best_rna_seq_z": float(expr_row["empirical_z_score"]),
                "best_rna_seq_fdr_q": float(expr_row["fdr_q"]),
                "max_empirical_z": float(grp["empirical_z_score"].max()),
            }
        )

    by_te = pd.DataFrame(te_rows).merge(meta, on="te_id", how="left")
    if stage1_summary_df is not None and not stage1_summary_df.empty:
        s1_cols = [
            c
            for c in (
                "te_id",
                "max_avi_phred",
                "p95_avi_phred",
                "n_snvs_scored",
                "n_snvs_phred_ge_15",
                "n_snvs_phred_ge_20",
                "hotspot_variant",
                "top_atlas_functionality",
                "atlas_locus_url",
                "atlas_hotspot_url",
            )
            if c in stage1_summary_df.columns
        ]
        if stage1_summary_df.te_id.duplicated().any():
            raise ValueError("Duplicate Stage 1 IDs. Rebuild the summary before aggregation.")
        if "max_avi_phred" in s1_cols:
            by_func["max_avi_phred"] = by_func.te_id.map(stage1_summary_df.set_index("te_id").max_avi_phred)
        by_te = by_te.merge(
            stage1_summary_df[s1_cols].drop_duplicates("te_id"), on="te_id", how="left"
        )
    if "atlas_locus_url" not in by_te.columns:
        by_te["atlas_locus_url"] = [
            build_atlas_locus_url(str(r["chrom"]), int(r["start"]), int(r["end"]))
            for _, r in by_te.iterrows()
        ]
    by_te = by_te.sort_values(
        [
            "n_empirical_hit_functionalities",
            "n_tail_model_hit_functionalities",
            "min_tail_model_fdr_q",
            "top_tail_model_p",
            "top_abs_raw",
        ],
        ascending=[False, False, True, True, False],
        na_position="last",
    ).reset_index(drop=True)

    # ---- 7. Rollups --------------------------------------------------------------------------
    active_tf = by_tf[(by_tf.empirical_hit | by_tf.tail_model_hit) &
                      by_tf.te_id.isin(by_func.loc[disc_mask, "te_id"])]
    if not active_tf.empty:
        tissue_summary = (
            active_tf[active_tf["biosample_name"] != ""]
            .groupby(
                ["biosample_name", "ontology_curie", "biosample_type", "functionality"],
                dropna=False,
            )
            .agg(
                n_candidate_tes=("te_id", "nunique"),
                mean_abs_raw=("abs_mean_raw", "mean"),
                max_abs_raw=("abs_mean_raw", "max"),
                max_empirical_z=("empirical_z_score", "max"),
            )
            .reset_index()
            .sort_values(["n_candidate_tes", "max_empirical_z"], ascending=False)
        )
    else:
        tissue_summary = pd.DataFrame()

    func_summary = (
        by_func.groupby(
            ["functionality", "pilot_group"]
            if "pilot_group" in by_func.columns
            else ["functionality"],
            dropna=False,
        )
        .agg(
            n_tes=("te_id", "nunique"),
            n_testable=("testable", "sum"),
            n_passes_mag=("passes_magnitude_filter", "sum"),
            n_empirical_hits=("empirical_hit", "sum"),
            n_tail_model_hits=("tail_model_hit", "sum"),
            n_exceed_all_controls=("exceeds_all_controls", "sum"),
            median_abs_raw=("scoring_magnitude", "median"),
            max_abs_raw=("scoring_magnitude", "max"),
            median_tau=("tissue_specificity_tau", "median"),
            empirical_p_cutoff=("empirical_p_cutoff", "first"),
            tail_model_p_cutoff=("tail_model_p_cutoff", "first"),
        )
        .reset_index()
    )
    func_summary["hit_rate"] = func_summary["n_empirical_hits"] / func_summary["n_testable"].where(
        func_summary["n_testable"] > 0
    )

    subfamily_enrichment = compute_subfamily_enrichment(by_func)

    return {
        "by_tissue_and_functionality": by_tf.sort_values(
            ["empirical_hit", "tail_model_hit", "empirical_z_score", "abs_mean_raw"], ascending=False
        ).reset_index(drop=True),
        "by_functionality": by_func.sort_values(
            ["functionality", "tail_model_p", "scoring_magnitude"],
            ascending=[True, True, False],
        ).reset_index(drop=True),
        "by_te_summary": by_te,
        "tissue_summary": tissue_summary,
        "functionality_summary": func_summary,
        "subfamily_enrichment": subfamily_enrichment,
    }


def load_stage2_cache(cache_dir: Path, te_ids: set[str] | None = None,
                      spans: dict[str, tuple[int, int]] | None = None) -> pl.DataFrame:
    """Load per-TE Stage 2 Parquet files (optionally restricted to ``te_ids``) into one frame."""
    wanted = None
    if te_ids is not None:
        wanted = {tid.replace(":", "_").replace("/", "_") for tid in te_ids}
    frames: list[pl.DataFrame] = []
    cols = [*TRACK_KEY_COLS, "rep_idx", "raw_score", "quantile_score", "perturbed_len"]
    storage_floors = set()
    for p in sorted(cache_dir.glob("*.parquet")):
        if wanted is not None and p.stem not in wanted:
            continue
        df_p = pl.read_parquet(p)
        if df_p.height == 0:
            continue
        if "variant_scorer" not in df_p.columns or df_p["variant_scorer"].fill_null("").eq("").any():
            raise ValueError(f"{p}: missing scorer identity. Regenerate the Stage 2 cache.")
        if df_p["te_id"].n_unique() != 1 or (wanted is not None and df_p["te_id"][0] not in te_ids):
            raise ValueError(f"{p}: unexpected TE identity")
        for col in ("perturbed_start0", "perturbed_end0", "perturbed_len"):
            if col not in df_p.columns or df_p[col].n_unique() != 1:
                raise ValueError(f"{p}: missing or inconsistent {col}")
        tid = df_p["te_id"][0]
        if p.stem != tid.replace(":", "_").replace("/", "_"):
            raise ValueError(f"{p}: TE identity does not match cache name")
        if spans is not None:
            start, end = spans[tid]
            if (df_p["perturbed_start0"][0], df_p["perturbed_end0"][0],
                    df_p["perturbed_len"][0]) != (start, end, end - start):
                raise ValueError(f"{tid}: stale Stage 2 span. Rerun perturb before analysis.")
        storage_floors.update(df_p["storage_floor"].unique().to_list()
                              if "storage_floor" in df_p.columns else [0.05])
        if None in storage_floors or len(storage_floors) > 1:
            raise ValueError(f"{p}: missing or mixed storage thresholds")
        df_p = df_p.with_columns(
            [pl.lit("").alias(c) for c in TRACK_KEY_COLS if c not in df_p.columns]
        ).select(cols)
        frames.append(
            df_p.with_columns(
                [pl.col(c).cast(pl.String) for c in TRACK_KEY_COLS]
                + [
                    pl.col("rep_idx").cast(pl.Int64),
                    pl.col("raw_score").cast(pl.Float64),
                    pl.col("quantile_score").cast(pl.Float64),
                    pl.col("perturbed_len").cast(pl.Int64),
                ]
            )
        )
    return pl.concat(frames) if frames else pl.DataFrame()


def stratified_rank_test(
    stat: np.ndarray, is_null: np.ndarray, strata: np.ndarray
) -> tuple[float, float, float]:
    """Van Elteren (stratified Wilcoxon rank-sum) test of discovery vs. control statistics.

    Returns (z, two-sided p, stratum-weighted probability that a discovery copy exceeds a
    control, with ties counted 1/2). z > 0 means discovery copies score higher. Uses the
    tie-corrected normal approximation and the locally-most-powerful weights 1 / (n_stratum + 1).
    """
    stat = np.asarray(stat, dtype=np.float64)
    is_null = np.asarray(is_null, dtype=bool)
    num = var = 0.0
    auc_num = auc_den = 0.0
    for b in np.unique(strata):
        m = strata == b
        x = stat[m]
        d = ~is_null[m]
        n1, n2 = int(d.sum()), int((~d).sum())
        if n1 == 0 or n2 == 0:
            continue
        n = n1 + n2
        ranks = pd.Series(x).rank(method="average").to_numpy()
        w_stat = float(ranks[d].sum())
        _, counts = np.unique(x, return_counts=True)
        tie = float(((counts.astype(np.float64) ** 3) - counts).sum())
        v = n1 * n2 / 12.0 * ((n + 1) - tie / (n * (n - 1))) if n > 1 else 0.0
        w = 1.0 / (n + 1)
        num += w * (w_stat - n1 * (n + 1) / 2.0)
        var += w * w * v
        auc_num += n1 * ((w_stat - n1 * (n1 + 1) / 2.0) / (n1 * n2))
        auc_den += n1
    if auc_den and var <= 0:
        return float("nan"), 1.0, float(auc_num / auc_den)
    if auc_den == 0:
        return float("nan"), float("nan"), float("nan")
    z = num / np.sqrt(var)
    return float(z), float(2.0 * norm.sf(abs(z))), float(auc_num / auc_den)


def expected_strict_maxima(both: pd.DataFrame) -> float:
    """Permutation expectation for discoveries strictly above all controls, including ties.

    For a particular score, all controls must come from strictly lower ranks.
    For each possible focal discovery, draw n controls from the other N-1 scores.
    """
    total = 0.0
    for _, g in both.groupby("null_stratum"):
        n = int(g.is_null_control.sum())
        size = len(g)
        if not 0 < n < size:
            continue
        _, counts = np.unique(g.scoring_magnitude, return_counts=True)
        lower = counts.cumsum() - counts
        prob = hypergeom.pmf(n, size - 1, lower, n)
        total += (size - n) / size * float(counts @ prob)
    return total


def group_level_tests(by_func: pd.DataFrame) -> pd.DataFrame:
    """Per functionality: do the testable discovery copies, AS A GROUP, differ from controls?

    Complements the per-copy calls, which need a statistic beyond nearly every control of a
    stratum. Rows are given for all tested discovery copies and separately for those with and
    without cCRE overlap: controls never overlap a cCRE, so only the ``non_cCRE`` rows compare
    like with like on that annotation; the ``cCRE`` rows mostly measure "cCRE-overlapping,
    Atlas-selected copies score higher than typical non-cCRE copies", which is expected.

    ``n_exceed_all_controls`` counts tests whose statistic is larger than every control of the
    stratum; ``expected_exceed_all`` is its expectation under exchangeability.
    """
    if by_func.empty or "testable" not in by_func.columns:
        return pd.DataFrame()
    df = by_func[by_func["testable"]]
    has_ccre = "ccre_class" in df.columns
    rows: list[dict[str, Any]] = []
    for func, g in df.groupby("functionality"):
        pool = g[g["is_null_control"]]
        d_all = g[~g["is_null_control"]]
        subsets: list[tuple[str, pd.DataFrame]] = [("all", d_all)]
        if has_ccre:
            is_ccre = d_all["ccre_class"].fillna("none").ne("none")
            subsets += [("cCRE", d_all[is_ccre]), ("non_cCRE", d_all[~is_ccre])]
        for name, d in subsets:
            c = pool[pool.null_stratum.isin(d.null_stratum)]
            if len(d) < 10 or c.empty:
                continue
            both = pd.concat([d, c])
            z, p, auc = stratified_rank_test(
                both["scoring_magnitude"].to_numpy(),
                both["is_null_control"].to_numpy(),
                both["null_stratum"].to_numpy(),
            )
            lo, hi = chromosome_sensitivity(both)
            rows.append(
                {
                    "functionality": func,
                    "discovery_subset": name,
                    "leave_chrom_out_auc_min": lo,
                    "leave_chrom_out_auc_max": hi,
                    "n_discovery_tested": len(d),
                    "n_controls": len(c),
                    "prob_discovery_exceeds_control": round(auc, 4),
                    "van_elteren_z": round(z, 3),
                    "van_elteren_p_two_sided": p,
                    "frac_discovery_p_le_0.05": round(float((d["empirical_p"] <= 0.05).mean()), 4),
                    "frac_controls_p_le_0.05": round(float((c["empirical_p"] <= 0.05).mean()), 4),
                    "n_exceed_all_controls": int(d["exceeds_all_controls"].sum()),
                    "expected_exceed_all": round(expected_strict_maxima(both), 2),
                    "n_empirical_fdr_hits": int(d["empirical_hit"].sum()),
                    "n_tail_model_candidates": int(d["tail_model_hit"].sum()),
                }
            )
    res = pd.DataFrame(rows)
    if not res.empty:
        res["bh_q"] = _bh_fdr(res["van_elteren_p_two_sided"].fillna(1.0).to_numpy())
    return res


def null_calibration_table(by_func: pd.DataFrame) -> pd.DataFrame:
    """Per functionality x null stratum: how well are controls matched, and what was called?

    * ``median_*_controls`` vs ``median_*_discovery`` and ``*_rho_in_controls`` (Spearman
      correlation of the covariate with the statistic among controls) show residual confounding
      inside a stratum: a covariate matters when it is both imbalanced and correlated.
      Subfamily composition and Atlas score are NOT matched and are not shown here.
    * ``control_p_le_*`` are leave-one-out p-values of controls among controls. They check the
      p-value machinery (close to or below the nominal level; below it when many controls score
      exactly 0) but, by construction, they CANNOT detect a discovery/control mismatch.
    * ``min_attainable_p`` / ``min_attainable_tail_model_p``: the smallest p-value a copy of the
      stratum can get; compare with ``bh_single_test_threshold`` (alpha / number of tests in the
      family) to see whether an isolated hit is possible at all.
    """
    if by_func.empty or "is_null_control" not in by_func.columns:
        return pd.DataFrame()
    covs = [
        c
        for c in ("perturbed_len", "nearest_tss_dist", "n_genes_within_500kb", "milliDiv", "max_avi_phred")
        if c in by_func.columns
    ]
    n_family = int((by_func["testable"] & ~by_func["is_null_control"]).sum())
    rows: list[dict[str, Any]] = []
    keys = ["functionality", "context_class", "length_bin", "null_stratum"]
    for (func, ctx, lb, st), g in by_func.groupby(keys):
        c = g[g["is_null_control"]]
        d = g[~g["is_null_control"]]
        testable = bool(g["testable"].iloc[0])
        row: dict[str, Any] = {
            "functionality": func,
            "context_class": ctx,
            "repFamily": g.repFamily.iloc[0] if "repFamily" in g else "all",
            "length_bin": int(lb),
            "null_stratum": int(st),
            "testable": testable,
            "perturbed_len_min": float(g["perturbed_len"].min()),
            "perturbed_len_max": float(g["perturbed_len"].max()),
            "n_controls": len(c),
            "n_discovery": len(d),
            "frac_controls_nonzero": float((c["scoring_magnitude"] > 0).mean()) if len(c) else np.nan,
        }
        for cov in covs:
            row[f"median_{cov}_controls"] = float(c[cov].median()) if c[cov].notna().any() else np.nan
            row[f"median_{cov}_discovery"] = float(d[cov].median()) if d[cov].notna().any() else np.nan
            rho = np.nan
            if len(c) > 2 and c[cov].nunique() > 1 and c["scoring_magnitude"].nunique() > 1:
                rho = float(spearmanr(c[cov], c["scoring_magnitude"]).statistic)
            row[f"{cov}_rho_in_controls"] = rho
        ok = testable and len(c) > 0
        row.update(
            {
                "control_p_le_0.05": float((c["empirical_p"] <= 0.05).mean()) if ok else np.nan,
                "control_p_le_0.01": float((c["empirical_p"] <= 0.01).mean()) if ok else np.nan,
                "tail_model_available": bool(g["tail_model_available"].any()) if ok else False,
                "min_attainable_p": float(g["min_attainable_p"].min()) if ok else np.nan,
                "min_attainable_tail_model_p": float(g["min_attainable_tail_model_p"].min())
                if ok
                else np.nan,
                "bh_single_test_threshold": float(g["fdr_alpha"].iloc[0]) / n_family if n_family else np.nan,
                "discovery_exceed_all_controls": int(d["exceeds_all_controls"].sum()),
                "discovery_min_p": float(d["empirical_p"].min()) if ok and len(d) else np.nan,
                "discovery_empirical_hits": int(d["empirical_hit"].sum()),
                "discovery_tail_model_candidates": int(d["tail_model_hit"].sum()),
                "control_tail_model_calls_loo": int(c["tail_model_hit"].sum()),
            }
        )
        rows.append(row)
    return pd.DataFrame(rows)


def run_aggregation(
    cohort_path: Path,
    *,
    stage1_summary_path: Path | None = None,
    stage2_cache_dir: Path | None = None,
    output_dir: Path | None = None,
    n_seeds: int | None = 3,
    rep_indices: Sequence[int] | None = None,
    fdr_alpha: float = 0.05,
    allow_missing_short: bool = False,
    max_window_bp: int = 1500,
) -> dict[str, Path]:
    """Load cached Stage 2 Parquets, aggregate across replicates, and export separated tables."""
    ensure_dirs()
    cache_dir = stage2_cache_dir or (CACHE_DIR / "stage2_perturb")
    out_dir = output_dir or (RESULTS_DIR / "pilot")
    out_dir.mkdir(parents=True, exist_ok=True)

    cohort_df = pd.read_parquet(cohort_path)
    s1_df = None
    if stage1_summary_path:
        s1_df = (
            pl.scan_parquet(stage1_summary_path)
            .filter(pl.col("te_id").is_in(cohort_df["te_id"].astype(str).tolist()))
            .collect()
            .to_pandas()
        )

    from alpha_transpo.perturb import choose_perturbation_window

    ids = set(cohort_df.te_id)
    if len(ids) != len(cohort_df):
        raise ValueError("Duplicate cohort IDs")
    spans = None
    if s1_df is not None:
        if s1_df.te_id.duplicated().any() or (not allow_missing_short and set(s1_df.te_id) != ids):
            raise ValueError("Stage 1 must contain exactly one record per cohort ID")
        hotspots = s1_df.set_index("te_id").hotspot_pos_1based.to_dict()
        spans = {}
        for r in cohort_df.itertuples():
            pos = hotspots.get(r.te_id)
            if r.end - r.start > max_window_bp and (pd.isna(pos) or not r.start < pos <= r.end):
                raise ValueError(f"{r.te_id}: missing hotspot")
            spans[r.te_id] = choose_perturbation_window(r.start, r.end, max_window_bp=max_window_bp, hotspot_pos_1based=pos)
    raw_df = load_stage2_cache(cache_dir, ids, spans)
    if raw_df.height == 0:
        raise FileNotFoundError(f"No Stage 2 perturbation Parquets for this cohort in {cache_dir}")
    if set(raw_df["te_id"]) != ids:
        raise ValueError("Missing Stage 2 caches. Complete perturb before aggregation.")
    logger.info(
        "Loaded %d Stage 2 rows across %d TE copies.", raw_df.height, raw_df["te_id"].n_unique()
    )

    tables = aggregate_replicate_scores(
        raw_df,
        cohort_df,
        stage1_summary_df=s1_df,
        n_seeds=n_seeds,
        rep_indices=rep_indices,
        fdr_alpha=fdr_alpha,
    )

    if len(tables["by_te_summary"]) != len(ids):
        raise ValueError("Incomplete requested seed set. Complete perturb before aggregation.")
    saved: dict[str, Path] = {}
    sensitivity = atlas_sensitivity(tables["by_functionality"])
    if sensitivity.empty:
        sensitivity = pd.DataFrame(columns=["te_id", "is_null_control", "n_other_chrom", "n_avi_matched"])
    sensitivity.to_csv(out_dir / "atlas_sensitivity.tsv", sep="\t", index=False)
    saved["atlas_sensitivity"] = out_dir / "atlas_sensitivity.tsv"
    for name, tdf in tables.items():
        p_out = out_dir / f"{name}.parquet"
        tdf.to_parquet(p_out, index=False)
        tsv_df = tdf.head(20_000) if name == "by_tissue_and_functionality" else tdf
        tsv_df.to_csv(out_dir / f"{name}.tsv", sep="\t", index=False)
        saved[name] = p_out
        logger.info("Wrote %s (%d rows)", p_out, len(tdf))
    calib = null_calibration_table(tables["by_functionality"])
    if not calib.empty:
        calib.to_csv(out_dir / "null_calibration.tsv", sep="\t", index=False)
        saved["null_calibration"] = out_dir / "null_calibration.tsv"
    group = group_level_tests(tables["by_functionality"])
    if group.empty:
        group = pd.DataFrame(columns=["functionality", "discovery_subset", "n_discovery_tested",
                                      "n_controls", "van_elteren_p_two_sided", "bh_q"])
    group.to_csv(out_dir / "group_level_tests.tsv", sep="\t", index=False)
    saved["group_level_tests"] = out_dir / "group_level_tests.tsv"

    return saved
