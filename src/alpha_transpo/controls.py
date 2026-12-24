"""Matched negative-control sampling for empirical null calibration of Stage 2 perturbations.

The Stage 2 test statistic (largest replicated effect over thousands of tracks after shuffling a
TE) depends on nuisance properties that have nothing to do with the TE being regulatory:

* the number of shuffled bases (longer perturbations move every scorer more),
* the TE family / sequence composition,
* how many genes and TSSs sit inside the 1 Mb scoring window.

Controls are therefore drawn from copies of the *same repFamily* with no annotated regulatory
evidence (no ENCODE cCRE, no exon/UTR overlap, outside +-2 kb promoters), frequency-matched to the
discovery copies on perturbed length, local gene density and TSS distance. They are sampled at
random with respect to Stage 1 Atlas scores, so the null is "an unselected, presumably neutral
copy of the same family, length and neighbourhood".
"""

from __future__ import annotations

import json
import logging
from pathlib import Path

import numpy as np
import polars as pl

from alpha_transpo.config import CATALOG_DIR, ensure_dirs

logger = logging.getLogger(__name__)

NEGATIVE_CONTROL_GROUP = "negative_control"


def _bin_expr(col: str, edges: list[float], alias: str) -> pl.Expr:
    """Integer bin index of ``col`` given ascending inner ``edges`` (right-closed bins)."""
    expr = pl.lit(0, dtype=pl.Int32)
    for e in edges:
        expr = expr + (pl.col(col) > e).cast(pl.Int32)
    return expr.alias(alias)


def _inner_quantiles(values: np.ndarray, n_bins: int) -> list[float]:
    if len(values) == 0 or n_bins <= 1:
        return []
    qs = np.quantile(values, np.linspace(0, 1, n_bins + 1)[1:-1])
    return sorted({float(q) for q in qs})


def context_class_expr() -> pl.Expr:
    """Use the catalog priority assignment, including distinct UTR/exon/promoter classes."""
    return pl.col("genomic_compartment")


def build_matched_cohort(
    discovery_path: Path,
    output_path: Path,
    *,
    catalog_path: Path | None = None,
    stage1_summary_path: Path | None = None,
    n_controls: int = 800,
    max_window_bp: int = 1500,
    n_length_bins: int = 5,
    seed: int = 20261223,
    extend_cohort_path: Path | None = None,
) -> Path:
    """Write a Stage 2 cohort = discovery copies + matched negative controls.

    ``discovery_path`` may already contain rows with ``pilot_group == negative_control``; those
    legacy (unmatched) controls are dropped and replaced.

    Controls are copies of the same repFamily without cCRE overlap, frequency-matched to the
    discovery copies on exact catalog compartment,
    perturbed length, gene density and TSS distance. Context must be matched because shuffling
    any sequence inside a UTR, exon or promoter perturbs the host gene: a null drawn only from
    intronic/intergenic copies would make every genic discovery copy look exceptional.

    ``extend_cohort_path``: an existing matched cohort whose controls are kept; controls are then
    added only in the matching cells where the existing set falls short of the allocation for a
    TOTAL of ``n_controls`` (used to enlarge or re-balance the null without discarding Stage 2
    work already done).

    If ``stage1_summary_path`` is given, controls are restricted to copies that were scanned in
    Stage 1, so that the perturbation window of long controls is chosen exactly as for discovery
    copies (centred on the Atlas hotspot).
    """
    ensure_dirs()
    cat_path = catalog_path or (CATALOG_DIR / "hg38_retrotransposons.parquet")
    disc = pl.read_parquet(discovery_path)
    if "pilot_group" in disc.columns:
        disc = disc.filter(pl.col("pilot_group") != NEGATIVE_CONTROL_GROUP)
    if disc.height == 0:
        raise ValueError(f"No discovery copies in {discovery_path}")
    # Re-annotate discovery copies from the current catalog so that discovery and control
    # annotations (cCRE class, TSS distance, gene density) always come from the same build.
    cat_cols = pl.scan_parquet(cat_path).collect_schema().names()
    keep_cols = ["te_id"] + [c for c in disc.columns if c not in cat_cols]
    fresh = (
        pl.scan_parquet(cat_path)
        .filter(pl.col("te_id").is_in(disc["te_id"].to_list()))
        .collect()
    )
    if fresh.height != disc.height:
        raise ValueError("Some discovery te_ids are missing from the catalog.")
    disc = disc.select(keep_cols).join(fresh, on="te_id", how="left")
    families = sorted(disc["repFamily"].unique().to_list())

    pool = (
        pl.scan_parquet(cat_path)
        .filter(
            pl.col("repFamily").is_in(families)
            & (pl.col("ccre_class") == "none")
            & (pl.col("length") >= 80)
        )
        .collect()
    )
    pool = pool.filter(~pl.col("te_id").is_in(disc["te_id"].to_list()))
    prev_ctrl: pl.DataFrame | None = None
    if extend_cohort_path is not None:
        prev_ids = (
            pl.read_parquet(extend_cohort_path)
            .filter(pl.col("pilot_group") == NEGATIVE_CONTROL_GROUP)["te_id"]
            .to_list()
        )
        prev_ctrl = pool.filter(pl.col("te_id").is_in(prev_ids))
        pool = pool.filter(~pl.col("te_id").is_in(prev_ids))
        seed = seed + 1
    if stage1_summary_path is not None:
        scanned = (
            pl.scan_parquet(stage1_summary_path)
            .filter(pl.col("n_snvs_scored") > 0)
            .select("te_id")
            .collect()["te_id"]
        )
        pool = pool.filter(pl.col("te_id").is_in(scanned.to_list()))
    if pool.height == 0:
        raise ValueError("Empty control pool after filtering.")

    plen = pl.min_horizontal(pl.col("length"), pl.lit(max_window_bp)).alias("_plen")
    disc = disc.with_columns(plen)
    pool = pool.with_columns(plen)

    len_edges = _inner_quantiles(disc["_plen"].to_numpy(), n_length_bins)
    gene_edges = _inner_quantiles(disc["n_genes_within_500kb"].to_numpy(), 3)
    tss_edges = _inner_quantiles(disc["nearest_tss_dist"].to_numpy(), 3)
    bin_exprs = [
        context_class_expr().alias("_ctx"),
        _bin_expr("_plen", len_edges, "_lb"),
        _bin_expr("n_genes_within_500kb", gene_edges, "_gb"),
        _bin_expr("nearest_tss_dist", tss_edges, "_tb"),
    ]
    disc = disc.with_columns(bin_exprs)
    pool = pool.with_columns(bin_exprs)

    rng = np.random.default_rng(seed)
    cell_cols = ["repFamily", "_ctx", "_lb", "_gb", "_tb"]
    if prev_ctrl is not None:
        prev_ctrl = prev_ctrl.with_columns(plen).with_columns(bin_exprs)
    cells = disc.group_by(cell_cols).len().sort(cell_cols)
    # Largest-remainder allocation of n_controls proportional to discovery cell counts.
    frac = cells["len"].to_numpy() / disc.height * n_controls
    alloc = np.floor(frac).astype(int)
    for i in np.argsort(-(frac - alloc))[: n_controls - int(alloc.sum())]:
        alloc[i] += 1

    picked: list[pl.DataFrame] = []
    used: set[str] = set()
    shortfall: dict[tuple[str, str, int], int] = {}
    for cell, need in zip(cells.iter_rows(named=True), alloc):
        if prev_ctrl is not None:
            have = prev_ctrl.filter(
                (pl.col("repFamily") == cell["repFamily"])
                & (pl.col("_ctx") == cell["_ctx"])
                & (pl.col("_lb") == cell["_lb"])
                & (pl.col("_gb") == cell["_gb"])
                & (pl.col("_tb") == cell["_tb"])
            ).height
            need = int(need) - have
        if need <= 0:
            continue
        cand = pool.filter(
            (pl.col("repFamily") == cell["repFamily"])
            & (pl.col("_ctx") == cell["_ctx"])
            & (pl.col("_lb") == cell["_lb"])
            & (pl.col("_gb") == cell["_gb"])
            & (pl.col("_tb") == cell["_tb"])
        )
        take = min(int(need), cand.height)
        if take > 0:
            sel = cand[np.sort(rng.choice(cand.height, size=take, replace=False))]
            picked.append(sel)
            used.update(sel["te_id"].to_list())
        if take < need:
            k = (cell["repFamily"], cell["_ctx"], int(cell["_lb"]))
            shortfall[k] = shortfall.get(k, 0) + int(need - take)

    # Fill shortfalls from the same family, context and length bin (these have priority over
    # gene density / TSS distance).
    unfilled = 0
    for (fam, ctx, lb), need in shortfall.items():
        cand = pool.filter(
            (pl.col("repFamily") == fam)
            & (pl.col("_ctx") == ctx)
            & (pl.col("_lb") == lb)
            & ~pl.col("te_id").is_in(list(used))
        )
        take = min(need, cand.height)
        if take > 0:
            sel = cand[np.sort(rng.choice(cand.height, size=take, replace=False))]
            picked.append(sel)
            used.update(sel["te_id"].to_list())
        unfilled += need - take
    if unfilled:
        logger.warning(
            "%d requested controls could not be matched on family + context + length.", unfilled
        )

    parts = list(picked)
    if prev_ctrl is not None and prev_ctrl.height > 0:
        parts = [prev_ctrl, *parts]
    if not parts:
        raise ValueError("No controls could be sampled.")
    ctrl = pl.concat(parts)
    ctrl = ctrl[rng.permutation(ctrl.height)].with_columns(
        pl.lit(NEGATIVE_CONTROL_GROUP).alias("pilot_group"),
        (pl.lit("matched_null_") + pl.int_range(1, pl.len() + 1).cast(pl.String)).alias(
            "pilot_label"
        ),
        pl.lit("matched_null_controls").alias("tier5_stratum"),
        pl.lit("none").alias("expected_mechanism"),
        pl.lit("matched_null_control").alias("stage2_selection_reason"),
    )

    def _balance(df: pl.DataFrame) -> dict[str, float]:
        return {
            "n": int(df.height),
            "perturbed_len_median": float(df["_plen"].median()),
            "perturbed_len_mean": round(float(df["_plen"].mean()), 1),
            "n_genes_within_500kb_median": float(df["n_genes_within_500kb"].median()),
            "nearest_tss_dist_median": float(df["nearest_tss_dist"].median()),
            "milliDiv_median": float(df["milliDiv"].median()),
        }

    balance = {
        "families": families,
        "pool_size": int(pool.height),
        "unfilled_controls": int(unfilled),
        "length_bin_edges": len_edges,
        "gene_density_edges": gene_edges,
        "tss_distance_edges": tss_edges,
        "discovery": _balance(disc),
        "controls": _balance(ctrl),
        "by_context_class": {
            str(cx): {
                "discovery": int(disc.filter(pl.col("_ctx") == cx).height),
                "controls": int(ctrl.filter(pl.col("_ctx") == cx).height),
            }
            for cx in sorted(disc["_ctx"].unique().to_list())
        },
        "by_length_bin": {
            str(lb): {
                "discovery": int(disc.filter(pl.col("_lb") == lb).height),
                "controls": int(ctrl.filter(pl.col("_lb") == lb).height),
            }
            for lb in sorted(disc["_lb"].unique().to_list())
        },
    }

    drop = ["_plen", "_lb", "_gb", "_tb"]
    cohort = pl.concat(
        [d.drop(drop).drop("context_class", strict=False).rename({"_ctx": "context_class"}) for d in (disc, ctrl)],
        how="diagonal_relaxed",
    )
    if cohort["te_id"].n_unique() != cohort.height:
        raise RuntimeError("Duplicate te_id in matched cohort.")
    output_path.parent.mkdir(parents=True, exist_ok=True)
    cohort.write_parquet(output_path, compression="zstd")
    output_path.with_name(output_path.stem + "_balance.json").write_text(
        json.dumps(balance, indent=2), encoding="utf-8"
    )
    logger.info(
        "Matched cohort: %d discovery + %d controls -> %s", disc.height, ctrl.height, output_path
    )
    return output_path
