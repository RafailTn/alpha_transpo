"""Replicate aggregation, directionality-aware calibration, tissue specificity, and subfamily enrichment."""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

from alpha_transpo.config import (
    ALL_FUNCTIONALITIES,
    CACHE_DIR,
    RESULTS_DIR,
    build_atlas_locus_url,
    ensure_dirs,
)

logger = logging.getLogger(__name__)

# Modality-specific minimum raw magnitude thresholds (avoiding low-expression / noise artifacts
# while respecting ContactMapScorer's smaller natural raw scale).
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

# Local chromatin/promoter scorers where a random shuffle can occasionally create a de novo cryptic motif
# (ALT > REF -> positive raw_score). For these, ranking by native ACTIVATING effect (ALT < REF -> negative raw_score)
# isolates genuine endogenous TE regulatory activity.
ACTIVATING_PREFERRED_FUNCTIONALITIES: frozenset[str] = frozenset(
    {"tss_promoter", "chromatin_accessibility", "tf_binding", "histone_marks"}
)


def compute_tau(values: np.ndarray) -> float:
    """Yanai et al. (2005) tissue-specificity index Tau in [0, 1]."""
    arr = np.abs(np.asarray(values, dtype=np.float64))
    arr = arr[~np.isnan(arr)]
    n = len(arr)
    if n <= 1:
        return 0.0
    vmax = float(np.max(arr))
    if vmax <= 0.0:
        return 0.0
    norm = arr / vmax
    return float(np.sum(1.0 - norm) / (n - 1))


def _bh_fdr(pvals: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR adjustment."""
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


def compute_subfamily_enrichment(by_func: pd.DataFrame) -> pd.DataFrame:
    """Compute per-subfamily (repName) regulatory hit enrichment per functionality (Fisher exact + BH FDR)."""
    if by_func.empty or "repName" not in by_func.columns:
        return pd.DataFrame()

    df = by_func.copy()
    if "pilot_group" in df.columns:
        df = df[df["pilot_group"] != "negative_control"]
    if df.empty:
        return pd.DataFrame()

    rows: list[dict[str, Any]] = []
    for func, fgrp in df.groupby("functionality", sort=False):
        total_n = int(len(fgrp))
        total_hits = int(fgrp["empirical_hit"].sum())
        if total_hits == 0 or total_n == 0:
            continue
        base_rate = total_hits / total_n

        for (rep_name, rep_class, rep_family), sgrp in fgrp.groupby(
            ["repName", "repClass", "repFamily"], sort=False
        ):
            n_sub = int(len(sgrp))
            if n_sub < 3:
                continue
            k_hits = int(sgrp["empirical_hit"].sum())
            if k_hits == 0:
                continue
            # 2x2 contingency table: [[hits_in_sub, nonhits_in_sub], [hits_other, nonhits_other]]
            a = k_hits
            b = n_sub - k_hits
            c = total_hits - k_hits
            d = (total_n - n_sub) - c
            _, pval = fisher_exact([[a, b], [max(0, c), max(0, d)]], alternative="greater")
            hit_rate = k_hits / n_sub
            top_row = sgrp.sort_values("empirical_z_score", ascending=False).iloc[0]
            rows.append(
                {
                    "functionality": str(func),
                    "repName": str(rep_name),
                    "repClass": str(rep_class),
                    "repFamily": str(rep_family),
                    "n_tested": n_sub,
                    "n_empirical_hits": k_hits,
                    "hit_rate": round(hit_rate, 4),
                    "baseline_hit_rate": round(base_rate, 4),
                    "enrichment_ratio": round(hit_rate / max(base_rate, 1e-6), 2),
                    "fisher_p": float(pval),
                    "max_empirical_z": float(top_row["empirical_z_score"]),
                    "top_biosample": str(top_row["top_biosample"]),
                    "top_target_feature": str(top_row["top_target_feature"]),
                }
            )

    if not rows:
        return pd.DataFrame()
    res = pd.DataFrame(rows)
    res["fdr_q"] = _bh_fdr(res["fisher_p"].to_numpy())
    return res.sort_values(["fdr_q", "fisher_p", "enrichment_ratio"]).reset_index(drop=True)


def aggregate_replicate_scores(
    raw_df: pd.DataFrame,
    cohort_df: pd.DataFrame,
    *,
    stage1_summary_df: pd.DataFrame | None = None,
    n_expected_seeds: int = 3,
    min_raw_magnitude: float | None = None,
) -> dict[str, pd.DataFrame]:
    """Aggregate K-seed dinucleotide-shuffle perturbations into separated tissue x functionality tables."""
    if raw_df.empty:
        return {
            "by_tissue_and_functionality": pd.DataFrame(),
            "by_functionality": pd.DataFrame(),
            "by_te_summary": pd.DataFrame(),
            "tissue_summary": pd.DataFrame(),
            "functionality_summary": pd.DataFrame(),
            "subfamily_enrichment": pd.DataFrame(),
        }

    df = raw_df.copy()
    df["biosample_name"] = df["biosample_name"].replace("", "Consensus").fillna("Consensus")
    df["ontology_curie"] = df["ontology_curie"].replace("", "N/A").fillna("N/A")
    df["gene_name"] = df["gene_name"].fillna("")
    df["histone_mark"] = df["histone_mark"].fillna("")
    df["transcription_factor"] = df["transcription_factor"].fillna("")

    target = df["gene_name"].copy()
    target = target.where(target != "", df["transcription_factor"])
    target = target.where(target != "", df["histone_mark"])
    df["target_feature"] = target

    # Determine actual number of seeds run per TE copy (supports mixed K=1 triage + K=3 confirmed cohorts).
    seeds_per_te = df.groupby("te_id")["rep_idx"].nunique().to_dict()

    key_cols = [
        "te_id",
        "functionality",
        "output_type_str",
        "biosample_name",
        "biosample_type",
        "ontology_curie",
        "gene_name",
        "gene_id",
        "histone_mark",
        "transcription_factor",
        "target_feature",
    ]
    df["abs_raw"] = df["raw_score"].abs()
    per_seed = (
        df.sort_values("abs_raw", ascending=False)
        .drop_duplicates(subset=key_cols + ["rep_idx"])
    )

    grouped = (
        per_seed.groupby(key_cols, dropna=False, sort=False)
        .agg(
            n_seeds_detected=("raw_score", "count"),
            mean_raw_score=("raw_score", "mean"),
            sd_raw_score=("raw_score", "std"),
            min_raw_score=("raw_score", "min"),
            max_raw_score=("raw_score", "max"),
            mean_quantile_score=("quantile_score", "mean"),
            perturbed_len=("perturbed_len", "first"),
        )
        .reset_index()
    )
    grouped["sd_raw_score"] = grouped["sd_raw_score"].fillna(0.0)
    grouped["n_seeds_run"] = grouped["te_id"].map(lambda x: int(seeds_per_te.get(x, n_expected_seeds)))
    grouped["effective_mean_raw"] = (
        grouped["mean_raw_score"]
        * (grouped["n_seeds_detected"] / grouped["n_seeds_run"].clip(lower=1).astype(float))
    )
    grouped["abs_mean_raw"] = grouped["effective_mean_raw"].abs()
    # Require sign consistency across seeds when >=2 seeds were run.
    min_req_seeds = np.where(grouped["n_seeds_run"] >= 2, np.maximum(2, grouped["n_seeds_run"] - 1), 1)
    grouped["sign_consistent"] = (
        (grouped["n_seeds_detected"] >= min_req_seeds)
        & (
            ((grouped["min_raw_score"] > 0) & (grouped["max_raw_score"] > 0))
            | ((grouped["min_raw_score"] < 0) & (grouped["max_raw_score"] < 0))
        )
    )
    grouped["replicate_snr"] = grouped["abs_mean_raw"] / (grouped["sd_raw_score"] + 0.05)

    # Modality-specific magnitude filter.
    if min_raw_magnitude is not None:
        mag_thresh = np.full(len(grouped), float(min_raw_magnitude))
    else:
        mag_thresh = grouped["functionality"].map(
            lambda f: MODALITY_MIN_MAGNITUDE.get(f, 0.10)
        ).to_numpy(dtype=np.float64)

    grouped["passes_magnitude_filter"] = (
        (grouped["abs_mean_raw"] >= mag_thresh) & grouped["sign_consistent"]
    )
    # ALT = shuffled TE; negative raw_score (ALT < REF) means endogenous TE is ACTIVATING.
    grouped["inferred_te_effect"] = np.where(
        grouped["effective_mean_raw"] < 0,
        "activating",
        np.where(grouped["effective_mean_raw"] > 0, "repressive_or_disruptive", "neutral"),
    )

    meta_cols = [
        c
        for c in (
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
        )
        if c in cohort_df.columns
    ]
    by_tf = grouped.merge(cohort_df[meta_cols].drop_duplicates("te_id"), on="te_id", how="left")

    # ------------------------------------------------------------------
    # Table 2: Separated by te_id x functionality (directionality-aware!)
    # ------------------------------------------------------------------
    func_records: list[dict[str, Any]] = []
    tf_groups = {k: g for k, g in by_tf.groupby(["te_id", "functionality"], sort=False)}
    for _, crow in cohort_df.iterrows():
        te_id = str(crow["te_id"])
        n_run = int(seeds_per_te.get(te_id, 0))
        for func in ALL_FUNCTIONALITIES:
            sub = tf_groups.get((te_id, func))
            if sub is None or sub.empty:
                func_records.append(
                    {
                        "te_id": te_id,
                        "functionality": func,
                        "n_seeds_run": n_run,
                        "best_abs_mean_raw": 0.0,
                        "best_activating_abs_raw": 0.0,
                        "scoring_magnitude": 0.0,
                        "best_signed_mean_raw": 0.0,
                        "best_sd_raw": 0.0,
                        "best_replicate_snr": 0.0,
                        "best_quantile_score": 0.0,
                        "sign_consistent": False,
                        "passes_magnitude_filter": False,
                        "inferred_te_effect": "neutral",
                        "top_output_type": "",
                        "top_biosample": "",
                        "top_biosample_type": "",
                        "top_ontology_curie": "",
                        "top_gene_name": "",
                        "top_target_feature": "",
                        "n_tissues_detected": 0,
                        "n_tissues_active": 0,
                        "tissue_specificity_tau": 0.0,
                    }
                )
                continue

            # For local chromatin/promoter modalities, prefer native ACTIVATING signals (WT > Shuffled)
            # so shuffle-created de novo motifs do not dominate rankings.
            consistent = sub[sub["sign_consistent"]]
            pool = consistent if not consistent.empty else sub
            act_pool = pool[pool["effective_mean_raw"] < 0]
            best_act_val = float(act_pool["abs_mean_raw"].max()) if not act_pool.empty else 0.0

            if func in ACTIVATING_PREFERRED_FUNCTIONALITIES and not act_pool.empty:
                best = act_pool.sort_values("abs_mean_raw", ascending=False).iloc[0]
                scoring_mag = best_act_val
                tau_source = act_pool
            else:
                best = pool.sort_values("abs_mean_raw", ascending=False).iloc[0]
                scoring_mag = float(best["abs_mean_raw"]) if func not in ACTIVATING_PREFERRED_FUNCTIONALITIES else best_act_val
                tau_source = pool

            per_biosample = tau_source.groupby("biosample_name")["abs_mean_raw"].max()
            tau = compute_tau(per_biosample.to_numpy())
            thresh_f = (
                float(min_raw_magnitude)
                if min_raw_magnitude is not None
                else MODALITY_MIN_MAGNITUDE.get(func, 0.10)
            )
            n_active = int((per_biosample >= thresh_f).sum())

            func_records.append(
                {
                    "te_id": te_id,
                    "functionality": func,
                    "n_seeds_run": n_run,
                    "best_abs_mean_raw": float(best["abs_mean_raw"]),
                    "best_activating_abs_raw": best_act_val,
                    "scoring_magnitude": float(scoring_mag),
                    "best_signed_mean_raw": float(best["effective_mean_raw"]),
                    "best_sd_raw": float(best["sd_raw_score"]),
                    "best_replicate_snr": float(best["replicate_snr"]),
                    "best_quantile_score": float(best["mean_quantile_score"]),
                    "sign_consistent": bool(best["sign_consistent"]),
                    "passes_magnitude_filter": bool(
                        (scoring_mag >= thresh_f) and bool(best["sign_consistent"])
                    ),
                    "inferred_te_effect": str(best["inferred_te_effect"]),
                    "top_output_type": str(best["output_type_str"]),
                    "top_biosample": str(best["biosample_name"]),
                    "top_biosample_type": str(best["biosample_type"]),
                    "top_ontology_curie": str(best["ontology_curie"]),
                    "top_gene_name": str(best["gene_name"]),
                    "top_target_feature": str(best["target_feature"]),
                    "n_tissues_detected": int(len(per_biosample)),
                    "n_tissues_active": n_active,
                    "tissue_specificity_tau": round(tau, 4),
                }
            )

    by_func = pd.DataFrame(func_records).merge(
        cohort_df[meta_cols].drop_duplicates("te_id"), on="te_id", how="left"
    )

    # Empirical null calibration per functionality against negative controls using scoring_magnitude.
    null_stats: dict[str, tuple[float, float]] = {}
    neg = (
        by_func[by_func["pilot_group"] == "negative_control"]
        if "pilot_group" in by_func.columns
        else pd.DataFrame()
    )
    for func in ALL_FUNCTIONALITIES:
        vals = (
            neg.loc[neg["functionality"] == func, "scoring_magnitude"].to_numpy()
            if not neg.empty
            else by_func.loc[by_func["functionality"] == func, "scoring_magnitude"].to_numpy()
        )
        mu = float(np.mean(vals)) if len(vals) > 0 else 0.0
        sd_floor = 0.01 if func == "chromatin_3d" else 0.05
        sd = float(np.std(vals, ddof=1)) if len(vals) > 1 else sd_floor
        null_stats[func] = (mu, max(sd, sd_floor))

    by_func["null_mean"] = by_func["functionality"].map(lambda f: null_stats[f][0])
    by_func["null_sd"] = by_func["functionality"].map(lambda f: null_stats[f][1])
    by_func["empirical_z_score"] = (
        (by_func["scoring_magnitude"] - by_func["null_mean"]) / by_func["null_sd"]
    )
    by_func["empirical_hit"] = (
        by_func["passes_magnitude_filter"] & (by_func["empirical_z_score"] >= 2.0)
    )

    # Propagate empirical z-score to by_tissue_and_functionality (directionality-aware for activating-preferred funcs).
    by_tf["null_mean"] = by_tf["functionality"].map(lambda f: null_stats.get(f, (0.0, 0.05))[0])
    by_tf["null_sd"] = by_tf["functionality"].map(lambda f: null_stats.get(f, (0.0, 0.05))[1])
    eff_mag = np.where(
        by_tf["functionality"].isin(ACTIVATING_PREFERRED_FUNCTIONALITIES)
        & (by_tf["effective_mean_raw"] >= 0),
        0.0,
        by_tf["abs_mean_raw"],
    )
    by_tf["empirical_z_score"] = (eff_mag - by_tf["null_mean"]) / by_tf["null_sd"]
    by_tf["empirical_hit"] = (
        by_tf["passes_magnitude_filter"] & (by_tf["empirical_z_score"] >= 2.0)
    )

    # ------------------------------------------------------------------
    # Table 3: Per-TE Summary Table (1 row per TE copy)
    # ------------------------------------------------------------------
    te_rows: list[dict[str, Any]] = []
    for te_id, grp in by_func.groupby("te_id", sort=False):
        ranked_f = grp.sort_values(
            ["empirical_z_score", "scoring_magnitude"], ascending=False
        )
        top_f = ranked_f.iloc[0]
        active_funcs = ranked_f.loc[ranked_f["passes_magnitude_filter"], "functionality"].tolist()
        emp_funcs = ranked_f.loc[ranked_f["empirical_hit"], "functionality"].tolist()
        expr_row = grp[grp["functionality"] == "gene_expression"].iloc[0]
        te_rows.append(
            {
                "te_id": te_id,
                "n_seeds_run": int(top_f["n_seeds_run"]),
                "top_functionality": str(top_f["functionality"]),
                "top_output_type": str(top_f["top_output_type"]),
                "top_signed_raw": float(top_f["best_signed_mean_raw"]),
                "top_abs_raw": float(top_f["scoring_magnitude"]),
                "top_empirical_z": float(top_f["empirical_z_score"]),
                "top_biosample": str(top_f["top_biosample"]),
                "top_ontology_curie": str(top_f["top_ontology_curie"]),
                "top_target_feature": str(top_f["top_target_feature"]),
                "top_tissue_tau": float(top_f["tissue_specificity_tau"]),
                "n_active_functionalities": len(active_funcs),
                "active_functionalities": ",".join(active_funcs),
                "n_empirical_hit_functionalities": len(emp_funcs),
                "empirical_hit_functionalities": ",".join(emp_funcs),
                "best_rna_seq_signed_raw": float(expr_row["best_signed_mean_raw"]),
                "best_rna_seq_gene": str(expr_row["top_gene_name"]),
                "best_rna_seq_biosample": str(expr_row["top_biosample"]),
                "best_rna_seq_z": float(expr_row["empirical_z_score"]),
                "max_empirical_z": float(ranked_f["empirical_z_score"].max()),
            }
        )

    by_te = pd.DataFrame(te_rows).merge(
        cohort_df[meta_cols].drop_duplicates("te_id"), on="te_id", how="left"
    )
    if stage1_summary_df is not None and not stage1_summary_df.empty:
        s1_cols = [
            c
            for c in (
                "te_id",
                "max_avi_phred",
                "p95_avi_phred",
                "n_snvs_phred_ge_15",
                "n_snvs_phred_ge_20",
                "hotspot_variant",
                "top_atlas_functionality",
                "atlas_locus_url",
                "atlas_hotspot_url",
            )
            if c in stage1_summary_df.columns
        ]
        by_te = by_te.merge(
            stage1_summary_df[s1_cols].drop_duplicates("te_id"),
            on="te_id",
            how="left",
        )
    else:
        by_te["atlas_locus_url"] = [
            build_atlas_locus_url(str(r["chrom"]), int(r["start"]), int(r["end"]))
            for _, r in by_te.iterrows()
        ]
    by_te = by_te.sort_values(
        ["max_empirical_z", "top_abs_raw"], ascending=False
    ).reset_index(drop=True)

    # ------------------------------------------------------------------
    # Table 4: Global Rollups by Tissue, Functionality, and Subfamily Enrichment
    # ------------------------------------------------------------------
    active_tf = by_tf[by_tf["empirical_hit"]].copy()
    if active_tf.empty:
        active_tf = by_tf[by_tf["passes_magnitude_filter"]].copy()
    if not active_tf.empty:
        tissue_summary = (
            active_tf.groupby(
                ["biosample_name", "ontology_curie", "biosample_type", "functionality"],
                dropna=False,
            )
            .agg(
                n_active_tes=("te_id", "nunique"),
                n_empirical_hit_tes=(
                    "te_id",
                    lambda s: int(
                        active_tf.loc[s.index]
                        .loc[active_tf.loc[s.index, "empirical_hit"], "te_id"]
                        .nunique()
                    ),
                ),
                mean_abs_raw=("abs_mean_raw", "mean"),
                max_abs_raw=("abs_mean_raw", "max"),
                max_empirical_z=("empirical_z_score", "max"),
            )
            .reset_index()
            .sort_values(["n_empirical_hit_tes", "max_empirical_z"], ascending=False)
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
            n_passes_mag=("passes_magnitude_filter", "sum"),
            n_empirical_hits=("empirical_hit", "sum"),
            median_abs_raw=("scoring_magnitude", "median"),
            max_abs_raw=("scoring_magnitude", "max"),
            median_tau=("tissue_specificity_tau", "median"),
            null_mean=("null_mean", "first"),
            null_sd=("null_sd", "first"),
        )
        .reset_index()
    )

    subfamily_enrichment = compute_subfamily_enrichment(by_func)

    return {
        "by_tissue_and_functionality": by_tf.sort_values(
            ["empirical_z_score", "abs_mean_raw"], ascending=False
        ).reset_index(drop=True),
        "by_functionality": by_func.sort_values(
            ["functionality", "empirical_z_score", "scoring_magnitude"],
            ascending=[True, False, False],
        ).reset_index(drop=True),
        "by_te_summary": by_te,
        "tissue_summary": tissue_summary,
        "functionality_summary": func_summary,
        "subfamily_enrichment": subfamily_enrichment,
    }


def run_aggregation(
    cohort_path: Path,
    *,
    stage1_summary_path: Path | None = None,
    stage2_cache_dir: Path | None = None,
    output_dir: Path | None = None,
    n_seeds: int = 3,
    min_seeds_filter: int = 1,
) -> dict[str, Path]:
    """Load cached Stage 2 Parquets, aggregate across replicates, and export separated tables."""
    ensure_dirs()
    cache_dir = stage2_cache_dir or (CACHE_DIR / "stage2_perturb")
    out_dir = output_dir or (RESULTS_DIR / "pilot")
    out_dir.mkdir(parents=True, exist_ok=True)

    cohort_df = pd.read_parquet(cohort_path)
    s1_df = (
        pd.read_parquet(stage1_summary_path)
        if (stage1_summary_path and stage1_summary_path.exists())
        else None
    )

    parquet_files = sorted(cache_dir.glob("*.parquet"))
    if not parquet_files:
        raise FileNotFoundError(f"No Stage 2 perturbation Parquets found in {cache_dir}")

    cohort_ids = set(cohort_df["te_id"].astype(str))
    frames = []
    kept_ids: set[str] = set()
    for p in parquet_files:
        df_p = pd.read_parquet(p)
        if df_p.empty:
            continue
        tid = str(df_p["te_id"].iloc[0])
        if tid not in cohort_ids:
            continue
        if df_p["rep_idx"].nunique() < min_seeds_filter:
            continue
        frames.append(df_p)
        kept_ids.add(tid)

    raw_df = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    cohort_used = cohort_df[cohort_df["te_id"].astype(str).isin(kept_ids)].copy()
    logger.info("Loaded %d Stage 2 rows across %d TE copies.", len(raw_df), len(kept_ids))

    tables = aggregate_replicate_scores(
        raw_df, cohort_used, stage1_summary_df=s1_df, n_expected_seeds=n_seeds
    )

    saved: dict[str, Path] = {}
    for name, tdf in tables.items():
        p_out = out_dir / f"{name}.parquet"
        tdf.to_parquet(p_out, index=False)
        tsv_df = tdf.head(20_000) if name == "by_tissue_and_functionality" else tdf
        tsv_df.to_csv(out_dir / f"{name}.tsv", sep="\t", index=False)
        saved[name] = p_out
        logger.info("Wrote %s (%d rows)", p_out, len(tdf))

    return saved
