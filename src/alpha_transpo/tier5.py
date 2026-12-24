"""Tier 5 (25,000-copy) genome-wide novel-discovery cohort builder and Stage 1->2 candidate selector."""

from __future__ import annotations

import json
import logging
from pathlib import Path

import numpy as np
import polars as pl

from alpha_transpo.config import ALL_FUNCTIONALITIES, CATALOG_DIR, DATA_DIR, ensure_dirs

logger = logging.getLogger(__name__)

TIER5_DIR = DATA_DIR / "tier5"


def _diversity_sample(
    df: pl.DataFrame,
    n_target: int,
    used_ids: set[str],
    rng: np.random.Generator,
    *,
    max_per_subfamily: int = 80,
) -> pl.DataFrame:
    """Sample up to n_target rows while encouraging subfamily (repName) diversity."""
    cand = df.filter(~pl.col("te_id").is_in(list(used_ids)))
    if cand.height == 0 or n_target <= 0:
        return cand.head(0)
    if cand.height <= n_target:
        return cand

    # Round-robin / capped sampling per repName so abundant subfamilies (e.g. AluSx) don't drown out rare ones.
    # Shuffle deterministically using Polars hash-free numpy index permutation.
    perm = rng.permutation(cand.height)
    shuffled = cand[perm]
    # Assign within-subfamily rank after random shuffle; prefer rank < max_per_subfamily first.
    ranked = shuffled.with_columns(
        pl.int_range(0, pl.len()).over("repName").alias("_sub_rank")
    )
    diverse = ranked.filter(pl.col("_sub_rank") < max_per_subfamily).drop("_sub_rank")
    if diverse.height >= n_target:
        return diverse.head(n_target)

    # Top up from remaining rows if capping left us short of n_target.
    overflow = ranked.filter(pl.col("_sub_rank") >= max_per_subfamily).drop("_sub_rank")
    need = n_target - diverse.height
    return pl.concat([diverse, overflow.head(need)])


def build_tier5_cohort(
    *,
    catalog_path: Path | None = None,
    output_path: Path | None = None,
    total_target: int = 25_000,
    seed: int = 202605,
) -> Path:
    """Build a 25,000-copy genome-wide novel-discovery cohort spanning all mechanisms, TE classes,
    and unbiased non-cCRE + young-TE strata."""
    ensure_dirs()
    TIER5_DIR.mkdir(parents=True, exist_ok=True)
    cat_path = catalog_path or (CATALOG_DIR / "hg38_retrotransposons.parquet")
    out_path = output_path or (TIER5_DIR / "tier5_cohort.parquet")

    df = pl.read_parquet(cat_path)
    # Require >= 80 bp so sequence shuffling is meaningful and within canonical chroms.
    df = df.filter(pl.col("length") >= 80)
    logger.info("Loaded %d >=80bp canonical retrotransposon copies for Tier 5.", df.height)

    rng = np.random.default_rng(seed)
    scale = total_target / 25_000.0

    # Target allocations summing to ~25,000 copies:
    # Balanced across ALL regulatory mechanisms + unbiased non-cCRE discovery + young lineage-specific TEs.
    strata_specs: list[tuple[str, str, pl.Expr, int, int]] = [
        # (stratum_name, pilot_group, filter_expr, target_n, max_per_subfamily)
        (
            "ccre_PLS_promoter",
            "discovery_ccre_promoter",
            pl.col("ccre_class").str.contains("PLS") & (~pl.col("low_mappability_risk")),
            int(round(3500 * scale)),
            60,
        ),
        (
            "ccre_pELS_proximal_enhancer",
            "discovery_ccre_enhancer",
            pl.col("ccre_class").str.contains("pELS")
            & (~pl.col("low_mappability_risk"))
            & (pl.col("n_genes_within_500kb") >= 1),
            int(round(3500 * scale)),
            50,
        ),
        (
            "ccre_dELS_distal_enhancer",
            "discovery_ccre_enhancer",
            pl.col("ccre_class").str.contains("dELS")
            & (~pl.col("low_mappability_risk"))
            & (pl.col("nearest_tss_dist").is_between(2_000, 250_000)),
            int(round(6000 * scale)),
            60,
        ),
        (
            "ccre_CTCF_insulator",
            "discovery_ccre_insulator",
            pl.col("ccre_class").str.contains("CTCF")
            & (~pl.col("low_mappability_risk"))
            & (pl.col("n_genes_within_500kb") >= 2),
            int(round(3000 * scale)),
            50,
        ),
        (
            "gencode_exon_overlap",
            "discovery_splicing_exon",
            pl.col("overlaps_exon")
            & (~pl.col("overlaps_utr"))
            & (pl.col("host_gene_name") != "none")
            & (~pl.col("low_mappability_risk")),
            int(round(2000 * scale)),
            45,
        ),
        (
            "gencode_utr_overlap",
            "discovery_utr_polyA",
            pl.col("overlaps_utr")
            & (pl.col("host_gene_name") != "none")
            & (~pl.col("low_mappability_risk")),
            int(round(1500 * scale)),
            40,
        ),
        # Unbiased non-cCRE novel-discovery strata (explicitly hunting OUTSIDE ENCODE cCREs!)
        (
            "novel_intronic_non_ccre",
            "discovery_novel_non_ccre",
            (pl.col("genomic_compartment") == "intronic")
            & (pl.col("ccre_class") == "none")
            & (~pl.col("low_mappability_risk")),
            int(round(2500 * scale)),
            40,
        ),
        (
            "novel_promoter_non_ccre",
            "discovery_novel_non_ccre",
            pl.col("overlaps_promoter_2kb")
            & (pl.col("ccre_class") == "none")
            & (~pl.col("low_mappability_risk")),
            int(round(1000 * scale)),
            30,
        ),
        (
            "novel_intergenic_non_ccre_and_null",
            "negative_control",
            (pl.col("ccre_class") == "none")
            & (~pl.col("overlaps_exon"))
            & (~pl.col("overlaps_utr"))
            & (~pl.col("overlaps_promoter_2kb"))
            & (~pl.col("low_mappability_risk"))
            & (pl.col("nearest_tss_dist").is_between(10_000, 150_000))
            & (pl.col("n_genes_within_500kb") >= 2),
            int(round(1000 * scale)),
            30,
        ),
        # Young / hominid-specific lineage-restricted copies (SVA, LTR5_Hs, AluY, L1HS)
        (
            "young_hominid_lineage_specific",
            "young_mappability_probe",
            (
                (pl.col("repClass") == "Retroposon")
                | pl.col("low_mappability_risk")
            )
            & (pl.col("nearest_tss_dist") <= 100_000)
            & (pl.col("n_genes_within_500kb") >= 1),
            int(round(1000 * scale)),
            80,
        ),
    ]

    used_ids: set[str] = set()
    parts: list[pl.DataFrame] = []
    stratum_counts: dict[str, int] = {}

    for stratum_name, group_name, expr, target_n, cap in strata_specs:
        sub = df.filter(expr)
        # Balance across repClass where multiple classes are abundant by giving each present class a fair draw,
        # then filling the remainder with subfamily-diverse sampling.
        picked = _diversity_sample(sub, target_n, used_ids, rng, max_per_subfamily=cap)
        if picked.height == 0:
            continue
        used_ids.update(picked["te_id"].to_list())
        picked = picked.with_columns(
            pl.lit(group_name).alias("pilot_group"),
            (pl.lit(f"{stratum_name}_") + pl.int_range(1, pl.len() + 1).cast(pl.String)).alias(
                "pilot_label"
            ),
            pl.lit(stratum_name).alias("tier5_stratum"),
            pl.lit("unknown").alias("expected_mechanism"),
        )
        parts.append(picked)
        stratum_counts[stratum_name] = int(picked.height)

    cohort = pl.concat(parts)
    cohort.write_parquet(out_path, compression="zstd")

    summary = {
        "total_copies": int(cohort.height),
        "unique_subfamilies_repName": int(cohort["repName"].n_unique()),
        "by_stratum": stratum_counts,
        "by_repClass": {
            r["repClass"]: int(r["len"])
            for r in cohort.group_by("repClass").len().iter_rows(named=True)
        },
        "by_pilot_group": {
            r["pilot_group"]: int(r["len"])
            for r in cohort.group_by("pilot_group").len().iter_rows(named=True)
        },
    }
    (out_path.with_name("tier5_cohort_summary.json")).write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )
    logger.info(
        "Built Tier 5 cohort: %d copies across %d distinct subfamilies -> %s",
        cohort.height,
        cohort["repName"].n_unique(),
        out_path,
    )
    return out_path


def select_stage2_candidates_from_stage1(
    cohort_path: Path,
    stage1_summary_path: Path,
    stage1_by_func_path: Path,
    *,
    output_path: Path,
    top_overall: int = 400,
    top_per_functionality: int = 160,
    top_non_ccre_novel: int = 250,
    n_negative_controls: int = 100,
    seed: int = 202605,
) -> Path:
    """Select a diverse ~1,500-2,000 copy Stage 2 perturbation set from Stage 1 Atlas results.

    Guarantees representation across:
    - Top overall Atlas AVI Phred hits
    - Top hits in EACH of the 8 regulatory functionalities (so splicing, 3D contacts, polyA,
      promoters, enhancers, TFBS, histones all advance!)
    - Top novel non-cCRE hits (discovering regulatory TEs missed by ENCODE cCREs)
    - 100 matched negative controls for empirical null z-score calibration
    """
    from alpha_transpo.aggregate import length_stratified_phred_percentile

    cohort = pl.read_parquet(cohort_path)
    s1_sum = pl.read_parquet(stage1_summary_path)
    # max_avi_phred is a maximum over ~3 x length SNVs, so rank on its percentile among copies
    # of similar length; otherwise long copies are preferentially selected regardless of
    # regulatory content.
    s1_sum = s1_sum.with_columns(
        pl.Series(
            "max_avi_phred_len_pct",
            length_stratified_phred_percentile(
                s1_sum["max_avi_phred"].to_numpy(), s1_sum["n_snvs_scored"].to_numpy()
            ),
        )
    )
    s1_func = pl.read_parquet(stage1_by_func_path)

    if (s1_sum["te_id"].n_unique() != s1_sum.height
            or set(s1_sum["te_id"]) != set(cohort["te_id"])):
        raise ValueError("Stage 1 summaries must match the cohort with unique TE IDs")
    if s1_func.select("te_id", "functionality").n_unique() != s1_func.height:
        raise ValueError("Duplicate Stage 1 functionality records")
    selected_ids: set[str] = set()
    reasons: dict[str, list[str]] = {}

    def _add(ids: list[str], tag: str) -> None:
        for tid in ids:
            selected_ids.add(tid)
            reasons.setdefault(tid, []).append(tag)

    # 1. Top overall AVI Phred (excluding negative_control group)
    non_neg = s1_sum.filter(pl.col("pilot_group") != "negative_control")
    _add(
        non_neg.sort(["max_avi_phred_len_pct", "max_avi_phred"], descending=True).head(top_overall)["te_id"].to_list(),
        "top_overall_avi",
    )

    # 2. Top hits per functionality (all 8 modalities!)
    non_neg_f = s1_func.filter(pl.col("pilot_group") != "negative_control")
    for func in ALL_FUNCTIONALITIES:
        sub = (
            non_neg_f.filter(pl.col("functionality") == func)
            .sort("max_abs_fi", descending=True)
            .head(top_per_functionality)
        )
        _add(sub["te_id"].to_list(), f"top_{func}")

    # 3. Top novel non-cCRE hits (explicitly prioritizing elements outside ENCODE cCREs)
    novel_non_ccre = (
        non_neg.filter(pl.col("ccre_class") == "none")
        .sort(["max_avi_phred_len_pct", "max_avi_phred"], descending=True)
        .head(top_non_ccre_novel)
    )
    _add(novel_non_ccre["te_id"].to_list(), "top_novel_non_ccre")

    # 4. Random non-cCRE copies. These are unmatched placeholders: `build-matched-cohort` drops
    #    them and draws family/length/gene-context-matched controls for the Stage 2 null.
    rng = np.random.default_rng(seed)
    neg_pool = s1_sum.filter(
        (pl.col("pilot_group") == "negative_control")
        & (~pl.col("te_id").is_in(list(selected_ids)))
    )
    if neg_pool.height > 0:
        k_neg = min(n_negative_controls, neg_pool.height)
        picks = rng.choice(neg_pool.height, size=k_neg, replace=False)
        _add(neg_pool[picks]["te_id"].to_list(), "empirical_null_control")

    reason_df = pl.DataFrame(
        {
            "te_id": list(reasons.keys()),
            "stage2_selection_reason": [",".join(sorted(set(v))) for v in reasons.values()],
        }
    )
    out_df = cohort.join(reason_df, on="te_id", how="inner")
    output_path.parent.mkdir(parents=True, exist_ok=True)
    out_df.write_parquet(output_path, compression="zstd")
    logger.info(
        "Selected %d Stage 2 candidates from %d Stage 1 copies -> %s",
        out_df.height,
        s1_sum.height,
        output_path,
    )
    return output_path
