"""Tier 1 progressive cohort builder: all genome-wide SVAs first, then mixed LINE-1 + Alu."""

from __future__ import annotations

import json
import logging
from pathlib import Path
from typing import Sequence

import numpy as np
import polars as pl

from alpha_transpo.config import CATALOG_DIR, DATA_DIR, ensure_dirs

logger = logging.getLogger(__name__)

TIER1_NONLTR_DIR = DATA_DIR / "tier1_nonltr"

MILESTONE_ORDER: tuple[str, ...] = (
    "M0_SVA_all_genome_wide",
    "M0b_empirical_null_controls",
    "M1_tier4_PLS_pELS",
    "M2_tier3_CTCF_exon_UTR",
    "M3_tier2_other_cCRE_prom",
    "M4_tier1_non_cCRE",
)


def build_tier1_cohort(
    *,
    catalog_path: Path | None = None,
    output_path: Path | None = None,
    families: Sequence[str] = ("L1", "Alu", "SVA"),
    min_length: int = 80,
    sva_first: bool = True,
    keep_all_sva_lengths: bool = True,
    n_null_controls: int = 1000,
    seed: int = 202601,
) -> Path:
    """Build a progressively ordered Tier 1 cohort:
    1. M0_SVA_all_genome_wide: 100% of genome-wide SVA copies first (when sva_first=True).
    2. M0b_empirical_null_controls: matched non-cCRE L1/Alu controls for empirical calibration.
    3. M1..M4: remaining LINE-1 + Alu mixed/shuffled within each progressive tier milestone.
    """
    ensure_dirs()
    cat_path = catalog_path or (CATALOG_DIR / "hg38_retrotransposons.parquet")
    out_path = output_path or (TIER1_NONLTR_DIR / "tier1_nonltr_cohort.parquet")
    out_path.parent.mkdir(parents=True, exist_ok=True)

    df = pl.read_parquet(cat_path)
    if families:
        df = df.filter(pl.col("repFamily").is_in(list(families)))
    if min_length > 0:
        if sva_first and keep_all_sva_lengths and (not families or "SVA" in families):
            df = df.filter((pl.col("repFamily") == "SVA") | (pl.col("length") >= min_length))
        else:
            df = df.filter(pl.col("length") >= min_length)

    logger.info(
        "Filtered catalog to %d copies (families=%s, min_length=%d, sva_first=%s).",
        df.height,
        list(families),
        min_length,
        sva_first,
    )

    # Assign pilot_group by regulatory annotation and base progressive milestone.
    milestone_expr = (
        pl.when(pl.col("repFamily") == "SVA")
        .then(pl.lit("M0_SVA_all_genome_wide"))
        .when(pl.col("ccre_class").is_in(["PLS", "pELS"]))
        .then(pl.lit("M1_tier4_PLS_pELS"))
        .when(
            pl.col("ccre_class").is_in(["CA-CTCF"])
            | pl.col("overlaps_exon")
            | pl.col("overlaps_utr")
        )
        .then(pl.lit("M2_tier3_CTCF_exon_UTR"))
        .when((pl.col("ccre_class") != "none") | pl.col("overlaps_promoter_2kb"))
        .then(pl.lit("M3_tier2_other_cCRE_prom"))
        .otherwise(pl.lit("M4_tier1_non_cCRE"))
        if sva_first
        else pl.when(pl.col("ccre_class").is_in(["PLS", "pELS"]))
        .then(pl.lit("M1_tier4_PLS_pELS"))
        .when(
            pl.col("ccre_class").is_in(["CA-CTCF"])
            | pl.col("overlaps_exon")
            | pl.col("overlaps_utr")
        )
        .then(pl.lit("M2_tier3_CTCF_exon_UTR"))
        .when((pl.col("ccre_class") != "none") | pl.col("overlaps_promoter_2kb"))
        .then(pl.lit("M3_tier2_other_cCRE_prom"))
        .otherwise(pl.lit("M4_tier1_non_cCRE"))
    )

    base = df.with_columns(
        milestone_expr.alias("milestone"),
        pl.when(pl.col("ccre_class") == "PLS")
        .then(pl.lit("discovery_ccre_promoter"))
        .when(pl.col("ccre_class").is_in(["pELS", "dELS"]))
        .then(pl.lit("discovery_ccre_enhancer"))
        .when(pl.col("ccre_class") == "CA-CTCF")
        .then(pl.lit("discovery_ccre_insulator"))
        .when(pl.col("overlaps_utr"))
        .then(pl.lit("discovery_utr_polyA"))
        .when(pl.col("overlaps_exon"))
        .then(pl.lit("discovery_splicing_exon"))
        .when(pl.col("ccre_class") != "none")
        .then(pl.lit("discovery_ccre_other"))
        .when(pl.col("overlaps_promoter_2kb"))
        .then(pl.lit("discovery_novel_non_ccre"))
        .otherwise(pl.lit("discovery_non_ccre_genome"))
        .alias("pilot_group"),
    )

    # Pull n_null_controls intergenic non-cCRE L1/Alu copies from M4 to M0b so that some
    # presumably-neutral copies are scanned early in Stage 1. NOTE: these are NOT matched to any
    # discovery set (family, length, gene context) and must not be used as the Stage 2 null;
    # `build-matched-cohort` replaces them with properly matched controls before Stage 2.
    rng = np.random.default_rng(seed)
    null_pool = base.filter(
        (pl.col("milestone") == "M4_tier1_non_cCRE")
        & (~pl.col("low_mappability_risk"))
        & (pl.col("nearest_tss_dist").is_between(10_000, 150_000))
        & (pl.col("n_genes_within_500kb") >= 2)
    )
    k_null = min(n_null_controls, null_pool.height)
    null_ids: set[str] = set()
    if k_null > 0:
        pick_idx = rng.choice(null_pool.height, size=k_null, replace=False)
        null_ids = set(null_pool[pick_idx]["te_id"].to_list())

    if null_ids:
        is_null = pl.col("te_id").is_in(list(null_ids))
        base = base.with_columns(
            pl.when(is_null)
            .then(pl.lit("M0b_empirical_null_controls"))
            .otherwise(pl.col("milestone"))
            .alias("milestone"),
            pl.when(is_null)
            .then(pl.lit("negative_control"))
            .otherwise(pl.col("pilot_group"))
            .alias("pilot_group"),
        )

    # Shuffle deterministically within each milestone so remaining LINE-1 and Alu copies
    # are thoroughly mixed across chunks, chromosomes, and subfamilies.
    ordered_parts: list[pl.DataFrame] = []
    milestone_stats: dict[str, dict[str, int | float]] = {}

    for m_name in MILESTONE_ORDER:
        part = base.filter(pl.col("milestone") == m_name)
        if part.height == 0:
            continue
        perm = rng.permutation(part.height)
        part = part[perm].with_columns(
            pl.lit(m_name).alias("tier5_stratum"),
            (pl.lit(f"{m_name}_") + pl.int_range(1, pl.len() + 1).cast(pl.String)).alias(
                "pilot_label"
            ),
            pl.lit("unknown").alias("expected_mechanism"),
        )
        ordered_parts.append(part)

        scan_bp = int(
            part.select(pl.min_horizontal(pl.col("length"), pl.lit(3000)).sum()).item()
        )
        milestone_stats[m_name] = {
            "copies": int(part.height),
            "L1": int(part.filter(pl.col("repFamily") == "L1").height),
            "Alu": int(part.filter(pl.col("repFamily") == "Alu").height),
            "SVA": int(part.filter(pl.col("repFamily") == "SVA").height),
            "total_scan_bp": scan_bp,
            "est_hours_at_3850bps": round(scan_bp / 3850.0 / 3600.0, 2),
        }

    cohort = pl.concat(ordered_parts)
    cohort.write_parquet(out_path, compression="zstd")

    total_scan_bp = sum(int(v["total_scan_bp"]) for v in milestone_stats.values())
    summary = {
        "total_copies": int(cohort.height),
        "families": list(families),
        "min_length_non_sva": int(min_length),
        "sva_first": sva_first,
        "keep_all_sva_lengths": keep_all_sva_lengths,
        "unique_subfamilies_repName": int(cohort["repName"].n_unique()),
        "total_scan_bp": total_scan_bp,
        "est_total_hours_at_3850bps": round(total_scan_bp / 3850.0 / 3600.0, 2),
        "milestones": milestone_stats,
        "by_repFamily": {
            r["repFamily"]: int(r["len"])
            for r in cohort.group_by("repFamily").len().iter_rows(named=True)
        },
        "by_pilot_group": {
            r["pilot_group"]: int(r["len"])
            for r in cohort.group_by("pilot_group").len().iter_rows(named=True)
        },
    }
    summary_path = out_path.with_name(out_path.stem + "_summary.json")
    summary_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    logger.info(
        "Built progressive Tier 1 cohort (SVA-first): %d copies across %d subfamilies -> %s",
        cohort.height,
        cohort["repName"].n_unique(),
        out_path,
    )
    return out_path
