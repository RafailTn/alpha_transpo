"""Pilot cohort builder: literature positive controls, matched negatives, and stratified discovery TEs."""

from __future__ import annotations

import logging
from pathlib import Path

import numpy as np
import polars as pl

from alpha_transpo.config import CATALOG_DIR, PILOT_DIR, ensure_dirs

logger = logging.getLogger(__name__)


def _pick_first_matching(
    df: pl.DataFrame,
    used_ids: set[str],
    *,
    label: str,
    group: str,
    expected_mechanism: str,
    note: str,
    sort_by: str | None = None,
    descending: bool = False,
) -> dict | None:
    sub = df.filter(~pl.col("te_id").is_in(list(used_ids)))
    if sub.height == 0:
        logger.warning("No matching TE found for pilot slot '%s'.", label)
        return None
    if sort_by and sort_by in sub.columns:
        sub = sub.sort(sort_by, descending=descending)
    row = sub.row(0, named=True)
    used_ids.add(row["te_id"])
    row["pilot_group"] = group
    row["pilot_label"] = label
    row["expected_mechanism"] = expected_mechanism
    row["pilot_note"] = note
    return row


def build_pilot_cohort(
    *,
    catalog_path: Path | None = None,
    output_path: Path | None = None,
    seed: int = 2026,
) -> Path:
    """Select ~36 retrotransposon copies spanning positives, matched negatives, and discovery strata."""
    ensure_dirs()
    cat_path = catalog_path or (CATALOG_DIR / "hg38_retrotransposons.parquet")
    out_path = output_path or (PILOT_DIR / "pilot_cohort.parquet")

    df = pl.read_parquet(cat_path)
    logger.info("Loaded catalog with %d copies for pilot selection.", df.height)

    selected: list[dict] = []
    used_ids: set[str] = set()

    # ------------------------------------------------------------------
    # 1. POSITIVE CONTROLS (~10 copies across regulatory functionalities)
    # ------------------------------------------------------------------
    pos_specs = [
        (
            "pos_THE1B_CSF1R",
            df.filter(
                (pl.col("repName") == "THE1B")
                & (pl.col("nearest_gene_name") == "CSF1R")
                & (pl.col("nearest_tss_dist") <= 30_000)
            ),
            "tss_promoter",
            "Lamprecht et al. 2010: THE1B LTR alternative promoter upstream of CSF1R",
            "nearest_tss_dist",
            False,
        ),
        (
            "pos_MER41_AIM2",
            df.filter(
                pl.col("repName").str.starts_with("MER41")
                & (pl.col("host_gene_name") == "AIM2")
                & (pl.col("ccre_class") != "none")
            ),
            "gene_expression",
            "Chuong et al. 2016: MER41 ERV enhancer upstream of canonical AIM2 TSS",
            "nearest_tss_dist",
            False,
        ),
        (
            "pos_MER41_APOL1",
            df.filter(
                pl.col("repName").str.starts_with("MER41")
                & (pl.col("chrom") == "chr22")
                & (pl.col("start").is_between(36_200_000, 36_270_000))
                & (pl.col("ccre_class") != "none")
                & (pl.col("length") >= 150)
            ),
            "gene_expression",
            "Chuong et al. 2016: MER41 enhancer upstream of APOL1",
            "length",
            True,
        ),
        (
            "pos_MER41B_IFI6",
            df.filter(
                (pl.col("repName") == "MER41B")
                & (pl.col("nearest_gene_name") == "IFI6")
                & (pl.col("ccre_class") != "none")
            ),
            "gene_expression",
            "Chuong et al. 2016: MER41B enhancer near IFI6",
            "nearest_tss_dist",
            False,
        ),
        (
            "pos_LTR7_PLS_promoter",
            df.filter(
                pl.col("repName").str.starts_with("LTR7")
                & pl.col("ccre_class").str.contains("PLS")
                & (pl.col("length") >= 250)
                & (pl.col("length") <= 800)
                & (~pl.col("low_mappability_risk"))
            ),
            "tss_promoter",
            "LTR7/HERVH copy overlapping ENCODE PLS near active promoter",
            "nearest_tss_dist",
            False,
        ),
        (
            "pos_LTR10_dELS_enhancer",
            df.filter(
                pl.col("repName").str.starts_with("LTR10")
                & pl.col("ccre_class").str.contains("dELS")
                & (pl.col("nearest_tss_dist") >= 5_000)
                & (pl.col("nearest_tss_dist") <= 80_000)
                & (pl.col("length") >= 250)
                & (pl.col("length") <= 900)
            ),
            "gene_expression",
            "LTR10 ERV copy overlapping ENCODE distal enhancer (dELS)",
            "swScore",
            True,
        ),
        (
            "pos_LTR12C_ERV9_promoter",
            df.filter(
                (pl.col("repName") == "LTR12C")
                & pl.col("ccre_class").str.contains("PLS|pELS")
                & (pl.col("length") >= 400)
                & (pl.col("length") <= 1500)
                & (pl.col("nearest_tss_dist") <= 50_000)
            ),
            "tss_promoter",
            "Co-opted primate ERV9 LTR12C overlapping ENCODE promoter/enhancer cCRE",
            "swScore",
            True,
        ),
        (
            "pos_MIR_CTCF_insulator",
            df.filter(
                pl.col("repFamily") == "MIR"
            ).filter(
                pl.col("ccre_class").str.contains("CTCF")
                & (pl.col("length") >= 150)
                & (pl.col("length") <= 400)
                & (pl.col("n_genes_within_500kb") >= 3)
            ),
            "chromatin_3d",
            "Wang et al. 2015: MIR SINE overlapping ENCODE CTCF-bound insulator cCRE",
            "swScore",
            True,
        ),
        (
            "pos_Alu_exonized_splicing",
            df.filter(
                pl.col("repFamily") == "Alu"
            ).filter(
                pl.col("overlaps_exon")
                & (~pl.col("overlaps_utr"))
                & (pl.col("host_gene_name") != "none")
                & (pl.col("length") >= 200)
                & (pl.col("length") <= 350)
                & (~pl.col("low_mappability_risk"))
            ),
            "splicing",
            "Exonized Alu copy overlapping internal GENCODE exon (splicing benchmark)",
            "swScore",
            True,
        ),
        (
            "pos_Alu_UTR_polyA",
            df.filter(
                (pl.col("repFamily") == "Alu")
                & pl.col("overlaps_utr")
                & (pl.col("host_gene_name") != "none")
                & (pl.col("length") >= 200)
                & (pl.col("length") <= 350)
                & (~pl.col("low_mappability_risk"))
            ),
            "polyadenylation",
            "UTR-overlapping Alu copy inside protein-coding gene (polyA/UTR benchmark)",
            "swScore",
            True,
        ),
    ]

    positives: list[dict] = []
    for label, sub_df, mech, note, sort_col, desc in pos_specs:
        # Fallback if a specific cCRE label is slightly different (e.g. V4 naming).
        if sub_df.height == 0 and "ccre" in label.lower() or (
            sub_df.height == 0 and label in {"pos_LTR7_PLS_promoter", "pos_LTR10_dELS_enhancer", "pos_MER20_pELS_enhancer", "pos_MIR_CTCF_insulator"}
        ):
            if label == "pos_LTR7_PLS_promoter":
                sub_df = df.filter(
                    pl.col("repName").str.starts_with("LTR7")
                    & pl.col("overlaps_promoter_2kb")
                    & (pl.col("length") >= 250)
                    & (pl.col("length") <= 900)
                )
            elif label == "pos_LTR10_dELS_enhancer":
                sub_df = df.filter(
                    pl.col("repName").str.starts_with("LTR10")
                    & (pl.col("ccre_class") != "none")
                    & (pl.col("length") >= 250)
                    & (pl.col("length") <= 900)
                )
            elif label == "pos_MER20_pELS_enhancer":
                sub_df = df.filter(
                    (pl.col("repName") == "MER20")
                    & (pl.col("ccre_class") != "none")
                    & (pl.col("length") >= 150)
                    & (pl.col("length") <= 600)
                )
            elif label == "pos_MIR_CTCF_insulator":
                sub_df = df.filter(
                    (pl.col("repFamily") == "MIR")
                    & (pl.col("ccre_class") != "none")
                    & (pl.col("length") >= 150)
                    & (pl.col("length") <= 400)
                )

        picked = _pick_first_matching(
            sub_df,
            used_ids,
            label=label,
            group="positive_control",
            expected_mechanism=mech,
            note=note,
            sort_by=sort_col,
            descending=desc,
        )
        if picked is not None:
            positives.append(picked)
            selected.append(picked)

    # ------------------------------------------------------------------
    # 2. MATCHED NEGATIVE CONTROLS (1 per positive control)
    # ------------------------------------------------------------------
    rng = np.random.default_rng(seed)
    neg_pool = df.filter(
        (pl.col("ccre_class") == "none")
        & (~pl.col("overlaps_exon"))
        & (~pl.col("overlaps_utr"))
        & (~pl.col("overlaps_promoter_2kb"))
        & (~pl.col("low_mappability_risk"))
        & (pl.col("nearest_tss_dist") >= 15_000)
        & (pl.col("nearest_tss_dist") <= 150_000)
        & (pl.col("n_genes_within_500kb") >= 2)
    )

    for idx, pos in enumerate(positives, start=1):
        lo_len = int(pos["length"] * 0.65)
        hi_len = int(pos["length"] * 1.35)
        cand = neg_pool.filter(
            (pl.col("repClass") == pos["repClass"])
            & (pl.col("repFamily") == pos["repFamily"])
            & (pl.col("length") >= lo_len)
            & (pl.col("length") <= hi_len)
            & (~pl.col("te_id").is_in(list(used_ids)))
        )
        if cand.height == 0:
            cand = neg_pool.filter(
                (pl.col("repClass") == pos["repClass"])
                & (pl.col("length") >= lo_len)
                & (pl.col("length") <= hi_len)
                & (~pl.col("te_id").is_in(list(used_ids)))
            )
        if cand.height > 0:
            pick_idx = int(rng.integers(0, cand.height))
            row = cand.row(pick_idx, named=True)
            used_ids.add(row["te_id"])
            row["pilot_group"] = "negative_control"
            row["pilot_label"] = f"neg_matched_{idx:02d}_{pos['repFamily']}"
            row["expected_mechanism"] = "none"
            row["pilot_note"] = (
                f"Negative control matched to {pos['pilot_label']} "
                f"(class={pos['repClass']}, len~{pos['length']}bp, non-cCRE)"
            )
            selected.append(row)

    # ------------------------------------------------------------------
    # 3. STRATIFIED GENOME-WIDE DISCOVERY CANDIDATES (~16 copies)
    # ------------------------------------------------------------------
    discovery_specs = [
        # (label, filter_expr, count, note)
        (
            "disc_LTR_ccre",
            (pl.col("repClass") == "LTR")
            & (pl.col("ccre_class") != "none")
            & (~pl.col("low_mappability_risk"))
            & (pl.col("length").is_between(250, 1200))
            & (pl.col("n_genes_within_500kb") >= 2),
            3,
            "Stratified LTR overlapping ENCODE cCRE",
        ),
        (
            "disc_SINE_ccre",
            (pl.col("repClass") == "SINE")
            & (pl.col("ccre_class") != "none")
            & (~pl.col("low_mappability_risk"))
            & (pl.col("length").is_between(150, 400))
            & (pl.col("n_genes_within_500kb") >= 2),
            3,
            "Stratified SINE (Alu/MIR) overlapping ENCODE cCRE",
        ),
        (
            "disc_LINE_ccre",
            (pl.col("repClass") == "LINE")
            & (pl.col("ccre_class") != "none")
            & (~pl.col("low_mappability_risk"))
            & (pl.col("length").is_between(250, 2500))
            & (pl.col("n_genes_within_500kb") >= 2),
            3,
            "Stratified LINE (L1/L2) overlapping ENCODE cCRE",
        ),
        (
            "disc_Retroposon_SVA",
            (pl.col("repClass") == "Retroposon")
            & (pl.col("length").is_between(250, 2500))
            & (pl.col("n_genes_within_500kb") >= 2),
            2,
            "Stratified hominid-specific Retroposon (SVA) near genes",
        ),
        (
            "disc_intronic_splicing_cand",
            (pl.col("genomic_compartment") == "intronic")
            & (pl.col("ccre_class") == "none")
            & (~pl.col("low_mappability_risk"))
            & (pl.col("length").is_between(200, 900)),
            2,
            "Unbiased intronic TE (no cCRE) testing cryptic splicing/enhancer discovery",
        ),
        # Explicit young low-mappability benchmark copies
        (
            "young_lowmap_AluY",
            pl.col("repName").str.starts_with("AluY")
            & pl.col("low_mappability_risk")
            & (pl.col("nearest_tss_dist") <= 30_000)
            & (pl.col("length").is_between(250, 350)),
            1,
            "Young low-mappability AluY (milliDiv<50) benchmark for mappability attenuation",
        ),
        (
            "young_lowmap_L1HS",
            (pl.col("repName") == "L1HS")
            & pl.col("low_mappability_risk")
            & (pl.col("nearest_tss_dist") <= 50_000)
            & (pl.col("length") >= 800),
            1,
            "Young low-mappability L1HS (milliDiv<50) benchmark for mappability attenuation",
        ),
        (
            "young_lowmap_LTR5_Hs",
            (pl.col("repName") == "LTR5_Hs")
            & pl.col("low_mappability_risk")
            & (pl.col("nearest_tss_dist") <= 50_000)
            & (pl.col("length").is_between(500, 1200)),
            1,
            "Young low-mappability LTR5_Hs (HERV-K LTR, milliDiv<50) mappability benchmark",
        ),
    ]

    for prefix, expr, count, note in discovery_specs:
        cand = df.filter(expr & (~pl.col("te_id").is_in(list(used_ids))))
        if cand.height == 0:
            logger.warning("No candidates for discovery stratum %s", prefix)
            continue
        k = min(count, cand.height)
        picks = rng.choice(cand.height, size=k, replace=False)
        group_name = (
            "young_mappability_probe"
            if prefix.startswith("young_lowmap_")
            else "discovery_candidate"
        )
        for j, pick_idx in enumerate(picks, start=1):
            row = cand.row(int(pick_idx), named=True)
            used_ids.add(row["te_id"])
            row["pilot_group"] = group_name
            row["pilot_label"] = f"{prefix}_{j:02d}" if k > 1 else prefix
            row["expected_mechanism"] = "unknown"
            row["pilot_note"] = note
            selected.append(row)

    pilot_df = pl.DataFrame(selected)
    pilot_df.write_parquet(out_path)
    pilot_df.write_csv(out_path.with_suffix(".tsv"), separator="\t")
    logger.info("Saved pilot cohort (%d copies) to %s", pilot_df.height, out_path)
    return out_path
