"""Genome-wide hg38 retrotransposon catalog builder (RepeatMasker + GENCODE v46 + ENCODE cCREs)."""

from __future__ import annotations

import gzip
import json
import logging
import os
from pathlib import Path

import numpy as np
import pandas as pd
import polars as pl
import requests

from alpha_transpo.config import (
    ALPHAGENOME_GTF_URL,
    CANONICAL_CHROMS,
    CATALOG_DIR,
    ENCODE_CCRE_URLS,
    REFERENCE_DIR,
    RETROTRANSPOSON_CLASSES,
    UCSC_RMSK_HG38_URL,
    ensure_dirs,
)

logger = logging.getLogger(__name__)

# Young, high-identity human retrotransposon subfamilies prone to short-read mappability dropout.
YOUNG_TE_PREFIXES = (
    "AluY",
    "L1HS",
    "L1PA2",
    "L1PA3",
    "SVA_",
    "LTR5_Hs",
    "HERVK-int",
)
ALWAYS_YOUNG_SUBFAMILIES = ("SVA_E", "SVA_F", "L1HS")

# Priority used when a copy overlaps cCREs of more than one class.
CCRE_CLASS_PRIORITY = (
    "PLS",
    "pELS",
    "dELS",
    "CA-H3K4me3",
    "CA-CTCF",
    "CA-TF",
    "TF",
    "CA",
)


def _download_file(url: str, dest: Path, *, timeout: int = 180) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        logger.info("Using cached reference file: %s", dest)
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    logger.info("Downloading %s -> %s", url, dest)
    with requests.get(url, stream=True, timeout=timeout) as resp:
        resp.raise_for_status()
        with open(tmp, "wb") as fh:
            for chunk in resp.iter_content(chunk_size=1024 * 1024):
                if chunk:
                    fh.write(chunk)
    tmp.replace(dest)
    return dest


def load_alphagenome_gtf() -> pd.DataFrame:
    """Load AlphaGenome's GENCODE v46 GTF feather file (cached locally)."""
    ensure_dirs()
    env_gtf = os.environ.get("ALPHAGENOME_GTF_PATH", "").strip()
    if env_gtf and Path(env_gtf).exists():
        logger.info("Loading local GTF from ALPHAGENOME_GTF_PATH: %s", env_gtf)
        return pd.read_feather(env_gtf)

    local_gtf = REFERENCE_DIR / "gencode.v46.annotation.gtf.gz.feather"
    if not local_gtf.exists():
        _download_file(ALPHAGENOME_GTF_URL, local_gtf, timeout=300)
    return pd.read_feather(local_gtf)


def download_rmsk_hg38() -> Path:
    """Download UCSC hg38 RepeatMasker table (rmsk.txt.gz)."""
    ensure_dirs()
    return _download_file(
        UCSC_RMSK_HG38_URL, REFERENCE_DIR / "rmsk_hg38.txt.gz", timeout=300
    )


def download_encode_ccres() -> Path | None:
    """Download bulk ENCODE GRCh38 cCRE BED if reachable."""
    ensure_dirs()
    dest = REFERENCE_DIR / "GRCh38-cCREs.bed"
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    for url in ENCODE_CCRE_URLS:
        try:
            return _download_file(url, dest, timeout=180)
        except Exception as exc:
            logger.warning("Failed to download cCRE BED from %s: %s", url, exc)
    logger.warning("Proceeding without bulk ENCODE cCRE annotations.")
    return None


def _merge_intervals(starts: np.ndarray, ends: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Merge overlapping/adjacent 0-based half-open intervals."""
    if len(starts) == 0:
        return starts, ends
    order = np.argsort(starts, kind="mergesort")
    s_sorted = starts[order]
    e_sorted = ends[order]
    m_starts = [int(s_sorted[0])]
    m_ends = [int(e_sorted[0])]
    for s, e in zip(s_sorted[1:], e_sorted[1:]):
        if s <= m_ends[-1]:
            if e > m_ends[-1]:
                m_ends[-1] = int(e)
        else:
            m_starts.append(int(s))
            m_ends.append(int(e))
    return np.asarray(m_starts, dtype=np.int64), np.asarray(m_ends, dtype=np.int64)


def _overlaps_merged(
    q_starts: np.ndarray,
    q_ends: np.ndarray,
    m_starts: np.ndarray,
    m_ends: np.ndarray,
) -> np.ndarray:
    """Vectorized overlap check between query intervals and sorted disjoint intervals."""
    if len(m_starts) == 0 or len(q_starts) == 0:
        return np.zeros(len(q_starts), dtype=bool)
    idx = np.searchsorted(m_starts, q_ends, side="left") - 1
    valid = idx >= 0
    out = np.zeros(len(q_starts), dtype=bool)
    out[valid] = m_ends[idx[valid]] > q_starts[valid]
    return out


def _annotate_point_intervals(
    q_starts: np.ndarray,
    q_ends: np.ndarray,
    ref_starts: np.ndarray,
    ref_ends: np.ndarray,
    ref_labels: np.ndarray,
) -> np.ndarray:
    """Return the first overlapping ref_label for each query interval (or 'none')."""
    out = np.full(len(q_starts), "none", dtype=object)
    if len(ref_starts) == 0 or len(q_starts) == 0:
        return out
    order = np.argsort(ref_starts, kind="mergesort")
    rs = ref_starts[order]
    re_ = ref_ends[order]
    rl = ref_labels[order]
    # Prefix max of ref_ends allows checking whether any interval starting < q_end extends past q_start.
    prefix_max_end = np.maximum.accumulate(re_)
    idx = np.searchsorted(rs, q_ends, side="left") - 1
    candidates = np.flatnonzero((idx >= 0) & (prefix_max_end[np.maximum(idx, 0)] > q_starts))
    for qi in candidates:
        j = int(idx[qi])
        qs = q_starts[qi]
        while j >= 0 and prefix_max_end[j] > qs:
            if re_[j] > qs:
                out[qi] = rl[j]
                break
            j -= 1
    return out


def _flag_low_mappability(rep_names: pl.Series, milli_div: pl.Series) -> pl.Series:
    """Flag young, near-identical retrotransposon copies with elevated mappability dropout risk."""
    expr = pl.lit(False)
    for pref in YOUNG_TE_PREFIXES:
        expr = expr | pl.col("repName").str.starts_with(pref)
    # milliDiv under-estimates the youth of SVA_E/F (VNTR inflates divergence) and L1HS, so
    # the youngest human-specific subfamilies are flagged regardless of divergence.
    tmp = pl.DataFrame({"repName": rep_names, "milliDiv": milli_div}).select(
        (
            (expr & (pl.col("milliDiv") < 50))
            | pl.col("repName").is_in(list(ALWAYS_YOUNG_SUBFAMILIES))
        ).alias("flag")
    )
    return tmp["flag"]


def build_hg38_catalog(
    *,
    output_path: Path | None = None,
    force_rebuild: bool = False,
) -> Path:
    """Build genome-wide hg38 retrotransposon Parquet catalog with GENCODE v46 + cCRE metadata."""
    ensure_dirs()
    out_parquet = output_path or (CATALOG_DIR / "hg38_retrotransposons.parquet")
    summary_json = out_parquet.with_name("catalog_summary.json")
    if out_parquet.exists() and not force_rebuild:
        logger.info("Catalog already exists: %s", out_parquet)
        return out_parquet

    rmsk_path = download_rmsk_hg38()
    gtf_df = load_alphagenome_gtf()
    ccre_path = download_encode_ccres()

    logger.info("Parsing RepeatMasker retrotransposons from %s...", rmsk_path)
    rmsk_cols = [
        "bin", "swScore", "milliDiv", "milliDel", "milliIns",
        "genoName", "genoStart", "genoEnd", "genoLeft", "strand",
        "repName", "repClass", "repFamily", "repStart", "repEnd", "repLeft", "id",
    ]
    # Read only needed columns with Polars for speed & low RAM.
    with gzip.open(rmsk_path, "rb") as fh:
        rmsk = pl.read_csv(
            fh,
            separator="\t",
            has_header=False,
            new_columns=rmsk_cols,
            columns=[1, 2, 3, 4, 5, 6, 7, 9, 10, 11, 12],
            schema_overrides={
                "swScore": pl.Int32,
                "milliDiv": pl.Int32,
                "milliDel": pl.Int32,
                "milliIns": pl.Int32,
                "genoName": pl.String,
                "genoStart": pl.Int64,
                "genoEnd": pl.Int64,
                "strand": pl.String,
                "repName": pl.String,
                "repClass": pl.String,
                "repFamily": pl.String,
            },
        )

    rmsk = (
        rmsk.rename(
            {"genoName": "chrom", "genoStart": "start", "genoEnd": "end"}
        )
        .filter(
            pl.col("chrom").is_in(list(CANONICAL_CHROMS))
            & pl.col("repClass").is_in(list(RETROTRANSPOSON_CLASSES))
            & (pl.col("end") > pl.col("start"))
        )
        .with_columns(
            (pl.col("end") - pl.col("start")).alias("length"),
            (
                pl.col("chrom")
                + ":"
                + pl.col("start").cast(pl.String)
                + "-"
                + pl.col("end").cast(pl.String)
                + ":"
                + pl.col("strand")
                + ":"
                + pl.col("repName")
            ).alias("te_id"),
        )
    )
    rmsk = rmsk.with_columns(
        _flag_low_mappability(rmsk["repName"], rmsk["milliDiv"]).alias(
            "low_mappability_risk"
        )
    )
    logger.info("Loaded %d canonical hg38 retrotransposon copies.", rmsk.height)

    # Extract GENCODE v46 protein-coding genes, exons, UTRs, and TSSs.
    logger.info("Indexing GENCODE v46 gene/exon/UTR/TSS intervals...")
    pc_genes = gtf_df[
        (gtf_df["Feature"] == "gene")
        & (gtf_df["gene_type"] == "protein_coding")
        & (gtf_df["Chromosome"].isin(CANONICAL_CHROMS))
    ].copy()
    # AlphaGenome's GTF feather is already 0-based half-open (e.g. TP53 Start=7661778 vs
    # GENCODE 1-based 7661779), so Start/End are used as-is for interval math.
    pc_genes["start0"] = pc_genes["Start"].astype(np.int64)
    pc_genes["end0"] = pc_genes["End"].astype(np.int64)
    # TSS = 5' end of the Ensembl-canonical (MANE Select where defined) transcript. The gene
    # record's own 5' extremity is the most distal TSS of ANY transcript (incl. read-through
    # isoforms) and can sit >50 kb from the principal promoter.
    canon = gtf_df[
        (gtf_df["Feature"] == "transcript")
        & gtf_df["tag"].astype(str).str.contains("Ensembl_canonical", regex=False)
    ]
    canon_tss = pd.Series(
        np.where(
            canon["Strand"] == "+",
            canon["Start"].astype(np.int64),
            canon["End"].astype(np.int64) - 1,
        ),
        index=canon["gene_id"].astype(str).to_numpy(),
    )
    canon_tss = canon_tss[~canon_tss.index.duplicated()]
    gene_extremity_tss = np.where(
        pc_genes["Strand"] == "+", pc_genes["start0"], pc_genes["end0"] - 1
    )
    mapped_tss = pc_genes["gene_id"].astype(str).map(canon_tss)
    pc_genes["tss0"] = np.where(mapped_tss.notna(), mapped_tss, gene_extremity_tss).astype(
        np.int64
    )

    exons_df = gtf_df[
        (gtf_df["Feature"] == "exon")
        & (gtf_df["Chromosome"].isin(CANONICAL_CHROMS))
    ]
    utr_df = gtf_df[
        (gtf_df["Feature"].isin(["UTR", "five_prime_utr", "three_prime_utr"]))
        & (gtf_df["Chromosome"].isin(CANONICAL_CHROMS))
    ]
    transcripts_df = gtf_df[
        (gtf_df["Feature"] == "transcript")
        & (gtf_df["Chromosome"].isin(CANONICAL_CHROMS))
    ]

    # Load ENCODE cCRE BED if available.
    ccre_by_chrom: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    if ccre_path is not None and ccre_path.exists():
        logger.info("Parsing ENCODE cCRE BED from %s...", ccre_path)
        ccre_pl = pl.read_csv(
            ccre_path,
            separator="\t",
            has_header=False,
            truncate_ragged_lines=True,
        )
        # Standard SCREEN cCRE BED: col0=chrom, col1=start, col2=end, col3=id1, col4=id2, col5=ccre_class
        label_col = ccre_pl.columns[5] if len(ccre_pl.columns) >= 6 else ccre_pl.columns[3]
        ccre_pl = ccre_pl.select(
            pl.col(ccre_pl.columns[0]).alias("chrom"),
            pl.col(ccre_pl.columns[1]).cast(pl.Int64).alias("start"),
            pl.col(ccre_pl.columns[2]).cast(pl.Int64).alias("end"),
            pl.col(label_col).cast(pl.String).alias("ccre_class"),
        ).filter(pl.col("chrom").is_in(list(CANONICAL_CHROMS)))
        for chrom, grp in ccre_pl.group_by("chrom"):
            c_name = chrom[0] if isinstance(chrom, tuple) else chrom
            ccre_by_chrom[c_name] = (
                grp["start"].to_numpy(),
                grp["end"].to_numpy(),
                grp["ccre_class"].to_numpy(),
            )

    # Annotate per chromosome using vectorized numpy searchsorted.
    annotated_frames: list[pl.DataFrame] = []
    for chrom_key, grp in rmsk.group_by("chrom", maintain_order=True):
        chrom = chrom_key[0] if isinstance(chrom_key, tuple) else chrom_key
        q_starts = grp["start"].to_numpy()
        q_ends = grp["end"].to_numpy()
        q_mids = (q_starts + q_ends) // 2

        g_chr = pc_genes[pc_genes["Chromosome"] == chrom].sort_values("tss0")
        tss_pos = g_chr["tss0"].to_numpy(dtype=np.int64)
        g_names = g_chr["gene_name"].astype(str).to_numpy()
        g_ids = g_chr["gene_id"].astype(str).to_numpy()
        g_starts = g_chr["start0"].to_numpy(dtype=np.int64)
        g_ends = g_chr["end0"].to_numpy(dtype=np.int64)

        # Nearest protein-coding TSS + count of genes within +/-500kb (AlphaGenome 1Mb context).
        if len(tss_pos) > 0:
            right_idx = np.searchsorted(tss_pos, q_mids, side="left")
            right_clamped = np.minimum(right_idx, len(tss_pos) - 1)
            left_clamped = np.maximum(right_idx - 1, 0)
            dist_right = np.abs(tss_pos[right_clamped] - q_mids)
            dist_left = np.abs(q_mids - tss_pos[left_clamped])
            use_left = dist_left <= dist_right
            nearest_idx = np.where(use_left, left_clamped, right_clamped)
            nearest_dist = np.where(use_left, dist_left, dist_right)
            nearest_gene = g_names[nearest_idx]
            nearest_gene_id = g_ids[nearest_idx]

            lo_500k = np.searchsorted(tss_pos, q_mids - 500_000, side="left")
            hi_500k = np.searchsorted(tss_pos, q_mids + 500_000, side="right")
            n_genes_500k = (hi_500k - lo_500k).astype(np.int32)
        else:
            nearest_dist = np.full(len(q_mids), -1, dtype=np.int64)
            nearest_gene = np.full(len(q_mids), "", dtype=object)
            nearest_gene_id = np.full(len(q_mids), "", dtype=object)
            n_genes_500k = np.zeros(len(q_mids), dtype=np.int32)

        # Exon, UTR, gene-body, and TSS-promoter overlaps.
        ex_chr = exons_df[exons_df["Chromosome"] == chrom]
        ex_s, ex_e = _merge_intervals(
            ex_chr["Start"].to_numpy(dtype=np.int64),
            ex_chr["End"].to_numpy(dtype=np.int64),
        )
        in_exon = _overlaps_merged(q_starts, q_ends, ex_s, ex_e)

        utr_chr = utr_df[utr_df["Chromosome"] == chrom]
        utr_s, utr_e = _merge_intervals(
            utr_chr["Start"].to_numpy(dtype=np.int64),
            utr_chr["End"].to_numpy(dtype=np.int64),
        )
        in_utr = _overlaps_merged(q_starts, q_ends, utr_s, utr_e)

        # All transcript TSS +/-2kb for promoter_2kb (captures alternative/lncRNA TSSs too).
        tx_chr = transcripts_df[transcripts_df["Chromosome"] == chrom]
        tx_tss = np.where(
            tx_chr["Strand"].to_numpy() == "+",
            tx_chr["Start"].to_numpy(dtype=np.int64),
            tx_chr["End"].to_numpy(dtype=np.int64) - 1,
        )
        prom_s, prom_e = _merge_intervals(
            np.maximum(0, tx_tss - 2000), tx_tss + 2000
        )
        in_promoter = _overlaps_merged(q_starts, q_ends, prom_s, prom_e)

        # Host protein-coding gene body overlap (intronic/exonic).
        host_gene = _annotate_point_intervals(
            q_starts, q_ends, g_starts, g_ends, g_names
        )
        in_gene_body = host_gene != "none"

        # Assign mutually exclusive primary genomic compartment.
        compartment = np.full(len(q_starts), "gene_desert", dtype=object)
        compartment[nearest_dist <= 500_000] = "intergenic_distal_500kb"
        compartment[nearest_dist <= 50_000] = "intergenic_proximal_50kb"
        compartment[in_gene_body] = "intronic"
        compartment[in_promoter] = "promoter_2kb"
        compartment[in_exon] = "exon_overlap"
        compartment[in_utr] = "utr_overlap"

        # ENCODE cCRE class overlap.
        if chrom in ccre_by_chrom:
            cs, ce, clab = ccre_by_chrom[chrom]
            # A copy can overlap several cCREs of different classes: assign the class by an
            # explicit priority (promoter > enhancers > other), not by genomic position.
            ccre_class = np.full(len(q_starts), "none", dtype=object)
            present = set(np.unique(clab).tolist())
            ordered = [c for c in CCRE_CLASS_PRIORITY if c in present] + sorted(
                present - set(CCRE_CLASS_PRIORITY)
            )
            for cls in reversed(ordered):
                m_cls = clab == cls
                hit_cls = _annotate_point_intervals(
                    q_starts, q_ends, cs[m_cls], ce[m_cls], clab[m_cls]
                )
                ccre_class = np.where(hit_cls != "none", hit_cls, ccre_class)
        else:
            ccre_class = np.full(len(q_starts), "none", dtype=object)

        annotated_frames.append(
            grp.with_columns(
                pl.Series("nearest_gene_name", nearest_gene.astype(str)),
                pl.Series("nearest_gene_id", nearest_gene_id.astype(str)),
                pl.Series("nearest_tss_dist", nearest_dist),
                pl.Series("n_genes_within_500kb", n_genes_500k),
                pl.Series("host_gene_name", host_gene.astype(str)),
                pl.Series("genomic_compartment", compartment.astype(str)),
                pl.Series("ccre_class", ccre_class.astype(str)),
                pl.Series("overlaps_exon", in_exon),
                pl.Series("overlaps_utr", in_utr),
                pl.Series("overlaps_promoter_2kb", in_promoter),
            )
        )

    full_df = pl.concat(annotated_frames)
    full_df.write_parquet(out_parquet, compression="zstd")
    logger.info("Saved genome-wide catalog (%d rows) to %s", full_df.height, out_parquet)

    # Save summary stats.
    summary = {
        "total_retrotransposon_copies": int(full_df.height),
        "by_repClass": {
            row["repClass"]: int(row["len"])
            for row in full_df.group_by("repClass").len().iter_rows(named=True)
        },
        "by_genomic_compartment": {
            row["genomic_compartment"]: int(row["len"])
            for row in full_df.group_by("genomic_compartment").len().iter_rows(named=True)
        },
        "by_ccre_class": {
            row["ccre_class"]: int(row["len"])
            for row in full_df.group_by("ccre_class").len().iter_rows(named=True)
        },
        "low_mappability_risk_count": int(full_df["low_mappability_risk"].sum()),
        "ccre_overlapping_copies": int(full_df.filter(pl.col("ccre_class") != "none").height),
    }
    summary_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return out_parquet
