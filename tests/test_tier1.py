"""Offline unit tests for Tier 1 progressive cohort builder and streaming Parquet merge."""

from __future__ import annotations

from pathlib import Path

import polars as pl

from alpha_transpo.atlas_prescreen import _concat_parquet_streaming
from alpha_transpo.tier1 import MILESTONE_ORDER, build_tier1_cohort


def test_build_tier1_cohort_sva_first_progressive_order(tmp_path: Path) -> None:
    cat = pl.DataFrame(
        {
            "te_id": [f"te_{i}" for i in range(13)],
            "chrom": ["chr1"] * 13,
            "start": [1000 * i for i in range(13)],
            "end": [1000 * i + 300 for i in range(13)],
            "length": [300] * 10 + [50, 300, 60],
            "strand": ["+"] * 13,
            "repName": ["AluSx"] * 6 + ["L1PA2"] * 3 + ["SVA_D", "AluY", "LTR41B", "SVA_F"],
            "repClass": ["SINE"] * 6 + ["LINE"] * 3 + ["Retroposon", "SINE", "LTR", "Retroposon"],
            "repFamily": ["Alu"] * 6 + ["L1"] * 3 + ["SVA", "Alu", "ERV1", "SVA"],
            "milliDiv": [100] * 13,
            "low_mappability_risk": [False] * 13,
            "genomic_compartment": ["intergenic"] * 13,
            "ccre_class": [
                "PLS",
                "pELS",
                "CA-CTCF",
                "dELS",
                "none",
                "none",
                "none",
                "none",
                "none",
                "none",
                "PLS",
                "PLS",
                "none",
            ],
            "overlaps_exon": [False] * 4 + [True] + [False] * 8,
            "overlaps_utr": [False] * 5 + [True] + [False] * 7,
            "overlaps_promoter_2kb": [False] * 6 + [True] + [False] * 6,
            "nearest_gene_name": ["G1"] * 13,
            "nearest_tss_dist": [50000] * 13,
            "n_genes_within_500kb": [3] * 13,
        }
    )
    cat_path = tmp_path / "cat.parquet"
    out_path = tmp_path / "tier1.parquet"
    cat.write_parquet(cat_path)

    build_tier1_cohort(
        catalog_path=cat_path,
        output_path=out_path,
        families=("L1", "Alu", "SVA"),
        min_length=80,
        sva_first=True,
        keep_all_sva_lengths=True,
        n_null_controls=1,
        seed=123,
    )
    res = pl.read_parquet(out_path)
    # te_10 (Alu 50bp) & te_11 (LTR) filtered out; te_12 (SVA 60bp) kept -> 11 rows remain.
    assert res.height == 11
    assert set(res["repFamily"].to_list()) <= {"L1", "Alu", "SVA"}

    # Check milestones appear in strictly non-decreasing MILESTONE_ORDER.
    order_idx = {m: i for i, m in enumerate(MILESTONE_ORDER)}
    idxs = [order_idx[m] for m in res["milestone"].to_list()]
    assert idxs == sorted(idxs)

    # All SVAs come first in M0_SVA_all_genome_wide!
    assert res.head(2)["repFamily"].to_list() == ["SVA", "SVA"]
    assert res.filter(pl.col("milestone") == "M0_SVA_all_genome_wide").height == 2
    assert res.filter(pl.col("milestone") == "M0b_empirical_null_controls").height == 1
    assert res.filter(pl.col("pilot_group") == "negative_control").height == 1
    assert res.filter(pl.col("milestone") == "M1_tier4_PLS_pELS").height == 2
    assert res.filter(pl.col("milestone") == "M2_tier3_CTCF_exon_UTR").height == 3
    assert res.filter(pl.col("milestone") == "M3_tier2_other_cCRE_prom").height == 2
    assert res.filter(pl.col("milestone") == "M4_tier1_non_cCRE").height == 1


def test_concat_parquet_streaming(tmp_path: Path) -> None:
    paths = []
    for i in range(3):
        p = tmp_path / f"chunk_{i}.parquet"
        pl.DataFrame({"a": [i, i + 10], "b": [f"x{i}", f"y{i}"]}).write_parquet(p)
        paths.append(p)
    out = tmp_path / "merged.parquet"
    n = _concat_parquet_streaming(paths, out)
    assert n == 6
    merged = pl.read_parquet(out)
    assert merged.height == 6
    assert merged["a"].to_list() == [0, 10, 1, 11, 2, 12]
