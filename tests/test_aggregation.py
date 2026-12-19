"""Offline unit tests for replicate aggregation, Tau tissue specificity, and empirical z-scoring."""

import numpy as np
import pandas as pd
import pytest

from alpha_transpo.aggregate import aggregate_replicate_scores, compute_tau


def test_compute_tau():
    # Strictly tissue-specific
    assert pytest.approx(compute_tau(np.array([1.0, 0.0, 0.0, 0.0])), abs=1e-6) == 1.0
    # Completely ubiquitous
    assert pytest.approx(compute_tau(np.array([0.8, 0.8, 0.8, 0.8])), abs=1e-6) == 0.0
    # Zero vector
    assert compute_tau(np.array([0.0, 0.0])) == 0.0


def test_aggregate_separates_tissues_and_functionalities_and_filters_artifacts():
    cohort = pd.DataFrame(
        [
            {
                "te_id": "TE_POS",
                "pilot_group": "positive_control",
                "pilot_label": "pos_enhancer",
                "expected_mechanism": "gene_expression",
                "chrom": "chr1",
                "start": 1000,
                "end": 1500,
                "length": 500,
                "strand": "+",
                "repName": "MER41B",
                "repClass": "LTR",
                "repFamily": "ERV1",
                "milliDiv": 120,
                "low_mappability_risk": False,
                "genomic_compartment": "intergenic_proximal_50kb",
                "ccre_class": "dELS",
                "nearest_gene_name": "AIM2",
                "nearest_tss_dist": 1200,
            },
            {
                "te_id": "TE_NEG1",
                "pilot_group": "negative_control",
                "pilot_label": "neg_1",
                "expected_mechanism": "none",
                "chrom": "chr1",
                "start": 50000,
                "end": 50500,
                "length": 500,
                "strand": "+",
                "repName": "MER41B",
                "repClass": "LTR",
                "repFamily": "ERV1",
                "milliDiv": 130,
                "low_mappability_risk": False,
                "genomic_compartment": "intergenic_proximal_50kb",
                "ccre_class": "none",
                "nearest_gene_name": "GENE2",
                "nearest_tss_dist": 25000,
            },
            {
                "te_id": "TE_NEG2",
                "pilot_group": "negative_control",
                "pilot_label": "neg_2",
                "expected_mechanism": "none",
                "chrom": "chr2",
                "start": 60000,
                "end": 60500,
                "length": 500,
                "strand": "-",
                "repName": "MER41B",
                "repClass": "LTR",
                "repFamily": "ERV1",
                "milliDiv": 140,
                "low_mappability_risk": False,
                "genomic_compartment": "intergenic_proximal_50kb",
                "ccre_class": "none",
                "nearest_gene_name": "GENE3",
                "nearest_tss_dist": 30000,
            },
        ]
    )

    rows = []
    # TE_POS: strong consistent activating RNA-seq effect in Macrophage (ALT < REF => negative raw_score),
    # weak in Liver, plus low-magnitude artifact with high quantile in Brain (must fail magnitude filter).
    for rep, val_mac, val_liv, val_brain in [
        (0, -1.20, -0.05, -0.03),
        (1, -1.10, -0.04, -0.02),
        (2, -1.30, -0.06, -0.04),
    ]:
        for bio, curie, val, q in [
            ("macrophage", "CL:0000235", val_mac, -0.9999),
            ("liver", "UBERON:0002107", val_liv, -0.50),
            ("brain", "UBERON:0000955", val_brain, -0.9995),  # High quantile + tiny raw -> artifact!
        ]:
            rows.append(
                {
                    "te_id": "TE_POS",
                    "rep_idx": rep,
                    "seed": rep,
                    "perturbed_len": 500,
                    "functionality": "gene_expression",
                    "output_type_str": "RNA_SEQ",
                    "biosample_name": bio,
                    "biosample_type": "primary cell",
                    "ontology_curie": curie,
                    "gene_name": "AIM2",
                    "gene_id": "ENSG00000163568",
                    "histone_mark": "",
                    "transcription_factor": "",
                    "track_name": f"{bio}_rna",
                    "raw_score": val,
                    "quantile_score": q,
                }
            )
    # Negatives: small background noise
    for neg_id, v in [("TE_NEG1", -0.04), ("TE_NEG2", -0.06)]:
        for rep in range(3):
            rows.append(
                {
                    "te_id": neg_id,
                    "rep_idx": rep,
                    "seed": rep,
                    "perturbed_len": 500,
                    "functionality": "gene_expression",
                    "output_type_str": "RNA_SEQ",
                    "biosample_name": "macrophage",
                    "biosample_type": "primary cell",
                    "ontology_curie": "CL:0000235",
                    "gene_name": "GENE2",
                    "gene_id": "ENSG2",
                    "histone_mark": "",
                    "transcription_factor": "",
                    "track_name": "mac_rna",
                    "raw_score": v,
                    "quantile_score": -0.4,
                }
            )

    raw_df = pd.DataFrame(rows)
    out = aggregate_replicate_scores(raw_df, cohort, n_expected_seeds=3)

    by_te = out["by_te_summary"]
    by_func = out["by_functionality"]
    by_tf = out["by_tissue_and_functionality"]

    # TE_POS must rank #1 with high empirical z-score and inferred activating effect.
    assert by_te.iloc[0]["te_id"] == "TE_POS"
    assert by_te.iloc[0]["top_functionality"] == "gene_expression"
    assert by_te.iloc[0]["top_biosample"] == "macrophage"
    assert by_te.iloc[0]["max_empirical_z"] > 10.0

    # Tissue separation: macrophage passes magnitude filter, brain artifact does NOT.
    pos_tf = by_tf[by_tf["te_id"] == "TE_POS"].set_index("biosample_name")
    assert bool(pos_tf.loc["macrophage", "passes_magnitude_filter"]) is True
    assert pos_tf.loc["macrophage", "inferred_te_effect"] == "activating"
    assert bool(pos_tf.loc["brain", "passes_magnitude_filter"]) is False

    # High tissue specificity Tau for macrophage-restricted enhancer
    pos_expr = by_func[
        (by_func["te_id"] == "TE_POS") & (by_func["functionality"] == "gene_expression")
    ].iloc[0]
    assert pos_expr["tissue_specificity_tau"] > 0.9
    assert pos_expr["n_tissues_active"] == 1
