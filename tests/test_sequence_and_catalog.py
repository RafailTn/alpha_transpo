"""Offline unit tests for sequence shuffling, coordinate logic, and functionality mappings."""

from collections import Counter

import numpy as np
import pytest

from alpha_transpo.atlas_prescreen import cdf_to_phred
from alpha_transpo.catalog import _merge_intervals, _overlaps_merged
from alpha_transpo.config import (
    ALL_FUNCTIONALITIES,
    ATLAS_FEATURE_TO_FUNCTIONALITY,
    DIFFERENTIAL_SCORER_KEYS,
    build_atlas_locus_url,
    build_atlas_variant_url,
    map_output_type_to_functionality,
)
from alpha_transpo.perturb import choose_perturbation_window
from alpha_transpo.sequence import deterministic_seed_for_te, dinuc_shuffle


def _dinuc_counts(seq: str) -> Counter:
    return Counter(seq[i : i + 2] for i in range(len(seq) - 1))


def test_dinuc_shuffle_preserves_invariants():
    rng = np.random.default_rng(7)
    seq = "".join(rng.choice(list("ACGT"), size=400))
    shuf1 = dinuc_shuffle(seq, seed=101)
    shuf2 = dinuc_shuffle(seq, seed=202)

    assert len(shuf1) == len(seq)
    assert shuf1[0] == seq[0]
    assert shuf1[-1] == seq[-1]
    assert Counter(shuf1) == Counter(seq)
    assert _dinuc_counts(shuf1) == _dinuc_counts(seq)
    assert "N" not in shuf1
    assert shuf1 != seq
    assert shuf1 != shuf2


def test_dinuc_shuffle_deterministic_and_edge_cases():
    seq = "ACGTACGTCCGGTTAACCGGTTAA"
    assert dinuc_shuffle(seq, seed=99) == dinuc_shuffle(seq, seed=99)
    assert dinuc_shuffle("AAAA", seed=1) == "AAAA"
    assert dinuc_shuffle("ACG", seed=1) == "ACG"
    assert deterministic_seed_for_te("chr1:10-20:+:AluSx", 0) != deterministic_seed_for_te(
        "chr1:10-20:+:AluSx", 1
    )


def test_functionality_mappings_cover_all_scorers():
    mapped = {map_output_type_to_functionality(k) for k in DIFFERENTIAL_SCORER_KEYS}
    assert mapped == set(ALL_FUNCTIONALITIES)
    assert map_output_type_to_functionality("OutputType.RNA_SEQ") == "gene_expression"
    assert set(ATLAS_FEATURE_TO_FUNCTIONALITY.values()) == set(ALL_FUNCTIONALITIES)


def test_perturbation_window_selection():
    # Short TE -> full span
    assert choose_perturbation_window(1000, 1400, max_window_bp=1500) == (1000, 1400)
    # Long TE -> centered on 1-based hotspot, clamped inside TE
    p_s, p_e = choose_perturbation_window(
        10_000, 16_000, max_window_bp=1500, hotspot_pos_1based=10_200
    )
    assert p_s == 10_000 and p_e == 11_500
    p_s2, p_e2 = choose_perturbation_window(
        10_000, 16_000, max_window_bp=1500, hotspot_pos_1based=13_000
    )
    assert p_e2 - p_s2 == 1500
    assert p_s2 <= 12_999 < p_e2


def test_interval_merging_and_overlap():
    ms, me = _merge_intervals(np.array([10, 15, 50]), np.array([20, 30, 60]))
    assert list(ms) == [10, 50]
    assert list(me) == [30, 60]
    ov = _overlaps_merged(
        np.array([5, 25, 30, 55]),
        np.array([10, 35, 50, 56]),
        ms,
        me,
    )
    assert list(ov) == [False, True, False, True]


def test_atlas_urls_and_phred():
    tail, phred = cdf_to_phred(0.99)
    assert pytest.approx(tail, rel=1e-6) == 0.01
    assert pytest.approx(phred, rel=1e-4) == 20.0

    locus_url = build_atlas_locus_url("chr1", 99, 200, biosample="K562")
    assert "q=chr1:100-200" in locus_url
    assert "m=locus" in locus_url
    assert "BIOSAMPLE_NAME:K562" in locus_url

    var_url = build_atlas_variant_url("chr1:100:A>G")
    assert "m=variant" in var_url
    assert "avi" in var_url


def test_dinuc_shuffle_terminal_base_without_outgoing_edge():
    seq = "AAGAAGAGGAAGGAGAAC"  # 'C' occurs only as the last base
    shuf = dinuc_shuffle(seq, seed=3)
    assert len(shuf) == len(seq) and shuf[0] == "A" and shuf[-1] == "C"
    assert _dinuc_counts(shuf) == _dinuc_counts(seq)


def test_dinuc_shuffle_is_uniform_over_small_space():
    # All dinucleotide-preserving rearrangements of a short sequence should be sampled
    # with roughly equal frequency (Altschul-Erickson correctness check).
    seq = "ACGACTAGCA"
    counts = Counter(dinuc_shuffle(seq, seed=s, max_attempts=1) for s in range(6000))
    assert all(_dinuc_counts(k) == _dinuc_counts(seq) for k in counts)
    freqs = [v / 6000 for v in counts.values()]
    assert max(freqs) / min(freqs) < 1.5
