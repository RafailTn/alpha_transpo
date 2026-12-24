from itertools import combinations

import numpy as np
import pandas as pd
import polars as pl
import pytest

from alpha_transpo.aggregate import (
    expected_strict_maxima, group_level_tests, load_stage2_cache, stratified_rank_test,
)
from alpha_transpo.atlas_prescreen import _complete_chunk
from alpha_transpo.config import ALL_FUNCTIONALITIES
from alpha_transpo.diagnostics import atlas_sensitivity
from alpha_transpo.perturb import _compatible_cache
from alpha_transpo.sequence import deterministic_seed_for_te


def test_checkpoint_requires_exact_membership_and_full_grid():
    summary = pl.DataFrame({"te_id": ["a", "b"]})
    grid = summary.join(pl.DataFrame({"functionality": ALL_FUNCTIONALITIES}), how="cross")
    assert _complete_chunk(summary, grid, ["b", "a"])
    assert not _complete_chunk(summary, grid, ["a", "c"])
    assert not _complete_chunk(summary, pl.concat([grid[1:], grid[1:2]]), ["a", "b"])
    assert not _complete_chunk(summary, grid[:-1], ["a", "b"])


def test_stage2_cache_identity_and_span(tmp_path):
    a = pd.DataFrame([dict(te_id="x", variant_scorer="abc", perturbed_start0=12,
                           perturbed_end0=112, perturbed_len=100, rep_idx=0,
                           seed=deterministic_seed_for_te("x", 0))])
    assert _compatible_cache(a, "x", (12,112), .05)
    assert not _compatible_cache(a, "x", (13,113), .05)
    assert not _compatible_cache(a, "x", (12,112), .01)
    a.to_parquet(tmp_path / "x.parquet")
    with pytest.raises(ValueError, match="stale"):
        load_stage2_cache(tmp_path, {"x"}, {"x": (13,113)})
    a.drop(columns="variant_scorer").to_parquet(tmp_path / "x.parquet")
    with pytest.raises(ValueError, match="scorer identity"):
        load_stage2_cache(tmp_path)


@pytest.mark.parametrize("scores", [[0,0,0,0,0], [1,2,2,3,3], [0,1,2,3,4]])
def test_tied_strict_maximum_against_exhaustive_permutations(scores):
    g = pd.DataFrame(dict(scoring_magnitude=scores, null_stratum=1,
                          is_null_control=[True,True,False,False,False]))
    counts = [sum(x > max(pair) for x in scores) for pair in combinations(scores, 2)]
    assert expected_strict_maxima(g) == pytest.approx(np.mean(counts))
    if max(scores) == 0:
        z, p, auc = stratified_rank_test(scores,g.is_null_control,g.null_stratum)
        assert np.isnan(z) and p == 1 and auc == .5


def test_group_counts_only_participating_controls():
    g = pd.DataFrame(dict(is_null_control=[False]*10+[True]*10, testable=True,
                          null_stratum=[0]*16+[1]*4, functionality="splicing",
                          scoring_magnitude=0, empirical_p=[1]*16+[.01]*4,
                          exceeds_all_controls=False, empirical_hit=False, tail_model_hit=False))
    result = group_level_tests(g).iloc[0]
    assert result.n_controls == 6 and result["frac_controls_p_le_0.05"] == 0
    assert result.expected_exceed_all == 0 and result.bh_q == 1


def test_held_out_diagnostic_checks_chromosome_annotation_and_atlas():
    g = pd.DataFrame(dict(te_id=list("abcdef"), repFamily="L1", functionality="tf_binding",
                          is_null_control=[False]+[True]*5, context_class="intronic",
                          ccre_class=["none"]*5+["PLS"], perturbed_len=200,
                          chrom=["chr1","chr1","chr2","chr2","chr3","chr4"],
                          max_avi_phred=[20,20,20,20,14,20], scoring_magnitude=[5,6,1,3,8,2]))
    a = atlas_sensitivity(g, minimum=2).set_index("te_id")
    assert "f" not in a.index
    assert a.loc["a","n_other_chrom"] == 3 and a.loc["a","n_avi_matched"] == 2
    assert a.loc["a","avi_matched_p_tf_binding"] == pytest.approx(1/3)
    assert np.isnan(a.loc["e","avi_matched_p_tf_binding"])
