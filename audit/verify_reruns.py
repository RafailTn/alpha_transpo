"""Validate the revised outputs, using the original audit's rank implementation."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control as bh
from check_statistics import ranks, check_windows
from alpha_transpo.aggregate import empirical_pvalues


def verify(root):
    t = pd.read_parquet(root / 'by_te_summary.parquet').set_index('te_id', verify_integrity=True)
    full = pd.read_parquet(root / 'by_functionality.parquet')
    assert set(t.index) == set(full.te_id) and len(full) == 8*len(t)
    assert full.n_seeds_run.eq(3).all() and not full.duplicated(['te_id','functionality']).any()
    assert full.loc[~full.testable, ['empirical_p','tail_model_p','fdr_q','tail_model_fdr_q']].isna().all().all()
    f = full[full.testable]
    for _, g in f.groupby(['null_stratum','functionality']):
        assert g.repFamily.nunique() == g.genomic_compartment.nunique() == 1
        ctrl = g.is_null_control
        assert ctrl.sum() >= 80 and (~ctrl).any()
        assert .8 <= g[ctrl].perturbed_len.median()/g[~ctrl].perturbed_len.median() <= 1.25
        x = g.scoring_magnitude.to_numpy()
        ge = (x[:,None] <= x[ctrl]).sum(axis=1)
        extra = (~ctrl).astype(int)
        np.testing.assert_allclose((ge + extra)/(ctrl.sum()+extra), g.empirical_p)
    for _, g in f.groupby('functionality'):
        fit = empirical_pvalues(g.scoring_magnitude, g.is_null_control, g.null_stratum)
        np.testing.assert_allclose(g.tail_model_p, fit['p_tail'], rtol=1e-6)
    d = f[~f.is_null_control]
    for p,q,flag in [('empirical_p','fdr_q','empirical_hit'),('tail_model_p','tail_model_fdr_q','tail_model_hit')]:
        if len(d):
            np.testing.assert_allclose(bh(d[p].where(d.passes_magnitude_filter, 1.)), d[q])
            assert (d[q].le(d.fdr_alpha) & d.passes_magnitude_filter).equals(d[flag])
        assert not full.loc[~full.testable,flag].any()
        assert set(d[d[flag]].te_id) == set(t[(t.pilot_group!='negative_control') & t[f'n_{flag}_functionalities'].gt(0)].index)
    saved = pd.read_csv(root / 'group_level_tests.tsv',sep='\t')
    if len(d) >= 80:
        g = ranks(f)
        tab = saved.set_index(g.index.names).loc[g.index]
        np.testing.assert_allclose(g.q,tab.bh_q,atol=1e-14)
        np.testing.assert_allclose(g.auc,tab.prob_discovery_exceeds_control,atol=.000051)
        assert np.array_equal(g.used,tab.n_controls)
    else:
        assert saved.empty
    staged_cache = root.parent / (root.name + "_cache")
    check_windows(root, t, staged_cache if staged_cache.is_dir() else None, strict=True)
    if (root / "stage3_coverage.tsv").exists():
        coverage = pd.read_csv(root / "stage3_coverage.tsv", sep="\t")
        assert coverage.te_id.is_unique and coverage.te_id.isin(d.te_id).all()
        scores = pd.read_parquet(root / "stage3_v2_followup.parquet")
        assert set(coverage.loc[coverage.returned, "te_id"]) == set(scores.te_id)
        assert not scores.duplicated(["te_id", "v2_output_type"]).any()
        assert scores.v2_n_features_scored.gt(0).all()
        selected = t.loc[coverage.te_id]
        status = np.select([selected.n_empirical_hit_functionalities.gt(0),
                            selected.n_tail_model_hit_functionalities.gt(0)],
                           ["empirical_screen", "tail_model_exploratory"], default="illustrative")
        assert np.array_equal(status, coverage.evidence)
        assert scores.evidence.eq(scores.te_id.map(coverage.set_index("te_id").evidence)).all()
        print(root.name, "v2 returned", coverage.returned.sum(), "of", len(coverage))
    if (root/'networks').exists():
        for name in ['te_to_gene_edges','tf_to_te_edges','te_to_polyadenylation_gene_edges','te_to_splicing_gene_edges']:
            edges=pd.read_csv(root/f'networks/{name}.tsv',sep='\t')
            assert 'evidence' in edges and set(edges.te_id).issubset(set(d[d.empirical_hit|d.tail_model_hit].te_id))
    print(root.name, 'verified',len(t),len(d)//8,d.empirical_hit.sum(),d.tail_model_hit.sum(),d[d.tail_model_hit].te_id.nunique(), flush=True)


if __name__ == '__main__':
    base=Path(sys.argv[1]) if len(sys.argv)>1 else Path('results')
    for name in ['pilot','tier5a','sva_genomewide','alu_genomewide','line1_genomewide']:
        verify(base/name)
