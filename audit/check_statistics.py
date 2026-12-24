"""Read-only checks on the five completed runs. Run from the repository root."""
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy.stats import false_discovery_control as bh
from scipy.stats import norm, rankdata

from alpha_transpo.aggregate import _ccre_stratum, empirical_pvalues, stratified_exact_enrichment
from alpha_transpo.perturb import choose_perturbation_window


def ranks(frame, detail=False):
    """Reconstruct rank tests from within-stratum rank variances."""
    rows = []
    keys = ["null_stratum"] + (["genomic_compartment"] if detail else [])
    for func, g in frame.groupby("functionality"):
        ctrl = g.is_null_control
        overlap = g.ccre_class.fillna("none") != "none"
        for name, keep in [("all", np.ones(len(g), dtype=bool)), ("cCRE", overlap), ("non_cCRE", ~overlap)]:
            if (keep & ~ctrl).sum() < 10:
                continue
            score = var = wins = nd = nc = 0
            for _, h in g[ctrl | keep].groupby(keys):
                n = len(h)
                m = int((~h.is_null_control).sum())
                if m == 0:
                    continue
                assert m < n
                r = rankdata(h.scoring_magnitude)
                rank_sum = r[~h.is_null_control.to_numpy()].sum()
                score += (rank_sum - m * (n + 1) / 2) / (n + 1)
                var += m * (n - m) * r.var(ddof=1) / n / (n + 1)**2
                wins += (rank_sum - m * (m + 1) / 2) / (n - m)
                nd += m
                nc += n - m
            p = 2 * norm.sf(abs(score) / np.sqrt(var)) if var else 1.
            rows.append((func, name, p, wins / nd, nc))
    out = pd.DataFrame(rows, columns=["functionality", "discovery_subset", "p", "auc", "used"])
    out["q"] = bh(out.p)
    return out.set_index(["functionality", "discovery_subset"])


def check_windows(root, t, cache=None, *, strict=False):
    s = pd.read_parquet(root / "stage1_atlas_summary.parquet", columns=["te_id", "hotspot_pos_1based"])
    print("Stage 1 rows, unique IDs, missing IDs", len(s), s.te_id.nunique(), (~t.index.isin(s.te_id)).sum())
    hotspots = s.set_index("te_id").hotspot_pos_1based.to_dict()
    if strict:
        assert s.te_id.is_unique and t.index.isin(s.te_id).all()
    if cache is None:
        cache = Path("data/cache") / (root.name.split("_")[0] + "_stage2_v2")
    old = root.parent / "previous_windows" / root.name
    counts = dict(missing=0, mismatch=0, testable_missing=0, testable_mismatch=0)
    for tid, row in t[t.length > 1500].iterrows():
        file = cache / (tid.replace(":", "_").replace("/", "_") + ".parquet")
        if old.is_dir() and (old/file.name).exists():
            file = old/file.name
        a = pq.read_table(file, columns=["rep_idx", "perturbed_start0", "perturbed_end0"]).to_pandas()
        assert set(a.rep_idx) == {0, 1, 2}
        spans = a[["perturbed_start0", "perturbed_end0"]].drop_duplicates()
        assert len(spans) == 1
        pos = hotspots.get(tid)
        missing = pd.isna(pos)
        expected = choose_perturbation_window(row.start, row.end, hotspot_pos_1based=None if missing else pos)
        mismatch = tuple(spans.iloc[0]) != expected
        if missing or mismatch:
            assert row.pilot_group == "negative_control"
            key = "missing" if missing else "mismatch"
            counts[key] += 1
            counts["testable_" + key] += int(row.testable)
    if strict:
        assert not any(counts.values()), counts
    print("Long controls", counts)


def check_network(root, d):
    path = root / "networks/tf_x_subfamily_enrichment.tsv"
    if not path.exists():
        return
    pairs = pd.read_csv(path, sep="\t")
    edges = pd.read_csv(path.parent / "tf_to_te_edges.tsv", sep="\t")
    u = d[d.functionality == "tf_binding"]
    strata = (_ccre_stratum(u.ccre_class) + "|" + u.null_stratum.astype(str)).to_numpy()
    bound = {tf: u.te_id.isin(g.te_id).to_numpy() for tf, g in edges.groupby("transcription_factor")}
    vals = [stratified_exact_enrichment(u.repName == r.repName, bound[r.transcription_factor], strata)[0]
            for r in pairs.itertuples()]
    pairs["revised_q"] = bh(vals)
    print("TF enrichment using cCRE x null stratum in the same pair family")
    print(pairs[(pairs.fdr_q <= .05) | (pairs.revised_q <= .05)][
        ["transcription_factor", "repName", "fdr_q", "revised_q"]].to_string(index=False))


def audit(root):
    print("\n", root)
    t = pd.read_parquet(root / "by_te_summary.parquet").set_index("te_id", verify_integrity=True)
    full = pd.read_parquet(root / "by_functionality.parquet")
    assert set(full.te_id) == set(t.index) and full.n_seeds_run.eq(3).all()
    assert len(full) == 8 * len(t) and not full.duplicated(["te_id", "functionality"]).any()
    f = full[full.testable].copy()
    d, c = f[~f.is_null_control], f[f.is_null_control].copy()
    keys = ["null_stratum", "functionality"]
    for _, g in f.groupby(keys):
        ctrl = g.is_null_control
        x = g.scoring_magnitude.to_numpy()
        ref = x[ctrl]
        ge = (x[:, None] <= ref).sum(axis=1)
        extra = (~ctrl).astype(int)
        np.testing.assert_allclose((ge + extra) / (len(ref) + extra), g.empirical_p)
    # Refit with the repo estimator to check stored values, not the model assumptions.
    for _, g in f.groupby("functionality"):
        refit = empirical_pvalues(g.scoring_magnitude, g.is_null_control, g.null_stratum)
        np.testing.assert_allclose(refit["p_tail"], g.tail_model_p, rtol=1e-6)
    for p, q, hit in [("empirical_p", "fdr_q", "empirical_hit"),
                      ("tail_model_p", "tail_model_fdr_q", "tail_model_hit")]:
        np.testing.assert_allclose(bh(d[p]), d[q])
        assert ((d[q] <= .05) & d.passes_magnitude_filter).equals(d[hit])
        print(q, "minimum, tests called, copies called", d[q].min(), d[hit].sum(), d[d[hit]].te_id.nunique())
    print("Testable discoveries and controls", d.te_id.nunique(), c.te_id.nunique())
    n = c.groupby(["null_stratum", "repFamily"]).size() / 8
    family_n = d.join(n.rename("n"), on=["null_stratum", "repFamily"]).n.fillna(0)
    print("Copies with zero or <80 same-family controls", (family_n == 0).sum()/8, (family_n < 80).sum()/8)
    print("Genic UTR fractions in discoveries and controls",
          [g[g.context_class == "genic_element"].genomic_compartment.eq("utr_overlap").mean() for g in (d, c)])
    print("Pooled and standardized projections", len(d) * c.tail_model_hit.mean(),
          (d.groupby(keys).size() * c.groupby(keys).tail_model_hit.mean()).sum())
    c["avi"] = c.te_id.map(t.max_avi_phred)
    c["high"] = c.groupby(keys).avi.rank(pct=True) > .9
    print(c[c.avi.notna()].groupby("high").agg(tests=("te_id", "size"), rate=("tail_model_hit", "mean"),
          empirical05=("empirical_p", lambda s: (s <= .05).mean())))
    g = ranks(f)
    saved = pd.read_csv(root / "group_level_tests.tsv", sep="\t").set_index(g.index.names).loc[g.index]
    np.testing.assert_allclose(g.q, saved.bh_q, atol=1e-14)
    missing = saved.prob_discovery_exceeds_control.isna()
    if missing.any():
        print("Undefined reported AUC vs rank AUC", g[missing])
    np.testing.assert_allclose(g.auc[~missing], saved.prob_discovery_exceeds_control[~missing], atol=.000051)
    print("Controls used vs reported", g.assign(reported=saved.n_controls).groupby(level=1)[["used","reported"]].first())
    other = ranks(f, detail=True)
    print("Changes with compartment stratification")
    print(g.join(other, rsuffix="_fine").loc[(g.q <= .05) != (other.q <= .05)])
    print("Polyadenylation AUC", g.loc[("polyadenylation","all"),"auc"], other.loc[("polyadenylation","all"),"auc"])
    check_windows(root, t)
    check_network(root, d)


if __name__ == "__main__":
    import sys
    base = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("data/pre_statistics_revision")
    for name in ["pilot", "tier5a", "sva_genomewide", "alu_genomewide", "line1_genomewide"]:
        audit(base / name)
