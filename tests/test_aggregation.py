"""Offline unit tests for replicate aggregation, Tau, matched-null calibration and enrichment."""

import numpy as np
import pandas as pd
import pytest

from alpha_transpo.aggregate import (
    _bh_fdr,
    aggregate_replicate_scores,
    assign_length_bins,
    compute_tau,
    empirical_pvalues,
    length_stratified_phred_percentile,
    stratified_exact_enrichment,
)
from alpha_transpo.perturb import _compact_tidy_scores, functionality_for_scorer

LFC = "GeneMaskLFCScorer(requested_output=RNA_SEQ)"
POLYA = "PolyadenylationScorer()"
DNASE = "CenterMaskScorer(requested_output=DNASE, width=501, aggregation_type=DIFF_LOG2_SUM)"


def test_compute_tau():
    assert compute_tau(np.array([1.0, 0.0, 0.0, 0.0])) == pytest.approx(1.0)
    assert compute_tau(np.array([0.8, 0.8, 0.8, 0.8])) == pytest.approx(0.0)
    # One detected tissue out of 100 measured is maximally specific, not "ubiquitous".
    assert compute_tau(np.array([5.0]), n_total=100) == pytest.approx(1.0)
    # Undetected tissues count as zeros.
    assert compute_tau(np.array([1.0, 1.0]), n_total=4) == pytest.approx(2.0 / 3.0)
    # Undefined cases are NaN rather than a misleading 0.
    assert np.isnan(compute_tau(np.array([5.0])))
    assert np.isnan(compute_tau(np.array([0.0, 0.0])))


def test_bh_fdr_matches_reference():
    p = np.array([0.001, 0.008, 0.039, 0.041, 0.042, 0.06, 0.074, 0.205, 0.212, 0.216])
    q = _bh_fdr(p)
    assert q[0] == pytest.approx(0.01)
    assert q[1] == pytest.approx(0.04)
    assert np.all(np.diff(q[np.argsort(p)]) >= -1e-12)
    assert np.all(q >= p)


def test_empirical_pvalues_and_leave_one_out():
    stat = np.array([0.1, 0.2, 0.3, 0.4, 0.5, 0.0, 0.35])
    is_null = np.array([True, True, True, True, False, False, False])
    bins = np.zeros(7, dtype=int)
    pv = empirical_pvalues(stat, is_null, bins)
    p = pv["p"]
    assert not pv["used_tail"].any() and not pv["tail_available"].any()  # too few controls
    assert np.allclose(p, pv["p_tail"])
    assert p[4] == pytest.approx(1 / 5) and pv["exceeds_all"][4]  # above every control
    assert p[6] == pytest.approx(2 / 5) and not pv["exceeds_all"][6]  # one control >= 0.35
    assert p[5] == 1.0  # zero statistic is never significant
    # Controls: leave-one-out, largest control gets 1/n.
    assert p[3] == pytest.approx(1 / 4)
    assert p[0] == pytest.approx(1.0)
    assert pv["null_median"][0] == pytest.approx(0.25)


def _null_draw(dist, rng, n):
    if dist == "lognormal":
        return rng.lognormal(sigma=1.0, size=n)
    if dist == "pareto":
        return rng.pareto(3.0, size=n) + 0.01
    if dist == "exponential":
        return rng.exponential(size=n)
    if dist == "mixture":  # a few very large values: the tail model is NOT reliable here
        return rng.lognormal(size=n) * np.where(rng.random(n) < 0.03, 20.0, 1.0)
    return rng.lognormal(size=n) * (rng.random(n) < 0.6)  # zero-inflated


@pytest.mark.parametrize("dist", ["lognormal", "pareto", "exponential", "zero_inflated", "mixture"])
def test_empirical_pvalues_are_exact_under_any_null(dist):
    """The primary (purely empirical) p-value must be valid whatever the null looks like,
    in small strata with different scales, for discovery copies and leave-one-out controls."""
    rng = np.random.default_rng(7)
    n_null, n_disc = 400, 6000
    fr = {a: [] for a in (0.05, 0.01)}
    loo = []
    for _ in range(20):
        n = n_null + n_disc
        bins = rng.choice(3, size=n, p=[0.45, 0.3, 0.25])
        stat = _null_draw(dist, rng, n) * np.array([0.3, 1.0, 4.0])[bins]
        is_null = np.arange(n) < n_null
        pv = empirical_pvalues(stat, is_null, bins)
        assert np.all(pv["p_tail"] <= pv["p"] + 1e-15)
        assert np.all(pv["p_tail"][~pv["used_tail"]] == pv["p"][~pv["used_tail"]])
        assert np.all(pv["exceeds_all"][pv["used_tail"]])  # model only beyond every control
        for a in fr:
            fr[a].append((pv["p"][~is_null] <= a).mean())
        loo.append((pv["p"][is_null] <= 0.05).mean())
    assert np.mean(fr[0.05]) <= 0.056
    assert np.mean(fr[0.01]) <= 0.0125
    assert np.mean(loo) <= 0.06


@pytest.mark.parametrize("dist", ["lognormal", "pareto", "exponential", "zero_inflated"])
def test_tail_model_is_conservative_for_smooth_common_shape_nulls(dist):
    """Exploratory tail-model p-values: conservative at their floor for smooth nulls that share
    a tail shape across strata (the regime in which they are meant to be read)."""
    rng = np.random.default_rng(8)
    sizes = np.array([150, 200, 250])
    ratios = []
    for _ in range(25):
        n_disc = 9000
        bins = np.concatenate([np.repeat(np.arange(3), sizes), rng.choice(3, size=n_disc)])
        n = len(bins)
        stat = _null_draw(dist, rng, n) * np.array([0.3, 1.0, 4.0])[bins]
        is_null = np.arange(n) < sizes.sum()
        pv = empirical_pvalues(stat, is_null, bins)
        floor = 1.0 / (20.0 * sizes[bins])
        assert np.all(pv["p_tail"] >= floor - 1e-15)
        d = ~is_null
        ratios.append((pv["p_tail"][d] <= 2 * floor[d]).mean() / (2 * floor[d]).mean())
    assert np.mean(ratios) <= 1.2


def test_tail_model_gives_resolution_beyond_empirical_floor_only_above_all_controls():
    rng = np.random.default_rng(3)
    null = rng.lognormal(size=400)
    stat = np.concatenate([null, [null.max() * 20.0, np.sort(null)[-2]]])
    is_null = np.arange(402) < 400
    pv = empirical_pvalues(stat, is_null, np.zeros(402, dtype=int))
    assert pv["p"][-2] == pytest.approx(1 / 401)
    assert pv["used_tail"][-2] and 1 / (20 * 400) - 1e-15 <= pv["p_tail"][-2] < 1 / 401 / 3
    # Not above every control: the empirical value is kept untouched.
    assert not pv["used_tail"][-1] and pv["p_tail"][-1] == pv["p"][-1] == pytest.approx(3 / 401)


def test_length_bins_merge_until_enough_controls():
    plen = np.concatenate([np.full(50, 100), np.full(50, 300), np.full(50, 900), np.full(50, 1500)])
    is_null = np.zeros(200, dtype=bool)
    is_null[:10] = True  # 10 controls at 100 bp
    is_null[50:60] = True  # 10 at 300 bp
    is_null[100:130] = True  # 30 at 900 bp
    is_null[150:180] = True  # 30 at 1500 bp
    bins = assign_length_bins(plen, is_null, n_bins=4, min_null_per_bin=20)
    assert len(np.unique(bins)) == 3
    assert bins[0] == bins[50]  # the two short bins were merged
    for b in np.unique(bins):
        assert (is_null & (bins == b)).sum() >= 20
    # Monotone in length.
    assert np.all(np.diff(bins[np.argsort(plen, kind="stable")]) >= 0)


def test_stratified_exact_enrichment_removes_confounding():
    # Stratum A: 90% hit rate, stratum B: 10%. The group sits entirely in A with the stratum's
    # own hit rate: enriched marginally, but NOT within its stratum.
    strata = np.array(["A"] * 100 + ["B"] * 100)
    hit = np.zeros(200, dtype=bool)
    hit[:90] = True
    hit[100:110] = True
    in_group = np.zeros(200, dtype=bool)
    in_group[80:100] = True  # 10 hits + 10 non-hits inside A (50% < 90%)
    in_group[0:8] = True
    p, expected, observed = stratified_exact_enrichment(in_group, hit, strata)
    assert observed == 18
    assert expected == pytest.approx(28 * 0.9)
    assert p > 0.5

    # Single stratum reduces to Fisher's exact test.
    from scipy.stats import fisher_exact

    g = np.zeros(60, dtype=bool)
    g[:10] = True
    h = np.zeros(60, dtype=bool)
    h[:7] = True
    h[30:36] = True
    p1, _, k = stratified_exact_enrichment(g, h, np.zeros(60))
    _, pf = fisher_exact([[7, 3], [6, 44]], alternative="greater")
    assert k == 7
    assert p1 == pytest.approx(pf, rel=1e-9)


def test_length_stratified_phred_percentile_removes_length_trend():
    rng = np.random.default_rng(0)
    n_snvs = rng.integers(30, 4500, size=5000)
    # Max of n i.i.d. scores grows with n: raw ranking favours long copies.
    phred = 10.0 * np.log10(n_snvs) + rng.gumbel(size=5000)
    pct = length_stratified_phred_percentile(phred, n_snvs)
    top_raw = np.argsort(-phred)[:500]
    top_adj = np.argsort(-pct)[:500]
    assert np.median(n_snvs[top_raw]) > 1.5 * np.median(n_snvs)
    assert 0.7 < np.median(n_snvs[top_adj]) / np.median(n_snvs) < 1.3
    assert np.nanmin(pct) > 0 and np.nanmax(pct) < 100


def test_polyadenylation_is_not_pooled_with_gene_expression():
    assert functionality_for_scorer(POLYA, "RNA_SEQ") == "polyadenylation"
    assert functionality_for_scorer(LFC, "RNA_SEQ") == "gene_expression"
    tidy = pd.DataFrame(
        {
            "output_type": ["OutputType.RNA_SEQ", "OutputType.RNA_SEQ"],
            "variant_scorer": [LFC, POLYA],
            "gene_name": ["G1", "G1"],
            "gene_id": ["ENSG1", "ENSG1"],
            "track_name": ["t", "t"],
            "track_strand": ["+", "+"],
            "biosample_name": ["liver", "liver"],
            "raw_score": [0.5, 1.5],
            "quantile_score": [0.9, 0.99],
        }
    )
    out = _compact_tidy_scores(tidy)
    assert dict(zip(out["variant_scorer"], out["functionality"])) == {
        LFC: "gene_expression",
        POLYA: "polyadenylation",
    }


# ----------------------------------------------------------------------------------------------
def _cohort_row(te_id: str, group: str, length: int = 500, rep: str = "MER41B") -> dict:
    return {
        "te_id": te_id,
        "pilot_group": group,
        "pilot_label": te_id,
        "expected_mechanism": "x",
        "chrom": "chr1",
        "start": 1000,
        "end": 1000 + length,
        "length": length,
        "strand": "+",
        "repName": rep,
        "repClass": "LTR",
        "repFamily": "ERV1",
        "milliDiv": 120,
        "low_mappability_risk": False,
        "genomic_compartment": "intergenic",
        "ccre_class": "none" if group == "negative_control" else "dELS",
        "nearest_gene_name": "G",
        "nearest_tss_dist": 20000,
    }


def _row(te, rep, func, scorer, ot, bio, val, *, gene="", track=None, strand=".", plen=500):
    return {
        "te_id": te,
        "rep_idx": rep,
        "seed": rep,
        "perturbed_len": plen,
        "functionality": func,
        "output_type_str": ot,
        "variant_scorer": scorer,
        "biosample_name": bio,
        "biosample_type": "tissue",
        "ontology_curie": f"X:{bio}",
        "gene_name": gene,
        "gene_id": gene,
        "gene_type": "protein_coding" if gene else "",
        "histone_mark": "",
        "transcription_factor": "",
        "track_name": track or f"{bio} {ot}",
        "track_strand": strand,
        "junction": "",
        "raw_score": val,
        "quantile_score": 0.5,
    }


TISSUES = [f"tissue{i}" for i in range(20)]


def _build_dataset(n_null: int = 600, seed: int = 1):
    rng = np.random.default_rng(seed)
    cohort = [_cohort_row("TE_POS", "discovery"), _cohort_row("TE_FLIP", "discovery")]
    cohort += [_cohort_row("TE_DENOVO", "discovery"), _cohort_row("TE_K1", "discovery")]
    cohort += [_cohort_row(f"NULL{i}", "negative_control") for i in range(n_null)]
    rows = []
    for rep in range(3):
        # TE_POS: strong replicated activating RNA-seq effect in one tissue only.
        rows.append(_row("TE_POS", rep, "gene_expression", LFC, "RNA_SEQ", "tissue0", -1.2 + 0.05 * rep, gene="AIM2"))
        # ...and a weak sub-threshold effect elsewhere.
        rows.append(_row("TE_POS", rep, "gene_expression", LFC, "RNA_SEQ", "tissue1", -0.06, gene="AIM2"))
        # TE_FLIP: large but sign-inconsistent across seeds -> must not count.
        rows.append(_row("TE_FLIP", rep, "gene_expression", LFC, "RNA_SEQ", "tissue0", [2.0, -2.0, 2.0][rep], gene="G2"))
        # TE_DENOVO: shuffle CREATES accessibility (ALT > REF): not a native activating effect.
        rows.append(_row("TE_DENOVO", rep, "chromatin_accessibility", DNASE, "DNASE", "tissue0", 3.0))
        for i in range(n_null):
            for t in TISSUES[:4]:
                rows.append(_row(f"NULL{i}", rep, "gene_expression", LFC, "RNA_SEQ", t, rng.normal(0, 0.03) - 0.06, gene="G"))
    # TE_K1 has a single seed only -> excluded from a K=3 analysis.
    rows.append(_row("TE_K1", 0, "gene_expression", LFC, "RNA_SEQ", "tissue0", -5.0, gene="G3"))
    return pd.DataFrame(rows), pd.DataFrame(cohort)


def test_aggregate_calls_replicated_hit_and_rejects_artifacts():
    raw, cohort = _build_dataset()
    out = aggregate_replicate_scores(raw, cohort, n_seeds=3, min_null_per_bin=30)
    by_func = out["by_functionality"].set_index(["te_id", "functionality"])
    by_te = out["by_te_summary"]
    by_tf = out["by_tissue_and_functionality"]

    # Single-seed copy is excluded instead of being compared with a K=3 null.
    assert "TE_K1" not in set(by_te["te_id"])
    assert (by_func["n_seeds_run"] == 3).all()

    pos = by_func.loc[("TE_POS", "gene_expression")]
    # 600 controls, 3 analysed discovery copies x 8 functionalities = 24 tests: exceeding every
    # control gives p = 1/601 and BH q = 24/601 < 0.05 -> a rigorous empirical hit.
    assert pos["empirical_p"] == pytest.approx(1 / 601) and bool(pos["exceeds_all_controls"])
    assert pos["fdr_q"] == pytest.approx(24 / 601) and bool(pos["empirical_hit"]) is True
    assert bool(pos["p_from_tail_model"]) and pos["tail_model_p"] < 1 / 601
    assert pos["tail_model_fdr_q"] <= 0.05 and bool(pos["tail_model_hit"]) is True
    assert pos["inferred_te_effect"] == "activating"
    assert pos["top_biosample"] == "tissue0"
    assert pos["scoring_magnitude"] == pytest.approx(1.15, abs=1e-6)
    # Tau uses all 4 measured tissues (2 undetected count as 0): highly specific.
    assert pos["n_tissues_in_run"] == 4
    assert pos["tissue_specificity_tau"] == pytest.approx((4 - (1 + 0.06 / 1.15)) / 3, abs=1e-3)
    assert pos["n_tissues_active"] == 1

    flip = by_func.loc[("TE_FLIP", "gene_expression")]
    assert flip["scoring_magnitude"] == 0.0 and flip["empirical_p"] == 1.0
    assert bool(flip["empirical_hit"]) is False

    denovo = by_func.loc[("TE_DENOVO", "chromatin_accessibility")]
    assert denovo["scoring_magnitude"] == 0.0
    assert bool(denovo["empirical_hit"]) is False

    assert by_te.iloc[0]["te_id"] == "TE_POS"
    hit_rows = by_tf[by_tf["empirical_hit"]]
    assert set(hit_rows["te_id"]) == {"TE_POS"}
    assert set(hit_rows["biosample_name"]) == {"tissue0"}

    # Controls: leave-one-out p-values at the same cutoff give ~no false positives here.
    null_rows = out["by_functionality"]
    null_rows = null_rows[null_rows["is_null_control"]]
    assert null_rows["tail_model_hit"].mean() <= 0.05 and null_rows["empirical_hit"].mean() <= 0.05


def test_missing_seed_counts_as_zero_effect():
    raw, cohort = _build_dataset()
    # Remove TE_POS's seed-2 row for tissue0: detected in 2/3 seeds, the third counts as 0.
    drop = (raw["te_id"] == "TE_POS") & (raw["biosample_name"] == "tissue0") & (raw["rep_idx"] == 2)
    out = aggregate_replicate_scores(raw[~drop], cohort, n_seeds=3, min_null_per_bin=30)
    pos = out["by_functionality"].set_index(["te_id", "functionality"]).loc[("TE_POS", "gene_expression")]
    assert pos["best_n_seeds_detected"] == 2
    assert pos["scoring_magnitude"] == pytest.approx((1.2 + 1.15) / 3)


def test_distinct_tracks_are_not_merged():
    raw, cohort = _build_dataset()
    extra = []
    for rep in range(3):
        # Same biosample/gene, two strands with opposite replicated effects.
        extra.append(_row("TE_POS", rep, "tss_promoter", "CAGE", "CAGE", "tissue0", -0.9, track="cage", strand="+"))
        extra.append(_row("TE_POS", rep, "tss_promoter", "CAGE", "CAGE", "tissue0", +0.9, track="cage", strand="-"))
    out = aggregate_replicate_scores(
        pd.concat([raw, pd.DataFrame(extra)], ignore_index=True), cohort, n_seeds=3, min_null_per_bin=30
    )
    pos = out["by_functionality"].set_index(["te_id", "functionality"]).loc[("TE_POS", "tss_promoter")]
    assert pos["scoring_magnitude"] == pytest.approx(0.9)
    assert pos["best_signed_mean_raw"] == pytest.approx(-0.9)


def test_no_hits_without_controls():
    raw, cohort = _build_dataset()
    cohort = cohort[cohort["pilot_group"] != "negative_control"]
    out = aggregate_replicate_scores(raw, cohort, n_seeds=3)
    assert not out["by_functionality"]["empirical_hit"].any()
    assert out["by_functionality"]["empirical_p"].isna().all()


def test_rep_indices_exclude_triage_seed():
    raw, cohort = _build_dataset()
    # Seed 0 carries an inflated selection-time value for TE_POS; seeds 1-3 are the confirmation.
    extra = raw[raw["rep_idx"] == 2].copy()
    extra["rep_idx"] = 3
    raw = pd.concat([raw, extra], ignore_index=True)
    raw.loc[(raw["te_id"] == "TE_POS") & (raw["rep_idx"] == 0) & (raw["biosample_name"] == "tissue0"), "raw_score"] = -50.0
    out = aggregate_replicate_scores(raw, cohort, rep_indices=(1, 2, 3), min_null_per_bin=30)
    pos = out["by_functionality"].set_index(["te_id", "functionality"]).loc[("TE_POS", "gene_expression")]
    assert pos["n_seeds_run"] == 3
    assert pos["scoring_magnitude"] == pytest.approx((1.15 + 1.10 + 1.10) / 3)


def test_copies_without_context_matched_controls_are_not_tested():
    """A discovery copy in a UTR/exon/promoter must not be compared with intergenic controls."""
    raw, cohort = _build_dataset()
    cohort["overlaps_exon"] = False
    cohort["overlaps_promoter_2kb"] = False
    cohort["overlaps_utr"] = cohort["te_id"].eq("TE_POS")  # the only genic-element copy
    cohort["genomic_compartment"] = np.where(cohort["overlaps_utr"], "utr_overlap", "intronic")
    out = aggregate_replicate_scores(raw, cohort, n_seeds=3, min_null_per_bin=30)
    bf = out["by_functionality"].set_index(["te_id", "functionality"])
    pos = bf.loc[("TE_POS", "gene_expression")]
    assert pos["context_class"] == "utr_overlap"
    assert bool(pos["testable"]) is False
    assert np.isnan(pos["empirical_p"]) and np.isnan(pos["fdr_q"])
    assert bool(pos["empirical_hit"]) is False
    # Copies with a matched null are still tested, and the untestable copy is not in the family.
    flip = bf.loc[("TE_FLIP", "gene_expression")]
    assert bool(flip["testable"]) is True and flip["empirical_p"] == 1.0
    assert not out["by_tissue_and_functionality"]["tail_model_hit"].any()
    assert not out["by_functionality"]["tail_model_hit"].any()


def test_tail_p_floor_uses_the_copys_own_stratum():
    rng = np.random.default_rng(5)
    n_small, n_big = 100, 900
    stat = np.concatenate([rng.lognormal(size=n_small), rng.lognormal(size=n_big), [1e6, 1e6]])
    bins = np.concatenate([np.zeros(n_small), np.ones(n_big), [0, 1]]).astype(int)
    is_null = np.arange(len(stat)) < n_small + n_big
    pv = empirical_pvalues(stat, is_null, bins)
    assert pv["used_tail"][-2] and pv["used_tail"][-1]
    assert pv["p_tail"][-2] == pytest.approx(1 / (20 * n_small))
    assert pv["p_tail"][-1] == pytest.approx(1 / (20 * n_big))
    assert pv["p"][-2] == pytest.approx(1 / (n_small + 1))


def test_too_few_controls_give_only_an_exploratory_candidate():
    """450 controls, 24 tests: p = 1/451 -> q = 24/451 > 0.05. The exact test cannot call the
    copy; the tail model can, and that call is kept separate from the rigorous one."""
    raw, cohort = _build_dataset(n_null=450)
    out = aggregate_replicate_scores(raw, cohort, n_seeds=3, min_null_per_bin=30)
    pos = out["by_functionality"].set_index(["te_id", "functionality"]).loc[("TE_POS", "gene_expression")]
    assert pos["fdr_q"] == pytest.approx(24 / 451) and bool(pos["empirical_hit"]) is False
    assert bool(pos["tail_model_hit"]) is True and pos["tail_model_p"] >= 1 / (20 * 450) - 1e-15
    by_te = out["by_te_summary"].set_index("te_id").loc["TE_POS"]
    assert by_te["n_empirical_hit_functionalities"] == 0
    assert by_te["n_tail_model_hit_functionalities"] == 1
    by_tf = out["by_tissue_and_functionality"]
    assert not by_tf["empirical_hit"].any()
    assert set(by_tf[by_tf["tail_model_hit"]]["biosample_name"]) == {"tissue0"}


def test_stratified_rank_test_null_and_shift():
    from scipy.stats import mannwhitneyu

    from alpha_transpo.aggregate import stratified_rank_test

    rng = np.random.default_rng(11)
    # One stratum: must agree with the Mann-Whitney normal approximation (no continuity corr.).
    x = np.concatenate([rng.normal(0.3, 1, 80), rng.normal(0, 1, 200)])
    is_null = np.arange(280) >= 80
    z, p, auc = stratified_rank_test(x, is_null, np.zeros(280, dtype=int))
    assert z > 0
    ref = mannwhitneyu(x[:80], x[80:], alternative="two-sided", method="asymptotic", use_continuity=False)
    assert p == pytest.approx(ref.pvalue, rel=1e-6)
    assert auc == pytest.approx(ref.statistic / (80 * 200))
    # Stratum effects alone (different scales per stratum, no discovery/control difference)
    # must not produce a signal; p-values are uniform under the null.
    ps = []
    for _ in range(300):
        strata = rng.integers(0, 3, size=600)
        vals = rng.lognormal(size=600) * np.array([1.0, 5.0, 25.0])[strata]
        null = rng.random(600) < np.array([0.8, 0.5, 0.2])[strata]  # confounded allocation
        ps.append(stratified_rank_test(vals, null, strata)[1])
    assert 0.02 < np.mean(np.array(ps) <= 0.05) < 0.09


def test_family_support_and_magnitude_before_bh():
    from alpha_transpo.aggregate import null_calibration_table
    raw, cohort = _build_dataset()
    cohort.loc[cohort.te_id == "TE_DENOVO", "repFamily"] = "other"
    raw.loc[raw.te_id == "TE_POS", "raw_score"] *= .08
    out = aggregate_replicate_scores(raw, cohort, n_seeds=3, fdr_alpha=.01, min_null_per_bin=30)
    f = out["by_functionality"]
    assert not f.loc[f.te_id == "TE_DENOVO", "testable"].any()
    assert f.loc[(f.te_id == "TE_POS") & ~f.passes_magnitude_filter, "fdr_q"].eq(1).all()
    assert null_calibration_table(f).bh_single_test_threshold.eq(.01/16).all()
