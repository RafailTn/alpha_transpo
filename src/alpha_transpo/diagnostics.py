"""Descriptive checks for selection and genomic dependence in an Atlas screen."""
import numpy as np
import pandas as pd


def atlas_sensitivity(frame: pd.DataFrame, minimum: int = 80) -> pd.DataFrame:
    """Compare non-cCRE loci to other chromosomes with similar Atlas scores.

    This measures overlap of the two populations. Matching maximum AVI alone cannot
    reproduce selection on multiple functionality maxima, so these ranks are diagnostic.
    """
    needed = {"max_avi_phred", "repFamily", "chrom", "ccre_class", "context_class"}
    if not needed.issubset(frame):
        return pd.DataFrame()
    panel = frame.pivot(index="te_id", columns="functionality", values="scoring_magnitude")
    te = frame.drop_duplicates("te_id").set_index("te_id")
    te = te[te.ccre_class.eq("none") & np.isfinite(te.max_avi_phred)]
    rows = []
    for _, g in te.groupby(["repFamily", "context_class"]):
        scores = panel.loc[g.index].to_numpy()
        chrom = g.chrom.to_numpy()
        length = g.perturbed_len.to_numpy()
        avi = g.max_avi_phred.to_numpy()
        ctrl = g.is_null_control.to_numpy()
        for i, tid in enumerate(g.index):
            pool = ctrl & (chrom != chrom[i]) & (length >= length[i]/1.25) & (length <= length[i]*1.25)
            close = pool & (np.abs(avi - avi[i]) <= 2)
            row = dict(te_id=tid, is_null_control=ctrl[i], n_other_chrom=int(pool.sum()),
                       n_avi_matched=int(close.sum()), high_avi=False)
            if pool.sum() >= minimum:
                row["high_avi"] = avi[i] > np.quantile(avi[pool], .9)
            for label, mask in [("baseline", pool), ("avi_matched", close)]:
                ranks = np.full(scores.shape[1], np.nan)
                if mask.sum() >= minimum:
                    ranks = (1 + (scores[mask] >= scores[i]).sum(axis=0)) / (mask.sum() + 1)
                row.update({f"{label}_p_{f}": v for f, v in zip(panel.columns, ranks)})
            rows.append(row)
    return pd.DataFrame(rows)


def chromosome_sensitivity(both: pd.DataFrame) -> tuple[float, float]:
    """Range of discovery-weighted win probabilities after omitting each chromosome."""
    if "chrom" not in both:
        return np.nan, np.nan
    chroms = both.chrom.unique()
    num, den = np.zeros(len(chroms)), np.zeros(len(chroms))
    for _, g in both.groupby("null_stratum"):
        c, d = g[g.is_null_control], g[~g.is_null_control]
        ctrl = c.scoring_magnitude.to_numpy()
        disc = d.scoring_magnitude.to_numpy()
        wins = (disc[:, None] > ctrl) + .5 * (disc[:, None] == ctrl)
        for j, ch in enumerate(chroms):
            a, b = d.chrom.to_numpy() != ch, c.chrom.to_numpy() != ch
            if a.any() and b.any():
                num[j] += wins[np.ix_(a, b)].sum() / b.sum()
                den[j] += a.sum()
    valid = den > 0
    if not valid.any():
        return np.nan, np.nan
    vals = num[valid] / den[valid]
    return float(vals.min()), float(vals.max())
