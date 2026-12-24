"""Stage 3: Visualizations, WT vs. Shuffled track overlays, ISM motif dissection, and pilot report."""

from __future__ import annotations

import json
import logging
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

from alpha_transpo.catalog import load_alphagenome_gtf
from alpha_transpo.config import (
    ALL_FUNCTIONALITIES,
    CACHE_DIR,
    RESULTS_DIR,
    build_atlas_locus_url,
    create_dna_client,
    create_v2_dna_client,
    ensure_dirs,
    map_output_type_to_functionality,
    retry_with_backoff,
)
from alpha_transpo.perturb import choose_perturbation_window
from alpha_transpo.sequence import (
    deterministic_seed_for_te,
    dinuc_shuffle,
    fetch_hg38_sequence,
)

logger = logging.getLogger(__name__)


def _plot_calibration_by_functionality(by_func: pd.DataFrame, out_path: Path) -> None:
    """Compare discovery strata vs. negative controls across all 8 functionalities."""
    if by_func.empty or "pilot_group" not in by_func.columns:
        return

    y_col = "scoring_magnitude" if "scoring_magnitude" in by_func.columns else "best_abs_mean_raw"
    fig, axes = plt.subplots(2, 4, figsize=(20, 10), sharey=False)
    axes_flat = axes.ravel()
    present_all = sorted(by_func["pilot_group"].dropna().unique().tolist())
    # Put negative_control last for easy visual comparison.
    order = [g for g in present_all if g != "negative_control"] + (
        ["negative_control"] if "negative_control" in present_all else []
    )
    cmap = sns.color_palette("tab10", n_colors=max(len(order), 1))
    palette = {
        g: ("#7F7F7F" if g == "negative_control" else cmap[i % len(cmap)])
        for i, g in enumerate(order)
    }

    for ax, func in zip(axes_flat, ALL_FUNCTIONALITIES):
        sub = by_func[by_func["functionality"] == func]
        present = [g for g in order if g in set(sub["pilot_group"])]
        sns.boxplot(
            data=sub,
            x="pilot_group",
            y=y_col,
            order=present,
            hue="pilot_group",
            palette=palette,
            legend=False,
            fliersize=0,
            boxprops={"alpha": 0.4},
            ax=ax,
        )
        sns.stripplot(
            data=sub,
            x="pilot_group",
            y=y_col,
            order=present,
            hue="pilot_group",
            palette=palette,
            legend=False,
            size=3.2,
            alpha=0.65,
            jitter=0.2,
            ax=ax,
        )
        ax.set_title(func.replace("_", " ").title(), fontsize=11, fontweight="bold")
        ax.set_xlabel("")
        ax.set_ylabel("Directionality-Aware |Mean Δ|")
        ax.tick_params(axis="x", rotation=35, labelsize=7.5)

    fig.suptitle(
        "Genome-Wide Screen Calibration: Retrotransposon Perturbation Impact Across All 8 Functionalities",
        fontsize=14,
        fontweight="bold",
    )
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(out_path, dpi=180, bbox_inches="tight")
    plt.close(fig)


def _plot_te_x_functionality_heatmap(
    by_func: pd.DataFrame, out_path: Path, *, max_rows: int = 40
) -> None:
    """Heatmap of empirical z-scores across top TE copies x 8 functionalities."""
    if by_func.empty:
        return
    df = by_func.copy()
    if "pilot_group" in df.columns:
        df = df[df["pilot_group"] != "negative_control"]
    df = df[df.testable]
    if df.empty:
        return
    df["row_label"] = (
        df["repName"].fillna("")
        + " | "
        + df["chrom"].astype(str)
        + ":"
        + df["start"].astype(str)
        + " ("
        + df["genomic_compartment"].astype(str).str.slice(0, 10)
        + ")"
    )
    piv = df.pivot_table(
        index="row_label",
        columns="functionality",
        values="empirical_z_score",
        aggfunc="max",
        fill_value=0.0,
    )
    cols = [c for c in ALL_FUNCTIONALITIES if c in piv.columns]
    piv = piv[cols]
    piv = piv.loc[piv.max(axis=1).sort_values(ascending=False).index].head(max_rows)

    fig, ax = plt.subplots(figsize=(13, max(6.5, 0.30 * len(piv))))
    sns.heatmap(
        piv.clip(-2, 15),
        cmap="RdBu_r",
        center=0.0,
        annot=True,
        fmt=".1f",
        annot_kws={"size": 7},
        cbar_kws={"label": "Scaled rank score vs. Negative Controls (clipped [-2, 15])"},
        ax=ax,
    )
    ax.set_title(
        f"Top {len(piv)} Testable copies · Scaled rank score × Functionality",
        fontsize=12,
        fontweight="bold",
    )
    ax.set_xlabel("Regulatory Functionality")
    ax.set_ylabel("Retrotransposon Copy")
    ax.tick_params(axis="x", rotation=30)
    fig.tight_layout()
    fig.savefig(out_path, dpi=180, bbox_inches="tight")
    plt.close(fig)


def _plot_te_x_tissue_heatmap(
    by_tf: pd.DataFrame,
    out_path: Path,
    *,
    functionality: str = "gene_expression",
    top_n_tissues: int = 20,
    top_n_tes: int = 20,
) -> None:
    """Heatmap separating perturbation effects across tissues for a specific functionality."""
    sub = by_tf[(by_tf["functionality"] == functionality) &
                by_tf.pilot_group.ne("negative_control")].copy()
    if sub.empty:
        return
    sub["row_label"] = sub["pilot_label"].fillna(sub["te_id"]) + " (" + sub["repName"].fillna("") + ")"

    top_tes = (
        sub.groupby("row_label")["abs_mean_raw"]
        .max()
        .sort_values(ascending=False)
        .head(top_n_tes)
        .index
    )
    sub = sub[sub["row_label"].isin(top_tes)]
    top_tissues = (
        sub.groupby("biosample_name")["abs_mean_raw"]
        .max()
        .sort_values(ascending=False)
        .head(top_n_tissues)
        .index
    )
    sub = sub[sub["biosample_name"].isin(top_tissues)]
    if sub.empty:
        return

    piv = sub.pivot_table(
        index="row_label",
        columns="biosample_name",
        values="effective_mean_raw",
        aggfunc=lambda s: s.iloc[int(np.argmax(np.abs(s.to_numpy())))],
        fill_value=0.0,
    )
    piv = piv.loc[piv.abs().max(axis=1).sort_values(ascending=False).index]

    vmax = max(0.5, float(np.nanpercentile(np.abs(piv.to_numpy()), 98)))
    fig, ax = plt.subplots(figsize=(14, max(5.5, 0.35 * len(piv))))
    sns.heatmap(
        piv,
        cmap="coolwarm",
        center=0.0,
        vmin=-vmax,
        vmax=vmax,
        cbar_kws={"label": "Unsigned splicing score" if functionality == "splicing"
                  else f"Signed Δ {functionality} (shuffled − reference)"},
        ax=ax,
    )
    ax.set_title(
        f"Tissue-Separated Effects ({functionality.replace('_', ' ').title()}): Top TEs × Top Biosamples",
        fontsize=12,
        fontweight="bold",
    )
    ax.set_xlabel("Biosample / Tissue")
    ax.set_ylabel("Retrotransposon Copy")
    ax.tick_params(axis="x", rotation=40, labelsize=8)
    fig.tight_layout()
    fig.savefig(out_path, dpi=180, bbox_inches="tight")
    plt.close(fig)


def _plot_atlas_vs_perturb(by_te: pd.DataFrame, out_path: Path) -> None:
    """Scatter comparing Stage 1 Atlas AVI Phred vs Stage 2 1Mb Perturbation Z-score."""
    if by_te.empty or "max_avi_phred" not in by_te.columns:
        return
    fig, ax = plt.subplots(figsize=(9.5, 6.2))
    groups = sorted(by_te["pilot_group"].dropna().unique().tolist())
    cmap = sns.color_palette("tab10", n_colors=max(len(groups), 1))
    palette = {
        g: ("#7F7F7F" if g == "negative_control" else cmap[i % len(cmap)])
        for i, g in enumerate(groups)
    }
    sns.scatterplot(
        data=by_te,
        x="max_avi_phred",
        y="max_empirical_z",
        hue="pilot_group",
        style="repClass",
        palette=palette,
        s=65,
        alpha=0.8,
        ax=ax,
    )
    for _, r in by_te.head(12).iterrows():
        lbl = f"{r['repName']} ({r.get('top_target_feature') or r['top_functionality']})"
        ax.annotate(
            lbl,
            (float(r["max_avi_phred"]), float(r["max_empirical_z"])),
            fontsize=7.2,
            xytext=(4, 3),
            textcoords="offset points",
        )
    ax.axvline(15.0, color="gray", linestyle="--", linewidth=0.8)
    ax.set_xlabel("Stage 1: Peak Atlas AVI Phred Score inside TE")
    ax.set_ylabel("Stage 2: Max Scaled rank score (1 Mb Dinucleotide Shuffle)")
    ax.set_title(
        "Stage 1 (Precomputed Atlas AVI) vs. Stage 2 (Causal 1 Mb TE Perturbation)",
        fontsize=11.5,
        fontweight="bold",
    )
    ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=7.5)
    fig.tight_layout()
    fig.savefig(out_path, dpi=180, bbox_inches="tight")
    plt.close(fig)


def _dissect_top_hit(
    dna_model: Any,
    gtf_transcripts: Any,
    te_row: pd.Series,
    by_tf: pd.DataFrame,
    fig_dir: Path,
    *,
    max_window_bp: int = 1500,
) -> dict[str, Any]:
    """Generate WT vs Shuffled multi-track overlay + ISM motif plot for a top candidate TE."""
    from alphagenome.data import genome, transcript as transcript_utils
    from alphagenome.interpretation import ism
    from alphagenome.models.v1 import dna_client, variant_scorers
    from alphagenome.visualization import plot_components

    te_id = str(te_row["te_id"])
    label = str(te_row.get("pilot_label") or te_id)
    chrom = str(te_row["chrom"])
    start0 = int(te_row["start"])
    end0 = int(te_row["end"])
    top_func = str(te_row["top_functionality"])
    top_bio = str(te_row["top_biosample"])
    top_curie = str(te_row["top_ontology_curie"])

    # Determine hotspot position from Stage 1 if present.
    hotspot_pos = None
    hv = str(te_row.get("hotspot_variant", "") or "")
    if hv and ":" in hv:
        try:
            hotspot_pos = int(hv.split(":")[1])
        except ValueError:
            hotspot_pos = None

    p_start, p_end = choose_perturbation_window(
        start0, end0, max_window_bp=max_window_bp, hotspot_pos_1based=hotspot_pos
    )
    wt_seq = fetch_hg38_sequence(chrom, p_start, p_end)
    shuf_seq = dinuc_shuffle(wt_seq, seed=deterministic_seed_for_te(te_id, 0))
    variant = genome.Variant(
        chromosome=chrom,
        position=p_start + 1,
        reference_bases=wt_seq,
        alternate_bases=shuf_seq,
    )
    interval_1mb = variant.reference_interval.resize(dna_client.SEQUENCE_LENGTH_1MB)

    # Pick a valid ontology_curie for predict_variant.
    ontology_list = None
    if top_curie and top_curie not in ("N/A", "nan", ""):
        ontology_list = [top_curie]
    else:
        sub_o = by_tf[
            (by_tf["te_id"] == te_id) & (~by_tf["ontology_curie"].isin(["N/A", "", "nan"]))
        ].sort_values("abs_mean_raw", ascending=False)
        if not sub_o.empty:
            ontology_list = [str(sub_o.iloc[0]["ontology_curie"])]
            top_bio = str(sub_o.iloc[0]["biosample_name"])
            top_curie = ontology_list[0]

    # Always request RNA_SEQ + DNASE + CAGE (+ SPLICE_SITES if splicing hit).
    req_outputs = [
        dna_client.OutputType.RNA_SEQ,
        dna_client.OutputType.DNASE,
        dna_client.OutputType.CAGE,
    ]
    if top_func == "splicing":
        req_outputs.append(dna_client.OutputType.SPLICE_SITES)

    safe_lbl = label.replace("/", "_").replace(":", "_")
    track_plot_path = fig_dir / f"dissect_{safe_lbl}_tracks.png"
    ism_plot_path = fig_dir / f"dissect_{safe_lbl}_ism.png"
    info: dict[str, Any] = {
        "te_id": te_id,
        "pilot_label": label,
        "top_functionality": top_func,
        "biosample_plotted": top_bio,
        "ontology_plotted": top_curie,
        "track_plot": "",
        "ism_plot": "",
        "ism_peak_seq": "",
    }

    if ontology_list:
        try:
            pred = retry_with_backoff(
                lambda: dna_model.predict_variant(
                    interval=interval_1mb,
                    variant=variant,
                    requested_outputs=req_outputs,
                    ontology_terms=ontology_list,
                ),
                label=f"predict_variant {label}",
            )

            # Zoom window: +/- 15 kb around TE (or wider to cover top affected gene).
            zoom_start = max(interval_1mb.start, p_start - 15_000)
            zoom_end = min(interval_1mb.end, p_end + 15_000)
            zoom_iv = genome.Interval(chrom, zoom_start, zoom_end)

            tx_extractor = transcript_utils.TranscriptExtractor(gtf_transcripts)
            txs = tx_extractor.extract(zoom_iv)

            components = [plot_components.TranscriptAnnotation(txs)]
            if pred.reference.rna_seq is not None and pred.reference.rna_seq.values.shape[1] > 0:
                components.append(
                    plot_components.OverlaidTracks(
                        tdata={
                            "WT": pred.reference.rna_seq,
                            "Shuffled TE": pred.alternate.rna_seq,
                        },
                        colors={"WT": "#1f77b4", "Shuffled TE": "#d62728"},
                    )
                )
            if pred.reference.dnase is not None and pred.reference.dnase.values.shape[1] > 0:
                components.append(
                    plot_components.OverlaidTracks(
                        tdata={
                            "WT": pred.reference.dnase,
                            "Shuffled TE": pred.alternate.dnase,
                        },
                        colors={"WT": "#1f77b4", "Shuffled TE": "#d62728"},
                    )
                )
            if pred.reference.cage is not None and pred.reference.cage.values.shape[1] > 0:
                components.append(
                    plot_components.OverlaidTracks(
                        tdata={
                            "WT": pred.reference.cage,
                            "Shuffled TE": pred.alternate.cage,
                        },
                        colors={"WT": "#1f77b4", "Shuffled TE": "#d62728"},
                    )
                )
            if (
                top_func == "splicing"
                and pred.reference.splice_sites is not None
                and pred.reference.splice_sites.values.shape[1] > 0
            ):
                components.append(
                    plot_components.OverlaidTracks(
                        tdata={
                            "WT": pred.reference.splice_sites,
                            "Shuffled TE": pred.alternate.splice_sites,
                        },
                        colors={"WT": "#1f77b4", "Shuffled TE": "#d62728"},
                    )
                )

            te_iv = genome.Interval(chrom, p_start, p_end)
            plot_components.plot(
                components=components,
                interval=zoom_iv,
                annotations=[
                    plot_components.IntervalAnnotation(
                        [te_iv], labels=[f"{te_row['repName']} ({p_end - p_start}bp)"]
                    )
                ],
                fig_width=16,
            )
            plt.suptitle(
                f"{label} ({te_row['repName']}, {chrom}:{p_start}-{p_end}) — "
                f"WT vs. Dinuc-Shuffled in {top_bio} ({top_curie}) | Top: {top_func}",
                fontsize=12,
                y=1.01,
            )
            plt.savefig(track_plot_path, dpi=160, bbox_inches="tight")
            plt.close("all")
            info["track_plot"] = str(track_plot_path)
        except Exception as exc:
            logger.warning("Track overlay failed for %s: %s", label, exc)

    # ISM motif scan (64 bp centered on Stage 1 hotspot inside 16 kb context -> fast & crisp motif logo).
    try:
        center0 = (
            (hotspot_pos - 1)
            if (hotspot_pos is not None and start0 <= hotspot_pos - 1 < end0)
            else (p_start + p_end) // 2
        )
        ism_iv = genome.Interval(chrom, max(start0, center0 - 32), min(end0, center0 + 32))
        if ism_iv.width < 16:
            ism_iv = genome.Interval(chrom, center0 - 32, center0 + 32)
        seq_iv = ism_iv.resize(dna_client.SEQUENCE_LENGTH_16KB)

        # Choose ISM scorer matching the dominant mechanism.
        if top_func == "tss_promoter":
            ism_output = dna_client.OutputType.CAGE
        elif top_func == "splicing":
            ism_output = dna_client.OutputType.SPLICE_SITES
        else:
            ism_output = dna_client.OutputType.DNASE

        ism_scorer = variant_scorers.CenterMaskScorer(
            requested_output=ism_output,
            width=501,
            aggregation_type=variant_scorers.AggregationType.DIFF_MEAN,
        )
        ism_scores = retry_with_backoff(
            lambda: dna_model.score_ism_variants(
                interval=seq_iv,
                ism_interval=ism_iv,
                variant_scorers=[ism_scorer],
                progress_bar=False,
                max_workers=4,
            ),
            label=f"ISM {label}",
        )

        # Build a (variants x tracks) effect matrix and reduce it to ONE track. Averaging over
        # tracks is avoided because strands / donor-vs-acceptor tracks can have opposite signs
        # and cancel. Tracks are restricted to the plotted biosample when it has this output;
        # otherwise all tracks are eligible and the report says so.
        eff = np.vstack([np.asarray(x[0].X, dtype=np.float64).reshape(1, -1) for x in ism_scores])
        var_meta = ism_scores[0][0].var
        col_idx = np.arange(eff.shape[1])
        ontology_matched = False
        if ontology_list and "ontology_curie" in var_meta.columns:
            mask = (var_meta["ontology_curie"].astype(str) == ontology_list[0]).to_numpy()
            if mask.any():
                col_idx = np.flatnonzero(mask)
                ontology_matched = True
        best_col = int(col_idx[np.argmax(np.nansum(np.abs(eff[:, col_idx]), axis=0))])
        ism_track = str(var_meta.iloc[best_col].get("name", best_col))
        info["ism_output"] = ism_output.name
        info["ism_track"] = ism_track
        info["ism_ontology_matched"] = ontology_matched

        ism_mat = ism.ism_matrix(
            np.nan_to_num(eff[:, best_col]).tolist(),
            variants=[v[0].uns["variant"] for v in ism_scores],
            interval=ism_iv,
            multiply_by_sequence=True,
        )
        plot_components.plot(
            [
                plot_components.SeqLogo(
                    scores=ism_mat,
                    scores_interval=ism_iv,
                    ylabel=f"ISM ({ism_output.name})",
                )
            ],
            interval=ism_iv,
            fig_width=16,
        )
        plt.suptitle(
            f"ISM Motif Footprint: {label} ({te_row['repName']}) @ {chrom}:{ism_iv.start}-{ism_iv.end}",
            fontsize=11,
            y=1.02,
        )
        plt.savefig(ism_plot_path, dpi=160, bbox_inches="tight")
        plt.close("all")
        info["ism_plot"] = str(ism_plot_path)
        # Report the 15-bp sequence centered on the highest absolute ISM position.
        pos_importance = np.max(np.abs(ism_mat), axis=1)
        peak_offset = int(np.argmax(pos_importance))
        peak_seq = fetch_hg38_sequence(
            chrom,
            max(0, ism_iv.start + peak_offset - 7),
            ism_iv.start + peak_offset + 8,
        )
        info["ism_peak_seq"] = peak_seq
        info["ism_peak_pos_1based"] = int(ism_iv.start + peak_offset + 1)
    except Exception as exc:
        logger.warning("ISM scan failed for %s: %s", label, exc)

    return info


def _run_v2_followup(
    v2_model: Any,
    te_row: pd.Series,
    by_tf: pd.DataFrame,
    *,
    max_window_bp: int = 1500,
) -> list[dict[str, Any]]:
    """Run AlphaGenome v2 follow-up (METHYLATION, SC_ATAC, SC_GENE_EXPRESSION + bulk validation)
    in the top v1-discovered biosample condition."""
    from alphagenome.data import genome
    from alphagenome.models.v2 import dna_client as v2_dc, variant_scorers as v2_vs

    te_id = str(te_row["te_id"])
    label = str(te_row.get("pilot_label") or te_id)
    chrom = str(te_row["chrom"])
    start0 = int(te_row["start"])
    end0 = int(te_row["end"])

    # Build ordered list of candidate v1 UBERON/CL/EFO conditions for this TE
    # (in case the #1 v1 ontology_curie isn't directly registered in v2).
    candidate_conditions: list[tuple[str, str]] = []
    seen_c: set[str] = set()
    c0 = str(te_row.get("top_ontology_curie", "") or "")
    b0 = str(te_row.get("top_biosample", "") or "")
    if c0 and c0 not in ("N/A", "nan"):
        candidate_conditions.append((c0, b0))
        seen_c.add(c0)
    # Fallback conditions: other tissues of the SAME functionality only (raw scales are not
    # comparable across modalities), ordered by replicated effect size.
    sub_o = (
        by_tf[
            (by_tf["te_id"] == te_id)
            & (by_tf["functionality"] == str(te_row.get("top_functionality", "")))
            & (~by_tf["ontology_curie"].isin(["N/A", "", "nan"]))
        ]
        .sort_values("abs_mean_raw", ascending=False)
        .drop_duplicates("ontology_curie")
    )
    for _, r_o in sub_o.iterrows():
        cur = str(r_o["ontology_curie"])
        if cur not in seen_c:
            candidate_conditions.append((cur, str(r_o["biosample_name"])))
            seen_c.add(cur)
    if not candidate_conditions:
        return []

    hotspot_pos = None
    hv = str(te_row.get("hotspot_variant", "") or "")
    if hv and ":" in hv:
        try:
            hotspot_pos = int(hv.split(":")[1])
        except ValueError:
            hotspot_pos = None

    p_start, p_end = choose_perturbation_window(
        start0, end0, max_window_bp=max_window_bp, hotspot_pos_1based=hotspot_pos
    )
    wt_seq = fetch_hg38_sequence(chrom, p_start, p_end)
    if "N" in wt_seq:
        return []
    shuf_seq = dinuc_shuffle(wt_seq, seed=deterministic_seed_for_te(te_id, 0))
    variant = genome.Variant(
        chromosome=chrom,
        position=p_start + 1,
        reference_bases=wt_seq,
        alternate_bases=shuf_seq,
    )
    interval_1mb = variant.reference_interval.resize(v2_dc.SEQUENCE_LENGTH_1MB)

    v2_keys = [
        "METHYLATION",
        "SC_ATAC",
        "SC_GENE_EXPRESSION",
        "RNA_SEQ",
        "CAGE",
        "ATAC",
        "DNASE",
        "CHIP_TF",
        "CHIP_HISTONE",
        "SPLICE_SITES",
    ]
    v2_scorers = [
        v2_vs.RECOMMENDED_VARIANT_SCORERS[k]
        for k in v2_keys
        if k in v2_vs.RECOMMENDED_VARIANT_SCORERS
    ]

    scores = None
    condition_curie = ""
    biosample_name = ""
    for cand_curie, cand_bio in candidate_conditions:
        try:
            scores = retry_with_backoff(
                lambda cc=cand_curie: v2_model.score_variant(
                    interval=interval_1mb,
                    variant=variant,
                    condition=cc,
                    variant_scorers=v2_scorers,
                ),
                max_retries=2,
                label=f"v2 follow-up {label} ({cand_curie})",
            )
            condition_curie = cand_curie
            biosample_name = cand_bio
            break
        except Exception as exc:
            if "UNSUPPORTED CONDITION" in str(exc).upper() or "INVALID_ARGUMENT" in str(exc).upper():
                logger.info("v2 condition %s unsupported for %s; trying next top v1 biosample...", cand_curie, label)
                continue
            logger.warning("AlphaGenome v2 follow-up failed for %s (%s): %s", label, cand_curie, exc)
            return []
    if scores is None:
        return []

    rows: list[dict[str, Any]] = []
    for adata in scores:
        tdf = v2_vs.tidy_scores([adata], match_gene_strand=True)
        if tdf is None or tdf.empty or "raw_score" not in tdf.columns:
            continue
        tdf = tdf.copy()
        tdf["abs_raw"] = pd.to_numeric(tdf["raw_score"], errors="coerce").abs().fillna(0.0)
        best = tdf.sort_values("abs_raw", ascending=False).iloc[0]
        ot = str(best.get("output_type", "")).replace("OutputType.", "")
        target = str(best.get("gene_name", "") or "")
        if not target and "cpg_position" in best and pd.notna(best["cpg_position"]):
            target = f"CpG:{int(best['cpg_position'])}"
        if not target and "transcription_factor" in best and pd.notna(best["transcription_factor"]):
            target = str(best["transcription_factor"])
        if not target and "histone_mark" in best and pd.notna(best["histone_mark"]):
            target = str(best["histone_mark"])
        q_val = pd.to_numeric(best.get("quantile_score", np.nan), errors="coerce")
        rows.append(
            {
                "te_id": te_id,
                "pilot_label": label,
                "repName": str(te_row.get("repName", "")),
                "condition_curie": condition_curie,
                "biosample_name": biosample_name,
                "condition_is_top_v1_tissue": bool(condition_curie == c0),
                "v2_output_type": ot,
                "v2_functionality": map_output_type_to_functionality(ot),
                "v2_best_raw_score": float(best["raw_score"]),
                "v2_best_quantile": float(q_val) if pd.notna(q_val) else float("nan"),
                "v2_top_target": target,
                "v2_n_features_scored": int(len(tdf)),
            }
        )
    return rows


def run_dissection_and_report(
    *,
    results_dir: Path | None = None,
    stage2_cache_dir: Path | None = None,
    top_n_dissect: int = 5,
    top_n_v2: int = 10,
    report_name: str = "pilot_report.md",
) -> Path:
    """Generate summary plots, top-hit WT/Shuffled + ISM dissections, parallel v2 follow-up, and Markdown report."""
    from concurrent.futures import ThreadPoolExecutor, as_completed
    from alphagenome.data import gene_annotation

    ensure_dirs()
    out_dir = results_dir or (RESULTS_DIR / "pilot")
    s2_cache_dir = stage2_cache_dir or (CACHE_DIR / "stage2_perturb")
    fig_dir = out_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    by_te = pd.read_parquet(out_dir / "by_te_summary.parquet")
    by_func = pd.read_parquet(out_dir / "by_functionality.parquet")
    by_tf = pd.read_parquet(out_dir / "by_tissue_and_functionality.parquet")
    func_sum = pd.read_parquet(out_dir / "functionality_summary.parquet")
    tissue_sum = pd.read_parquet(out_dir / "tissue_summary.parquet")
    subfam_path = out_dir / "subfamily_enrichment.parquet"
    subfam_df = pd.read_parquet(subfam_path) if subfam_path.exists() else pd.DataFrame()

    # 1. Pilot-wide visualizations
    cal_fig = fig_dir / "pilot_calibration_by_functionality.png"
    _plot_calibration_by_functionality(by_func, cal_fig)

    te_func_fig = fig_dir / "te_x_functionality_heatmap.png"
    _plot_te_x_functionality_heatmap(by_func, te_func_fig)

    atlas_cmp_fig = fig_dir / "stage1_atlas_vs_stage2_perturb.png"
    _plot_atlas_vs_perturb(by_te[by_te.testable], atlas_cmp_fig)

    # Separate TE x Tissue heatmaps for key functionalities.
    tissue_figs: dict[str, Path] = {}
    for func in ("gene_expression", "chromatin_accessibility", "tss_promoter", "tf_binding", "splicing"):
        p = fig_dir / f"te_x_tissue_{func}.png"
        _plot_te_x_tissue_heatmap(by_tf, p, functionality=func)
        if p.exists():
            tissue_figs[func] = p

    # Follow up supported discoveries only. Fill unused slots with labelled examples.
    non_neg = by_te[by_te.testable]
    if "pilot_group" in non_neg:
        non_neg = non_neg[non_neg.pilot_group.ne("negative_control")]
    # 2. Deep dissection + AlphaGenome v2 follow-up (METHYLATION + SC_ATAC + SC_GENE_EXPRESSION) on top hits
    if top_n_dissect and not non_neg.empty:
        dna_model = create_dna_client()
        gtf = load_alphagenome_gtf()
        gtf_tx = gene_annotation.filter_protein_coding(gtf)
        gtf_tx = gene_annotation.filter_to_mane_select_transcript(gtf_tx)

    probe_file = CACHE_DIR / "api_probe.json"
    max_mnv = 1500
    if probe_file.exists():
        probed = int(json.loads(probe_file.read_text()).get("max_verified_mnv_len", 1500))
        if probed > 0:
            max_mnv = min(max_mnv, probed)

    is_hit_by_idx = (non_neg["n_empirical_hit_functionalities"] > 0).to_dict()
    is_cand_by_idx = (non_neg["n_tail_model_hit_functionalities"] > 0).to_dict()
    n_need = max(top_n_dissect, top_n_v2)
    picked_indices: list[int] = []
    seen_funcs: set[str] = set()
    _called = non_neg[
        (non_neg["n_empirical_hit_functionalities"] > 0)
        | (non_neg["n_tail_model_hit_functionalities"] > 0)
    ]
    for idx, r in _called.iterrows():
        if len(picked_indices) >= top_n_dissect:
            break
        f = str(r["top_functionality"])
        if f not in seen_funcs:
            picked_indices.append(idx)
            seen_funcs.add(f)
    for idx, _ in non_neg.iterrows():
        if len(picked_indices) >= n_need:
            break
        if idx not in picked_indices:
            picked_indices.append(idx)

    dissect_indices = picked_indices[:top_n_dissect]
    v2_indices = picked_indices[:top_n_v2]

    dissections: list[dict[str, Any]] = []
    for idx in dissect_indices:
        row = by_te.loc[idx]
        dissections.append(
            _dissect_top_hit(
                dna_model, gtf_tx, row, by_tf, fig_dir, max_window_bp=max_mnv
            )
        )

    # Run AlphaGenome v2 follow-up in parallel (up to 4 workers) across top_n_v2 hits!
    v2_followup_rows: list[dict[str, Any]] = []
    def _v2_worker(row_s: pd.Series) -> list[dict[str, Any]]:
        local_v2 = create_v2_dna_client()
        return _run_v2_followup(local_v2, row_s, by_tf, max_window_bp=max_mnv)

    with ThreadPoolExecutor(max_workers=min(4, max(1, len(v2_indices)))) as ex:
        futs = [ex.submit(_v2_worker, by_te.loc[i]) for i in v2_indices]
        for fut in as_completed(futs):
            try:
                v2_followup_rows.extend(fut.result())
            except Exception as exc:
                logger.warning("v2 worker error: %s", exc)

    v2_df = pd.DataFrame(v2_followup_rows)
    if v2_indices:
        requested = by_te.loc[v2_indices, ["te_id", "pilot_label", "top_functionality"]].copy()
        requested["returned"] = requested.te_id.isin(v2_df.get("te_id", []))
        requested["evidence"] = [
            "empirical_screen" if is_hit_by_idx[i] else
            "tail_model_exploratory" if is_cand_by_idx[i] else "illustrative"
            for i in v2_indices
        ]
        requested.to_csv(out_dir / "stage3_coverage.tsv", sep="\t", index=False)
    if not v2_df.empty:
        v2_df = v2_df.merge(requested[["te_id", "evidence"]], on="te_id", validate="m:1")
        v2_df.to_parquet(out_dir / "stage3_v2_followup.parquet", index=False)
        v2_df.to_csv(out_dir / "stage3_v2_followup.tsv", sep="\t", index=False)

    # 3. Throughput & genome-wide scaling stats
    s1_path = out_dir / "stage1_atlas_summary.parquet"
    s1_median_s = 0.0
    if s1_path.exists():
        s1_df = pd.read_parquet(s1_path, columns=["te_id", "elapsed_s"])
        s1_df = s1_df[s1_df["te_id"].isin(set(by_te["te_id"].astype(str)))]
        s1_median_s = float(s1_df["elapsed_s"].median()) if not s1_df.empty else 0.0

    # Median API latency of ONE shuffle seed, over the copies analysed in this run.
    k_seeds = int(by_te["n_seeds_run"].max()) if "n_seeds_run" in by_te.columns else 0
    s2_times: list[float] = []
    for tid in by_te["te_id"].astype(str):
        p = s2_cache_dir / f"{tid.replace(':', '_').replace('/', '_')}.parquet"
        if not p.exists():
            continue
        tdf = pd.read_parquet(p, columns=["rep_idx", "api_elapsed_s"]).drop_duplicates("rep_idx")
        s2_times.extend(tdf["api_elapsed_s"].astype(float).tolist())
    s2_median_s = float(np.median(s2_times)) if s2_times else 0.0

    cat_summary_path = CACHE_DIR.parent / "catalog" / "catalog_summary.json"
    cat_summary = (
        json.loads(cat_summary_path.read_text()) if cat_summary_path.exists() else {}
    )

    is_ctrl_te = (
        by_te["pilot_group"].eq("negative_control")
        if "pilot_group" in by_te.columns
        else pd.Series(False, index=by_te.index)
    )
    n_ctrl = int(is_ctrl_te.sum())
    n_disc = int(len(by_te) - n_ctrl)
    n_disc_hit = int((by_te.loc[~is_ctrl_te, "n_empirical_hit_functionalities"] > 0).sum())
    n_ctrl_hit = int((by_te.loc[is_ctrl_te, "n_empirical_hit_functionalities"] > 0).sum())
    n_disc_cand = int((by_te.loc[~is_ctrl_te, "n_tail_model_hit_functionalities"] > 0).sum())
    n_ctrl_cand = int((by_te.loc[is_ctrl_te, "n_tail_model_hit_functionalities"] > 0).sum())
    n_ctrl_testable = int(by_te.loc[is_ctrl_te, "testable"].sum())
    _disc_bf = by_func[~by_func["is_null_control"] & by_func["testable"]]
    n_family = int(len(_disc_bf))
    n_exceed = int(_disc_bf["exceeds_all_controls"].sum())
    alpha = float(by_func.fdr_alpha.iloc[0])
    groups = pd.read_csv(out_dir / "group_level_tests.tsv", sep="\t")
    group_md = groups.to_markdown(index=False) if len(groups) else "_No subset has 10 testable discoveries._"
    control = by_func[by_func.is_null_control & by_func.testable]
    ctrl_rate = (f"{control.tail_model_hit.mean():.3%}" if len(control) and
                 by_func.tail_model_p_cutoff.iloc[0] > 0 else "unavailable because there is no cutoff")
    recovery = out_dir / "pending_recovery.tsv"
    coverage = ""
    if recovery.exists():
        pending = pd.read_csv(recovery, sep="\t")
        coverage = (f"- **Coverage notes** — Missing Atlas records: {pending.missing_stage1.sum()}. "
                    f"Excluded controls with unavailable or unverifiable "
                    f"Stage 2 results: {pending.excluded_stage2.sum()}. See `pending_recovery.tsv`. Short copies use their entire sequence.")
    diagnostic = pd.read_csv(out_dir / "atlas_sensitivity.tsv", sep="\t")
    matched = diagnostic[diagnostic.is_null_control.eq(False) & diagnostic.n_avi_matched.ge(80)]
    support = (f"{len(matched)} of {len(diagnostic[diagnostic.is_null_control.eq(False)])} non-cCRE "
               "discoveries with Atlas data have at least 80 comparable controls on other chromosomes.")
    n_disc_testable = (
        int(by_te.loc[~is_ctrl_te, "testable"].sum()) if "testable" in by_te.columns else n_disc
    )
    report_title = report_name.rsplit(".", 1)[0].replace("_", " ").title()
    report_title = report_title.replace("Sva ", "SVA ").replace("Line1 ", "LINE-1 ")

    # 4. Write report
    report_path = out_dir / report_name
    lines: list[str] = [
        f"# AlphaGenome Human Retrotransposon Regulatory Screen — {report_title}",
        "",
        "> **Research Use Only**: Generated with AlphaGenome (non-clinical research tool; terms at https://deepmind.google.com/science/alphagenome/). All findings reflect predicted molecular/regulatory effects.",
        "",
        "## 1. Genome-Wide `hg38` Catalog Summary",
        "",
    ]
    if cat_summary:
        lines.append(
            f"- **Total canonical hg38 retrotransposon copies**: `{cat_summary.get('total_retrotransposon_copies', 0):,}`"
        )
        lines.append(
            f"- **ENCODE cCRE-overlapping copies**: `{cat_summary.get('ccre_overlapping_copies', 0):,}`"
        )
        lines.append(
            f"- **Young copies flagged for short-read mappability risk (divergence/subfamily proxy, not a mappability track)**: `{cat_summary.get('low_mappability_risk_count', 0):,}`"
        )
        lines.append(
            f"- **By TE class**: `{cat_summary.get('by_repClass', {})}`"
        )
        lines.append(
            f"- **By genomic compartment**: `{cat_summary.get('by_genomic_compartment', {})}`"
        )
        lines.append("")

    lines.extend(
        [
            "## 2. Cohort & Calibration Across All 8 Functionalities",
            "",
            f"- **Copies analysed**: `{len(by_te)}` (`{n_disc}` discovery, `{n_ctrl}` matched negative controls), all with exactly `K={k_seeds}` shuffle seeds",
            f"- **Reference coverage** — {n_disc_testable} / {n_disc} discoveries and {n_ctrl_testable} / {n_ctrl} controls. The BH family contains {n_family} copy × functionality comparisons.",
            coverage,
            *([f"- **Empirical screen at q ≤ {alpha:g}** — {n_disc_hit} discovery copies. The empirical floor in a stratum with n controls is 1/(n+1).",
            f"- **Exploratory tail screen at q ≤ {alpha:g}** — Copies flagged: {n_disc_cand}. Tests flagged: {int(_disc_bf.tail_model_hit.sum())}. {n_exceed} tests strictly exceed every matched control.",
            f"- **Leave-one-out diagnostic** — {n_ctrl_hit} empirical and {n_ctrl_cand} tail-screen control copies. Tail call rate per test is {ctrl_rate}. This cannot estimate the false discovery fraction among selected copies."] if n_family else
              ["**Untestable.** No reference stratum meets the support and length requirements. Only descriptive effects are available."]),
            "",
            "**Interpretation.** These are model screens. Discovery selection can use the same model and cCRE enrichment. The controls lack cCRE overlap. Neither BH column establishes discovery FDR for selected loci, and the results do not estimate genome-wide prevalence. Unsupported copies have no empirical comparison.",
            "",
            "### Methods",
            "",
            "Each statistic is the largest eligible absolute mean over tracks. A retained track must replicate with consistent sign. Missing seed rows count as zero. Promoter, accessibility, TF and histone effects require a negative shuffled-minus-reference score. Splicing, 3D and polyadenylation use unsigned magnitudes.",
            "",
            "Reference strata use repeat family, catalog compartment and perturbed length. At least 80 controls and a median length ratio within a factor of 1.25 are required. The magnitude filter assigns p = 1 before BH while the raw empirical ranks remain available. Exploratory extrapolation uses a pooled-shape Pareto tail beyond the largest control where supported, bounded below by 1/(20n).",
            "",
            "Tissue counts use sign-consistent retained scores, including top-25 rows below the storage threshold. The run-wide biosample panel is a descriptive denominator. A missing cached score cannot establish absence of activity.",
            "",
            "### Selection sensitivity",
            "",
            support,
            "The separate `atlas_sensitivity.tsv` compares non-cCRE copies within family and compartment, length within a factor of 1.25 and maximum AVI within two Phred units. It excludes the focal chromosome. This diagnostic cannot reproduce selection on individual functionality maxima.",
            "",
            "### Group contrasts",
            "",
            "Two-sided stratified rank comparisons describe selection-associated shifts. The win probability counts ties as half. The chromosome range omits each chromosome in turn and is a sensitivity diagnostic. Strict maximum expectations use within-stratum label permutations with ties.",
            "",
            group_md,
            "",
            "### Ranked testable copies",
            "",
            "| Rank | Label | Group | TE Subfamily | Class | Compartment | Top Functionality | Top Signed Δ | Rank score | Empirical q | Tail-model q (exploratory) | Top Tissue | Top Target / Gene | Stage 1 AVI Phred | Atlas Link |",
            "|---:|---|---|---|---|---|---|---:|---:|---:|---:|---|---|---:|---|",
        ]
    )

    if not n_disc_testable:
        lines = lines[:-3] + ["No testable discovery copies to rank."]
    for rank, (_, r) in enumerate(by_te[~is_ctrl_te & by_te.testable].head(20).iterrows(), start=1):
        url = next((str(r.get(k)) for k in ("atlas_hotspot_url", "atlas_locus_url") if pd.notna(r.get(k)) and r.get(k)), "")
        link_md = f"[Atlas]({url})" if url else "—"
        avi_val = r.get("max_avi_phred", np.nan)
        avi_str = f"{avi_val:.1f}" if pd.notna(avi_val) else "—"
        lines.append(
            f"| {rank} | `{r.get('pilot_label', r['te_id'])}` | {r.get('pilot_group', '')} | "
            f"`{r['repName']}` | {r['repClass']} | {r['genomic_compartment']} | "
            f"`{r['top_functionality']}` | `{r['top_signed_raw']:+.3f}` | `{r['top_empirical_z']:.2f}` | `{r.get('min_fdr_q', float('nan')):.3g}` | `{r.get('min_tail_model_fdr_q', float('nan')):.3g}` | "
            f"{r['top_biosample']} | `{r['top_target_feature']}` | {avi_str} | {link_md} |"
        )

    lines.extend(
        [
            "",
            "### Functionality Breakdown by Cohort Group (`negative_control` rows: controls called when tested against the other controls; `tau` is descriptive only)",
            "",
            func_sum.to_markdown(index=False) if not func_sum.empty else "_No summary rows._",
            "",
            "### Tissue × Functionality Combinations Among Called Copies (empirical and tail screens)",
            "",
            tissue_sum.head(25).to_markdown(index=False)
            if not tissue_sum.empty
            else "_No active tissue rows._",
            "",
            "### Retrotransposon Subfamily Enrichment (exact test stratified by cCRE class x null stratum, BH FDR over all tested subfamilies)",
            "",
            subfam_df.head(25).to_markdown(index=False)
            if not subfam_df.empty
            else "_No eligible subfamily tests._",
            "",
            "## 3. Visualizations",
            "",
            f"- Calibration across functionalities: `{cal_fig.name}`",
            *[f"- `{fig.name}`" for fig in (te_func_fig, atlas_cmp_fig) if fig.exists()],
        ]
    )
    for f_name, f_path in tissue_figs.items():
        lines.append(f"- TE × Tissue heatmap (`{f_name}`): `{f_path.name}`")

    if dissections:
        lines.extend(["", "## 4. Deep Mechanistic Dissections (Top-Ranked Copies; Called Copies First)", ""])
    elif not top_n_v2:
        lines.extend(["", "This offline rerun covers Stage 1 and Stage 2 statistics. No fresh Stage 3 follow-up was performed.", ""])
    for d, d_idx in zip(dissections, dissect_indices):
        lines.append(
            f"### `{d['pilot_label']}` (`{d['te_id']}`)"
        )
        d_row = by_te.loc[d_idx]
        lines.append(
            f"- **Evidence**: {'empirical screen match (' + str(d_row['empirical_hit_functionalities']) + ')' if is_hit_by_idx.get(d_idx, False) else ('exploratory tail-model candidate (' + str(d_row['tail_model_hit_functionalities']) + ')' if is_cand_by_idx.get(d_idx, False) else 'NOT called - shown for illustration only')} | empirical q = `{d_row.get('min_fdr_q', float('nan')):.3g}` | tail-model q = `{d_row.get('min_tail_model_fdr_q', float('nan')):.3g}`"
        )
        lines.append(
            f"- **Top functionality**: `{d['top_functionality']}` | **Plotted biosample**: `{d['biosample_plotted']}` (`{d['ontology_plotted']}`)"
        )
        if d.get("ism_track"):
            scope = (
                "plotted biosample"
                if d.get("ism_ontology_matched")
                else "plotted biosample has no track for this output; strongest track across all biosamples used"
            )
            lines.append(
                f"- **ISM readout**: `{d.get('ism_output')}` track `{d['ism_track']}` ({scope})"
            )
        if d.get("ism_peak_seq"):
            lines.append(
                f"- **ISM peak 15-bp sequence** (centered at 1-based `{d.get('ism_peak_pos_1based')}`): `{d['ism_peak_seq']}`"
            )
        if d.get("track_plot"):
            lines.append(f"- Track overlay: `{Path(d['track_plot']).name}`")
        if d.get("ism_plot"):
            lines.append(f"- ISM SeqLogo: `{Path(d['ism_plot']).name}`")
        lines.append("")

    if not v2_df.empty:
        lines.extend(
            [
                "## 4b. AlphaGenome v2 follow-up",
                "",
                f"Returned scores for {int(requested.returned.sum())} of {len(requested)} selected copies. "
                "See `stage3_coverage.tsv` for evidence labels and missing results. "
                "The single-seed follow-up uses the leading v1 tissue where supported or a fallback "
                "from the same functionality. Feature counts vary by output, and there are no v2 controls. "
                "These maxima are exploratory. Full results are in `stage3_v2_followup.tsv`.",
                "",
                v2_df[
                    [
                        "pilot_label",
                        "repName",
                        "evidence",
                        "biosample_name",
                        "condition_curie",
                        "condition_is_top_v1_tissue",
                        "v2_output_type",
                        "v2_best_raw_score",
                        "v2_n_features_scored",
                        "v2_top_target",
                    ]
                ].head(80).to_markdown(index=False),
                "",
            ]
        )

    # Scaling projections for full genome-wide screen
    lines.extend(
        [
            "## 5. Genome-Wide Scale-Up Projections",
            "",
            "Linear extrapolation from this run's median API latencies, assuming 4 concurrent requests and ignoring client-side overhead and throttling (measured wall time was about 2-3x higher).",
            "",
            f"| Genome-Wide Tier | Approx. Copies | Stage 1 (Atlas AVI) Est. Wall Time | Stage 2 (K={k_seeds}) Est. Wall Time (if run on top 10%) |",
            "|---|---:|---:|---:|",
        ]
    )
    for tier_name, n_copies in (
        ("Focused Subfamily / Gene-Panel Screen", 1_000),
        ("High-Priority cCRE + Exonized TE Screen", 25_000),
        ("Broad cCRE-Overlapping Genome-Wide Pool", 100_000),
    ):
        s1_hrs = (n_copies * s1_median_s) / (4.0 * 3600.0)
        s2_hrs = (0.10 * n_copies * s2_median_s * max(k_seeds, 1)) / (4.0 * 3600.0)
        lines.append(
            f"| {tier_name} | {n_copies:,} | ~{s1_hrs:.1f} h | ~{s2_hrs:.1f} h |"
        )

    report_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    logger.info("Wrote pilot report to %s", report_path)
    return report_path
