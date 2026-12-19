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
    df["row_label"] = (
        df["repName"].fillna("")
        + " | "
        + df["chrom"].astype(str)
        + ":"
        + (df["start"] // 1000).astype(str)
        + "kb ("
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
        cbar_kws={"label": "Empirical Z-Score vs. Negative Controls (clipped [-2, 15])"},
        ax=ax,
    )
    ax.set_title(
        f"Top {len(piv)} Regulatory Retrotransposon Discoveries: Empirical Z-Score × Functionality",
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
    sub = by_tf[by_tf["functionality"] == functionality].copy()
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
        cbar_kws={"label": f"Signed Δ {functionality} (Shuffled − WT; blue = TE activating)"},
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
    ax.axhline(2.0, color="gray", linestyle="--", linewidth=0.8)
    ax.axvline(15.0, color="gray", linestyle="--", linewidth=0.8)
    ax.set_xlabel("Stage 1: Peak Atlas AVI Phred Score inside TE")
    ax.set_ylabel("Stage 2: Max Empirical Z-Score (1 Mb Dinucleotide Shuffle)")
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

        # Extract mean effect across tracks per variant -> contribution matrix.
        def _extract_scalar(adata: Any) -> float:
            vals = np.asarray(adata.X, dtype=np.float64)
            if ontology_list and hasattr(adata, "var") and "ontology_curie" in adata.var.columns:
                mask = adata.var["ontology_curie"].astype(str) == ontology_list[0]
                if mask.any():
                    vals = vals[:, np.flatnonzero(mask.to_numpy())]
            return float(np.nanmean(vals)) if vals.size > 0 else 0.0

        ism_mat = ism.ism_matrix(
            [_extract_scalar(x[0]) for x in ism_scores],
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
    sub_o = (
        by_tf[
            (by_tf["te_id"] == te_id)
            & (~by_tf["ontology_curie"].isin(["N/A", "", "nan"]))
        ]
        .sort_values("abs_mean_raw", ascending=False)
        .drop_duplicates("ontology_curie")
    )
    for _, r_o in sub_o.head(15).iterrows():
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
        rows.append(
            {
                "te_id": te_id,
                "pilot_label": label,
                "repName": str(te_row.get("repName", "")),
                "condition_curie": condition_curie,
                "biosample_name": biosample_name,
                "v2_output_type": ot,
                "v2_functionality": map_output_type_to_functionality(ot),
                "v2_best_raw_score": float(best["raw_score"]),
                "v2_best_quantile": float(best.get("quantile_score", 0.0) or 0.0),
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
    _plot_atlas_vs_perturb(by_te, atlas_cmp_fig)

    # Separate TE x Tissue heatmaps for key functionalities.
    tissue_figs: dict[str, Path] = {}
    for func in ("gene_expression", "chromatin_accessibility", "tss_promoter", "tf_binding", "splicing"):
        p = fig_dir / f"te_x_tissue_{func}.png"
        _plot_te_x_tissue_heatmap(by_tf, p, functionality=func)
        if p.exists():
            tissue_figs[func] = p

    # 2. Deep dissection + AlphaGenome v2 follow-up (METHYLATION + SC_ATAC + SC_GENE_EXPRESSION) on top hits
    dna_model = create_dna_client()
    v2_model = create_v2_dna_client()
    gtf = load_alphagenome_gtf()
    gtf_tx = gene_annotation.filter_protein_coding(gtf)
    gtf_tx = gene_annotation.filter_to_mane_select_transcript(gtf_tx)

    probe_file = CACHE_DIR / "api_probe.json"
    max_mnv = 1500
    if probe_file.exists():
        probed = int(json.loads(probe_file.read_text()).get("max_verified_mnv_len", 1500))
        if probed > 0:
            max_mnv = min(max_mnv, probed)

    # Pick top hits covering distinct top functionalities first, then fill up to top_n_dissect / top_n_v2.
    non_neg = by_te[by_te.get("pilot_group", "") != "negative_control"] if "pilot_group" in by_te.columns else by_te
    n_need = max(top_n_dissect, top_n_v2)
    picked_indices: list[int] = []
    seen_funcs: set[str] = set()
    for idx, r in non_neg.iterrows():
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
    if not v2_df.empty:
        v2_df.to_parquet(out_dir / "stage3_v2_followup.parquet", index=False)
        v2_df.to_csv(out_dir / "stage3_v2_followup.tsv", sep="\t", index=False)

    # 3. Throughput & genome-wide scaling stats
    s1_path = out_dir / "stage1_atlas_summary.parquet"
    s1_median_s = 0.0
    if s1_path.exists():
        s1_df = pd.read_parquet(s1_path)
        s1_median_s = float(s1_df["elapsed_s"].median())

    s2_cache = sorted(s2_cache_dir.glob("*.parquet"))
    s2_times = []
    for p in s2_cache[:500]:
        tdf = pd.read_parquet(p, columns=["rep_idx", "api_elapsed_s"]).drop_duplicates("rep_idx")
        s2_times.append(float(tdf["api_elapsed_s"].sum()))
    s2_median_s = float(np.median(s2_times)) if s2_times else 0.0

    cat_summary_path = CACHE_DIR.parent / "catalog" / "catalog_summary.json"
    cat_summary = (
        json.loads(cat_summary_path.read_text()) if cat_summary_path.exists() else {}
    )

    # 4. Write report
    report_path = out_dir / report_name
    lines: list[str] = [
        "# AlphaGenome Human Retrotransposon Regulatory Screen — Pilot Report",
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
            f"- **Low-mappability young copies flagged (`milliDiv < 50`)**: `{cat_summary.get('low_mappability_risk_count', 0):,}`"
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
            "## 2. Pilot Cohort & Calibration Across All 8 Functionalities",
            "",
            f"- **Pilot copies scored**: `{len(by_te)}`",
            f"- **Stage 1 (Atlas AVI) median latency per copy**: `{s1_median_s:.2f} s`",
            f"- **Stage 2 (1 Mb K=3 dinucleotide shuffle, all 12 scorers × all biosamples) median latency per copy**: `{s2_median_s:.2f} s`",
            "",
            "### Top Ranked Retrotransposon Candidates (Overall)",
            "",
            "| Rank | Label | Group | TE Subfamily | Class | Compartment | Top Functionality | Top Signed Δ | Emp Z | Top Tissue | Top Target / Gene | Stage 1 AVI Phred | Atlas Link |",
            "|---:|---|---|---|---|---|---|---:|---:|---|---|---:|---|",
        ]
    )

    for rank, (_, r) in enumerate(by_te.head(20).iterrows(), start=1):
        url = str(r.get("atlas_hotspot_url") or r.get("atlas_locus_url") or "")
        link_md = f"[Atlas]({url})" if url else "—"
        avi_val = r.get("max_avi_phred", np.nan)
        avi_str = f"{avi_val:.1f}" if pd.notna(avi_val) else "—"
        lines.append(
            f"| {rank} | `{r.get('pilot_label', r['te_id'])}` | {r.get('pilot_group', '')} | "
            f"`{r['repName']}` | {r['repClass']} | {r['genomic_compartment']} | "
            f"`{r['top_functionality']}` | `{r['top_signed_raw']:+.3f}` | `{r['max_empirical_z']:.2f}` | "
            f"{r['top_biosample']} | `{r['top_target_feature']}` | {avi_str} | {link_md} |"
        )

    lines.extend(
        [
            "",
            "### Functionality Breakdown (Positive vs. Negative vs. Discovery vs. Young Low-Mappability)",
            "",
            func_sum.to_markdown(index=False) if not func_sum.empty else "_No summary rows._",
            "",
            "### Top Active Tissue × Functionality Combinations",
            "",
            tissue_sum.head(25).to_markdown(index=False)
            if not tissue_sum.empty
            else "_No active tissue rows._",
            "",
            "### Retrotransposon Subfamily Enrichment (Fisher's Exact + BH FDR)",
            "",
            subfam_df.head(25).to_markdown(index=False)
            if not subfam_df.empty
            else "_Not enough copies per subfamily in this cohort for enrichment._",
            "",
            "## 3. Visualizations",
            "",
            f"- Calibration across functionalities: `{cal_fig.name}`",
            f"- TE × Functionality heatmap: `{te_func_fig.name}`",
            f"- Stage 1 Atlas AVI vs. Stage 2 Perturbation: `{atlas_cmp_fig.name}`",
        ]
    )
    for f_name, f_path in tissue_figs.items():
        lines.append(f"- TE × Tissue heatmap (`{f_name}`): `{f_path.name}`")

    lines.extend(["", "## 4. Deep Mechanistic Dissections (Top Hits)", ""])
    for d in dissections:
        lines.append(
            f"### `{d['pilot_label']}` (`{d['te_id']}`)"
        )
        lines.append(
            f"- **Top functionality**: `{d['top_functionality']}` | **Plotted biosample**: `{d['biosample_plotted']}` (`{d['ontology_plotted']}`)"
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
                f"## 4b. AlphaGenome v2 Hybrid Follow-Up (Top {len(v2_indices)} Hits — CpG Methylation, Single-Cell ATAC & Single-Cell RNA)",
                "",
                "Each top `v1`-discovered hit was re-evaluated on **AlphaGenome v2** conditioned on its top discovered tissue (`condition_curie`), adding per-CpG `METHYLATION`, `SC_ATAC`, and `SC_GENE_EXPRESSION` alongside `v2` bulk validation (full table in `stage3_v2_followup.tsv`):",
                "",
                v2_df[
                    [
                        "pilot_label",
                        "repName",
                        "biosample_name",
                        "condition_curie",
                        "v2_output_type",
                        "v2_best_raw_score",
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
            "| Genome-Wide Tier | Approx. Copies | Stage 1 (Atlas AVI) Est. Wall Time (4 workers) | Stage 2 (1 Mb K=3) Est. Wall Time (if run on top 10%) |",
            "|---|---:|---:|---:|",
        ]
    )
    for tier_name, n_copies in (
        ("Focused Subfamily / Gene-Panel Screen", 1_000),
        ("High-Priority cCRE + Exonized TE Screen", 25_000),
        ("Broad cCRE-Overlapping Genome-Wide Pool", 100_000),
    ):
        s1_hrs = (n_copies * max(s1_median_s, 1.5)) / (4.0 * 3600.0)
        s2_hrs = (0.10 * n_copies * max(s2_median_s, 5.0)) / (2.0 * 3600.0)
        lines.append(
            f"| {tier_name} | {n_copies:,} | ~{s1_hrs:.1f} h | ~{s2_hrs:.1f} h |"
        )

    report_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    logger.info("Wrote pilot report to %s", report_path)
    return report_path
