"""Regulatory network reconstruction from Stage 2 tissue x functionality perturbation data."""

from __future__ import annotations

import json
import logging
import re
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import polars as pl

from alpha_transpo.aggregate import _bh_fdr, _ccre_stratum, stratified_exact_enrichment

logger = logging.getLogger(__name__)


_LINEAGE_RULES: tuple[tuple[str, str], ...] = (
    # Order matters: the first matching rule wins. Patterns are case-insensitive regexes with
    # explicit word boundaries so that e.g. "fat cell"/"mast cell" do not match "t cell",
    # "Peyer's patch" does not match "eye", and "NCI-H1437" does not match "H1".
    (
        "Pluripotent_Embryonic",
        r"\bh1\b|\bh7\b|\bh9\b|\bhues\d*|\bwtc11\b|\bhesc\b|embryonic stem|\bips\b|ipsc|pluripotent"
        r"|mesendoderm|\bectoderm|\bendoderm|\bmesoderm|trophoblast|chorion|placenta|amnio",
    ),
    (
        "Renal_Urinary",
        r"kidney|\brenal\b|nephron|glomerul|(?<!gall)bladder|urinary|urothel|ureter|\bcaki|\bachn\b|\bhek293",
    ),
    (
        "Immune_Hematopoietic",
        r"\bt[- ]cell|\bb[- ]cell|monocyte|macrophage|myeloid|hematopoietic|natural killer|lymphocyte"
        r"|lymphoblast|lymph node|\bspleen|thymus|\bblood\b(?! vessel)|\bk562\b|\bgm\d{5}\b|jurkat"
        r"|karpas|\boci-ly|\bhl-60\b|\bthp-1\b|\bdnd-41\b|bone marrow|\bcd4\b|\bcd8\b|\bcd14\b|\bcd34\b"
        r"|neutrophil|dendritic|mast cell|erythro|leuk|myeloma|\bmm\.1s\b|peyer|t-helper|t follicular|eosinophil|basophil|langerhans"
        r"|tonsil|\braji\b|mononuclear|myelocyte|reticulocyte|\bnb4\b|\bcmk\b|\bkbm-7\b|\bloucy\b",
    ),
    (
        "Brain_Neural",
        r"brain|cerebr|cerebell|cortex|neuron|neural|neuro|astrocyte|purkinje|hippocamp|spinal cord"
        r"|\bpfsk-1\b|\bu-87|\bm059j\b|\bsk-n-|\bsh-sy5y\b|\bbe2c\b|weri-rb|retina|\beye\b|glioma|glia"
        r"|putamen|caudate|nucleus accumbens|substantia nigra|amygdala|hypothalamus|thalamus|pituitary"
        r"|tibial nerve|choroid plexus|gyrus|medulla oblongata|\bpons\b|occipital|temporal lobe",
    ),
    (
        "Germline_Reproductive",
        r"testis|ovary|uter|vagina|prostate|germline|sperm|oocyte|cervi|endometri|fallopian|\bhela"
        r"|\blncap|\bishikawa|\b22rv1\b|\bpc-3\b|\bvcap\b|\bc4-2b\b",
    ),
    (
        "GI_Hepatic_Digestive",
        r"colon|stomach|intestin|esophag|liver|hepat|\bhepg2\b|pancrea|\bpanc1\b|\bcaco-2\b|\bhct116\b"
        r"|gastr(?!ocnemius)|rectum|rectal|duoden|ileum|jejun|\bht-29\b|\blovo\b|gallbladder|mucosa"
        r"|sigmoid|transverse",
    ),
    (
        "Cardiovascular_Muscle",
        r"heart|cardiac|aort|arter|ventric|atrium|atrial|muscle|myocyte|myoblast|myotube|gastrocnemius"
        r"|psoas|vascular|endotheli|\bhuvec\b|pericyte|\bvein\b|coronary|myocard",
    ),
    ("Respiratory_Lung", r"lung|bronch|trachea|\ba549\b|respiratory|nasal|alveol|\bimr-90\b|\bcalu3\b|\bpc-9\b|airway"),
    (
        "Stromal_Epithelial_Endocrine",
        r"skin|keratinocyte|fibroblast|\bhffc6\b|breast|mammary|\bmcf|epitheli|dermis|melanocyte"
        r"|adipo|\bfat\b|thyroid|adrenal|osteo|chondro|\bbone\b|cartilage|tendon|ligament|stromal"
        r"|mesenchymal|\bbj\b|\bwi38\b|epiderm|\bt47d\b",
    ),
)
_LINEAGE_COMPILED = tuple((name, re.compile(pat, re.IGNORECASE)) for name, pat in _LINEAGE_RULES)


def classify_tissue_lineage(biosample_name: str, biosample_type: str = "") -> str:
    """Map an AlphaGenome biosample name to a coarse biological lineage (heuristic label)."""
    s = biosample_name or ""
    for name, pattern in _LINEAGE_COMPILED:
        if pattern.search(s):
            return name
    return "Other_CellLine"


def is_named_gene(gene_name: str) -> bool:
    """Return True for HGNC named genes (excluding raw ENSG IDs and empty strings)."""
    g = (gene_name or "").strip()
    if not g or g.startswith("ENSG"):
        return False
    return True


def window_gene_universe(
    te_df: pl.DataFrame, *, half_window: int = 524_288
) -> tuple[dict[str, str], dict[str, set[str]]]:
    """Genes inside each TE's 1 Mb AlphaGenome scoring window, from the GENCODE annotation.

    This is the universe of genes that *could* have been called as regulated by a copy. It is
    derived from the annotation, not from which genes happened to pass the Stage 2 storage floor,
    so genes near weak copies are not under-represented.

    Returns (gene_name -> gene_type, te_id -> set of gene names).
    """
    from alpha_transpo.catalog import load_alphagenome_gtf

    gtf = load_alphagenome_gtf()
    genes = gtf[gtf["Feature"] == "gene"][["Chromosome", "Start", "End", "gene_name", "gene_type"]]
    gene_type = dict(zip(genes["gene_name"].astype(str), genes["gene_type"].astype(str)))
    by_te: dict[str, set[str]] = {}
    by_chrom = {c: g.sort_values("Start") for c, g in genes.groupby("Chromosome", observed=True)}
    for r in te_df.select(["te_id", "chrom", "start", "end"]).iter_rows(named=True):
        g = by_chrom.get(r["chrom"])
        if g is None:
            by_te[r["te_id"]] = set()
            continue
        # The scored 1 Mb interval is centred on the perturbed window, which lies inside the
        # copy; the offset from the copy midpoint is at most half the copy length (<1% of the
        # window), so the midpoint is used here.
        mid = (int(r["start"]) + int(r["end"])) // 2
        lo, hi = mid - half_window, mid + half_window
        m = (g["Start"].to_numpy() < hi) & (g["End"].to_numpy() > lo)
        by_te[r["te_id"]] = set(g["gene_name"].astype(str).to_numpy()[m])
    return gene_type, by_te


def build_regulatory_networks(
    results_dir: Path,
    stage2_cache_dir: Path | None = None,
    *,
    output_dir: Path | None = None,
    family_label: str = "SVA",
) -> dict[str, Any]:
    """Reconstruct tripartite TF -> TE -> Gene networks, multi-gene cis hubs, subfamily
    regulons, tissue-lineage programs, and the 1 Mb-window background gene universe.

    Edges are built only from track-level hits (TE x functionality passed a screen and the track's
    own effect reaches the smallest copy-level statistic called in its stratum). ``stage2_cache_dir`` is accepted for backwards
    compatibility and ignored."""
    out_dir = output_dir or (results_dir / "networks")
    out_dir.mkdir(parents=True, exist_ok=True)

    btf = pl.read_parquet(results_dir / "by_tissue_and_functionality.parquet")
    by_te = pl.read_parquet(results_dir / "by_te_summary.parquet")

    disc_tes = set(
        by_te.filter((pl.col("pilot_group") != "negative_control") & pl.col("testable"))["te_id"].to_list()
    )
    # Edges use rigorous empirical calls and exploratory tail-model candidates alike; the
    # `evidence` column on every row says which, and the summary counts them separately.
    hits = btf.filter(
        (pl.col("empirical_hit") | pl.col("tail_model_hit")) & pl.col("te_id").is_in(list(disc_tes))
    ).with_columns(
        pl.when(pl.col("empirical_hit"))
        .then(pl.lit("empirical_screen"))
        .otherwise(pl.lit("tail_model_exploratory"))
        .alias("evidence")
    ).with_columns(
        pl.struct(["biosample_name", "biosample_type"])
        .map_elements(
            lambda x: classify_tissue_lineage(x["biosample_name"], x["biosample_type"]),
            return_dtype=pl.String,
        )
        .alias("lineage")
    )

    # 1. Background gene universe: every annotated gene inside the 1 Mb scoring window of a
    #    tested discovery copy (annotation-derived; independent of Stage 2 score thresholds).
    te_to_rep = dict(zip(by_te["te_id"].to_list(), by_te["repName"].to_list()))
    disc_te_df = by_te.filter(pl.col("te_id").is_in(list(disc_tes)))
    gene_type_by_name, genes_by_te = window_gene_universe(disc_te_df) if disc_tes else ({}, {})
    bg_genes_all: set[str] = set().union(*genes_by_te.values()) if genes_by_te else set()

    def _is_coding(g: str) -> bool:
        return gene_type_by_name.get(g, "") == "protein_coding"

    bg_named = sorted(g for g in bg_genes_all if is_named_gene(g))
    bg_coding = sorted(g for g in bg_genes_all if _is_coding(g))
    (out_dir / "background_genes_all_named.txt").write_text("\n".join(bg_named) + "\n")
    (out_dir / "background_genes_coding.txt").write_text("\n".join(bg_coding) + "\n")
    # Number of tested windows that contain each gene (genes in TE-dense regions get more
    # chances to be "regulated"; exported so enrichment can be weighted or checked for this).
    opp: dict[str, int] = {}
    for gs in genes_by_te.values():
        for g in gs:
            opp[g] = opp.get(g, 0) + 1
    pl.DataFrame(
        {
            "gene_name": list(opp.keys()),
            "n_tested_windows": list(opp.values()),
            "gene_type": [gene_type_by_name.get(g, "") for g in opp],
        }
    ).sort("n_tested_windows", descending=True).write_csv(
        out_dir / "background_gene_opportunity.tsv", separator="\t"
    )

    # 2. Signed TE -> Target Gene regulatory edges (RNA_SEQ + Splicing)
    rna_hits = hits.filter(
        (pl.col("functionality") == "gene_expression")
        & (pl.col("gene_name").is_not_null())
        & (pl.col("gene_name") != "")
    )
    te_gene_edges = (
        rna_hits.sort("abs_mean_raw", descending=True)
        .group_by(["te_id", "repName", "gene_name", "gene_id"])
        .agg(
            pl.col("mean_raw_score").first().alias("best_signed_raw"),
            pl.col("abs_mean_raw").first().alias("best_abs_raw"),
            pl.col("empirical_z_score").max().alias("max_empirical_z"),
            pl.col("biosample_name").first().alias("top_biosample"),
            pl.col("lineage").first().alias("top_lineage"),
            pl.col("biosample_name").n_unique().alias("n_tissues_hit"),
            pl.col("evidence").unique().sort().str.join(",").alias("evidence"),
            pl.col("lineage").n_unique().alias("n_lineages_hit"),
            pl.col("ccre_class").first().alias("ccre_class"),
            pl.col("genomic_compartment").first().alias("genomic_compartment"),
            pl.col("nearest_tss_dist").first().alias("nearest_tss_dist"),
        )
        .with_columns(
            pl.when(pl.col("best_signed_raw") < 0)
            .then(pl.lit("activating"))
            .otherwise(pl.lit("repressive"))
            .alias("native_te_effect"),
            pl.col("gene_name")
            .map_elements(is_named_gene, return_dtype=pl.Boolean)
            .alias("is_named_gene"),
            pl.col("gene_name")
            .map_elements(_is_coding, return_dtype=pl.Boolean)
            .alias("is_protein_coding_symbol"),
        )
        .sort("max_empirical_z", descending=True)
    )
    te_gene_edges.write_csv(out_dir / "te_to_gene_edges.tsv", separator="\t")

    # Splicing TE -> Gene edges
    spl_hits = hits.filter(
        (pl.col("functionality") == "splicing")
        & (pl.col("gene_name").is_not_null())
        & (pl.col("gene_name") != "")
    )
    te_spl_edges = (
        spl_hits.sort("abs_mean_raw", descending=True)
        .group_by(["te_id", "repName", "gene_name", "gene_id"])
        .agg(
            pl.col("mean_raw_score").first().alias("best_signed_raw"),
            pl.col("abs_mean_raw").first().alias("best_abs_raw"),
            pl.col("empirical_z_score").max().alias("max_empirical_z"),
            pl.col("biosample_name").first().alias("top_biosample"),
            pl.col("lineage").first().alias("top_lineage"),
            pl.col("biosample_name").n_unique().alias("n_tissues_hit"),
            pl.col("evidence").unique().sort().str.join(",").alias("evidence"),
        )
        .sort("max_empirical_z", descending=True)
    )
    te_spl_edges.write_csv(out_dir / "te_to_splicing_gene_edges.tsv", separator="\t")

    # Polyadenylation TE -> Gene edges (unsigned cleavage-site usage ratio; scored separately
    # from gene expression).
    te_pa_edges = (
        hits.filter(
            (pl.col("functionality") == "polyadenylation")
            & (pl.col("gene_name").is_not_null())
            & (pl.col("gene_name") != "")
        )
        .sort("abs_mean_raw", descending=True)
        .group_by(["te_id", "repName", "gene_name", "gene_id"])
        .agg(
            pl.col("abs_mean_raw").first().alias("best_abs_raw"),
            pl.col("empirical_z_score").max().alias("max_empirical_z"),
            pl.col("biosample_name").first().alias("top_biosample"),
            pl.col("lineage").first().alias("top_lineage"),
            pl.col("biosample_name").n_unique().alias("n_tissues_hit"),
            pl.col("evidence").unique().sort().str.join(",").alias("evidence"),
        )
        .sort("max_empirical_z", descending=True)
    )
    te_pa_edges.write_csv(out_dir / "te_to_polyadenylation_gene_edges.tsv", separator="\t")

    # 3. Upstream TF -> TE regulatory edges & TF x Subfamily enrichment
    tf_hits = hits.filter(
        (pl.col("functionality") == "tf_binding")
        & (pl.col("transcription_factor").is_not_null())
        & (pl.col("transcription_factor") != "")
    )
    tf_te_edges = (
        tf_hits.sort("abs_mean_raw", descending=True)
        .group_by(["transcription_factor", "te_id", "repName"])
        .agg(
            pl.col("mean_raw_score").first().alias("best_signed_raw"),
            pl.col("abs_mean_raw").first().alias("best_abs_raw"),
            pl.col("empirical_z_score").max().alias("max_empirical_z"),
            pl.col("biosample_name").first().alias("top_biosample"),
            pl.col("lineage").first().alias("top_lineage"),
            pl.col("biosample_name").n_unique().alias("n_tissues_hit"),
            pl.col("evidence").unique().sort().str.join(",").alias("evidence"),
            pl.col("ccre_class").first().alias("ccre_class"),
        )
        .sort("max_empirical_z", descending=True)
    )
    tf_te_edges.write_csv(out_dir / "tf_to_te_edges.tsv", separator="\t")

    # Use the same assignment as the parent TF test, including the testability mask.
    disc_pd = (pl.read_parquet(results_dir / "by_functionality.parquet")
               .filter((pl.col("functionality") == "tf_binding") & pl.col("testable")
                       & ~pl.col("is_null_control"))
               .select("te_id", "repName", "ccre_class", "null_stratum").to_pandas())
    strata = (_ccre_stratum(disc_pd["ccre_class"]) + "|" +
              disc_pd["null_stratum"].astype(str)).to_numpy()
    te_arr = disc_pd["te_id"].to_numpy()
    rep_arr = disc_pd["repName"].to_numpy()
    subfams = [r for r, n in disc_pd["repName"].value_counts().items() if n >= 3]
    bound_by_tf: dict[str, set[str]] = {}
    for tf_name, tid in tf_te_edges.select(["transcription_factor", "te_id"]).iter_rows():
        bound_by_tf.setdefault(tf_name, set()).add(tid)
    max_z_pair = {
        (t, r): z
        for t, r, z in tf_te_edges.group_by(["transcription_factor", "repName"])
        .agg(pl.col("max_empirical_z").max())
        .iter_rows()
    }
    tf_subfam_rows: list[dict[str, Any]] = []
    for tf_name, bound in bound_by_tf.items():
        if len(bound) < 3:
            continue
        hit = np.isin(te_arr, list(bound))
        for rep in subfams:
            in_grp = rep_arr == rep
            p_val, expected, k_in = stratified_exact_enrichment(in_grp, hit, strata)
            tf_subfam_rows.append(
                {
                    "transcription_factor": tf_name,
                    "repName": rep,
                    "evidence": "exploratory_association",
                    "n_bound_in_subfam": int(k_in),
                    "n_tested_in_subfam": int(in_grp.sum()),
                    "total_bound_all": int(hit.sum()),
                    "expected_bound_stratified": round(expected, 3),
                    "enrichment_ratio": round(k_in / expected, 2) if expected > 0 else None,
                    "stratified_exact_p": float(p_val),
                    "max_z": round(float(max_z_pair.get((tf_name, rep), float("nan"))), 2),
                }
            )
    if tf_subfam_rows:
        tf_subfam_pd = pd.DataFrame(tf_subfam_rows)
        tf_subfam_pd["fdr_q"] = _bh_fdr(tf_subfam_pd["stratified_exact_p"].to_numpy())
        tf_subfam_df = pl.from_pandas(
            tf_subfam_pd.sort_values(["fdr_q", "stratified_exact_p"]).reset_index(drop=True)
        )
        tf_subfam_df.write_csv(out_dir / "tf_x_subfamily_enrichment.tsv", separator="\t")

    else:
        pd.DataFrame(columns=["transcription_factor", "repName", "evidence", "n_bound_in_subfam",
            "n_tested_in_subfam", "total_bound_all", "expected_bound_stratified", "enrichment_ratio",
            "stratified_exact_p", "max_z", "fdr_q"]).to_csv(
                out_dir / "tf_x_subfamily_enrichment.tsv", sep="\t", index=False)

    # 4. Tripartite associations at the same TE locus
    tripartite = (
        tf_te_edges.rename(
            {
                "max_empirical_z": "tf_z",
                "evidence": "tf_evidence",
                "top_biosample": "tf_biosample",
                "top_lineage": "tf_lineage",
            }
        )
        .select(["transcription_factor", "te_id", "repName", "tf_z", "tf_biosample", "tf_lineage", "tf_evidence"])
        .join(
            te_gene_edges.rename(
                {
                    "max_empirical_z": "gene_z",
                    "evidence": "gene_evidence",
                    "top_biosample": "gene_biosample",
                    "top_lineage": "gene_lineage",
                }
            ).select(
                [
                    "te_id",
                    "gene_name",
                    "native_te_effect",
                    "best_signed_raw",
                    "gene_z",
                    "gene_evidence",
                    "gene_biosample",
                    "gene_lineage",
                    "is_protein_coding_symbol",
                ]
            ),
            on="te_id",
            how="inner",
        )
        .with_columns(
            (pl.col("tf_lineage") == pl.col("gene_lineage")).alias("same_lineage_match"),
            (pl.col("tf_biosample") == pl.col("gene_biosample")).alias("exact_biosample_match"),
        )
        .sort(["exact_biosample_match", "same_lineage_match", "gene_z", "tf_z"], descending=True)
    )
    tripartite.write_csv(out_dir / "tripartite_tf_te_gene.tsv", separator="\t")

    # 5. Single-locus multi-gene cis hubs (>= 2 unique regulated genes within 1 Mb)
    hist_by_te = (
        hits.filter(pl.col("functionality") == "histone_marks")
        .sort("abs_mean_raw", descending=True)
        .group_by("te_id")
        .agg(
            pl.col("histone_mark").drop_nulls().unique().head(4).str.join(",").alias("top_histone_marks"),
            pl.col("empirical_z_score").max().alias("histone_max_z"),
        )
    )
    c3d_by_te = (
        hits.filter(pl.col("functionality") == "chromatin_3d")
        .group_by("te_id")
        .agg(
            pl.col("empirical_z_score").max().alias("chromatin_3d_max_z"),
            pl.col("biosample_name").first().alias("chromatin_3d_biosample"),
        )
    )
    tfs_by_te = (
        tf_te_edges.sort("max_empirical_z", descending=True)
        .group_by("te_id")
        .agg(
            pl.col("transcription_factor").head(6).str.join(",").alias("bound_tfs"),
            pl.col("transcription_factor").n_unique().alias("n_bound_tfs"),
        )
    )

    hubs = (
        te_gene_edges.group_by("te_id")
        .agg(
            pl.col("repName").first().alias("repName"),
            pl.col("ccre_class").first().alias("ccre_class"),
            pl.col("genomic_compartment").first().alias("genomic_compartment"),
            pl.col("gene_name").n_unique().alias("n_regulated_genes"),
            pl.col("gene_name")
            .filter(pl.col("native_te_effect") == "activating")
            .unique()
            .str.join(",")
            .alias("activated_genes"),
            pl.col("gene_name")
            .filter(pl.col("native_te_effect") == "repressive")
            .unique()
            .str.join(",")
            .alias("repressed_genes"),
            pl.col("gene_name")
            .filter(pl.col("native_te_effect") == "activating")
            .n_unique()
            .alias("n_activated_genes"),
            pl.col("gene_name")
            .filter(pl.col("native_te_effect") == "repressive")
            .n_unique()
            .alias("n_repressed_genes"),
            pl.col("max_empirical_z").max().alias("max_gene_z"),
            pl.col("top_lineage").first().alias("top_lineage"),
            pl.col("top_biosample").first().alias("top_biosample"),
        )
        .filter(pl.col("n_regulated_genes") >= 2)
        .join(c3d_by_te, on="te_id", how="left")
        .join(hist_by_te, on="te_id", how="left")
        .join(tfs_by_te, on="te_id", how="left")
        .join(
            by_te.select(["te_id", "max_avi_phred", "hotspot_variant", "atlas_hotspot_url"]),
            on="te_id",
            how="left",
        )
        .sort(["n_regulated_genes", "max_gene_z"], descending=True)
    )
    hubs.write_csv(out_dir / "multigene_cis_hubs.tsv", separator="\t")

    # 6. Candidate trans-amplifying hubs: regulated target genes that are themselves TFs/ZNF/chromatin factors
    known_tfs = set(
        btf.filter(pl.col("functionality") == "tf_binding")["transcription_factor"]
        .drop_nulls()
        .unique()
        .to_list()
    )
    trans_candidates = (
        te_gene_edges.filter(
            pl.col("gene_name").is_in(list(known_tfs))
            | pl.col("gene_name").str.starts_with("ZNF")
            | pl.col("gene_name").str.starts_with("ZBTB")
            | pl.col("gene_name").str.starts_with("KDM")
            | pl.col("gene_name").str.starts_with("KMT")
            | pl.col("gene_name").str.starts_with("HDAC")
            | pl.col("gene_name").str.starts_with("SOX")
            | pl.col("gene_name").str.starts_with("FOX")
            | pl.col("gene_name").str.starts_with("HOX")
            | pl.col("gene_name").str.starts_with("NR")
        )
        .with_columns(
            pl.col("gene_name").is_in(list(known_tfs)).alias("in_alphagenome_chip_tf_panel")
        )
        .sort("max_empirical_z", descending=True)
    )
    trans_candidates.write_csv(out_dir / "regulated_tf_trans_hubs.tsv", separator="\t")

    # 7. Lineage x Subfamily regulatory programs
    lineage_prog = (
        hits.group_by(["lineage", "functionality", "repName"])
        .agg(
            pl.col("te_id").n_unique().alias("n_tes"),
            pl.col("gene_name").drop_nulls().filter(pl.col("gene_name") != "").n_unique().alias("n_genes"),
            pl.col("empirical_z_score").max().alias("max_z"),
            pl.col("abs_mean_raw").median().alias("median_abs_raw"),
        )
        .sort(["n_tes", "max_z"], descending=True)
    )
    lineage_prog.write_csv(out_dir / "lineage_x_subfamily_programs.tsv", separator="\t")

    # 8. Export clean gene lists for Reactome & STRING (global + activated + repressive + per-subfamily + per-lineage)
    genesets_dir = out_dir / "genesets"
    genesets_dir.mkdir(parents=True, exist_ok=True)
    genesets: dict[str, list[str]] = {}

    def _save_gs(name: str, gene_list: list[str]) -> None:
        clean = sorted({g for g in gene_list if _is_coding(g)})
        genesets[name] = clean
        (genesets_dir / f"{name}.txt").write_text("\n".join(clean) + "\n")

    _save_gs("all_regulated_coding", te_gene_edges["gene_name"].to_list())
    _save_gs(
        "activated_coding",
        te_gene_edges.filter(pl.col("native_te_effect") == "activating")["gene_name"].to_list(),
    )
    _save_gs(
        "repressive_coding",
        te_gene_edges.filter(pl.col("native_te_effect") == "repressive")["gene_name"].to_list(),
    )
    _save_gs("splicing_coding", te_spl_edges["gene_name"].to_list())
    _save_gs("polyadenylation_coding", te_pa_edges["gene_name"].to_list())
    _save_gs("upstream_tfs", tf_te_edges["transcription_factor"].to_list())

    for rep in sorted(te_gene_edges["repName"].unique().to_list()):
        sub = te_gene_edges.filter(pl.col("repName") == rep)
        _save_gs(f"subfam_{rep}_coding", sub["gene_name"].to_list())
    for lin in sorted(rna_hits["lineage"].unique().to_list()):
        sub = rna_hits.filter(pl.col("lineage") == lin)
        _save_gs(f"lineage_{lin}_coding", sub["gene_name"].to_list())

    # 9. Cytoscape-ready node & edge tables for the high-confidence tripartite network
    cyto_edges = []
    for r in tf_te_edges.filter(pl.col("max_empirical_z") >= 2.5).iter_rows(named=True):
        cyto_edges.append(
            {
                "source": r["transcription_factor"],
                "target": r["te_id"],
                "edge_type": "TF_binds_TE",
                "direction": "binding",
                "evidence": r["evidence"],
                "weight_rank_score": round(float(r["max_empirical_z"]), 3),
                "top_biosample": r["top_biosample"],
                "top_lineage": r["top_lineage"],
            }
        )
    for r in te_gene_edges.filter(pl.col("max_empirical_z") >= 5.0).iter_rows(named=True):
        cyto_edges.append(
            {
                "source": r["te_id"],
                "target": r["gene_name"],
                "edge_type": f"TE_{r['native_te_effect']}_gene",
                "direction": r["native_te_effect"],
                "evidence": r["evidence"],
                "weight_rank_score": round(float(r["max_empirical_z"]), 3),
                "top_biosample": r["top_biosample"],
                "top_lineage": r["top_lineage"],
            }
        )
    cyto_edges_df = pl.DataFrame(cyto_edges)
    cyto_edges_df.write_csv(out_dir / "cytoscape_edges.tsv", separator="\t")

    node_rows: dict[str, dict[str, Any]] = {}
    for r in cyto_edges:
        if r["edge_type"] == "TF_binds_TE":
            node_rows.setdefault(r["source"], {"node_id": r["source"], "node_type": "TF", "subfamily": ""})
            node_rows.setdefault(
                r["target"],
                {"node_id": r["target"], "node_type": "TE_locus", "subfamily": te_to_rep.get(r["target"], "")},
            )
        else:
            node_rows.setdefault(
                r["source"],
                {"node_id": r["source"], "node_type": "TE_locus", "subfamily": te_to_rep.get(r["source"], "")},
            )
            node_rows.setdefault(r["target"], {"node_id": r["target"], "node_type": "Target_Gene", "subfamily": ""})
    pl.DataFrame(list(node_rows.values())).write_csv(out_dir / "cytoscape_nodes.tsv", separator="\t")

    summary = {
        "family": family_label,
        "n_discovery_tes": by_te.filter(pl.col("pilot_group") != "negative_control").height,
        "n_testable_discovery_tes": len(disc_tes),
        "evidence_note": "All edges describe model screens. Neither edge class establishes discovery FDR.",
        "n_track_rows_empirical_screen": int(hits.filter(pl.col("evidence") == "empirical_screen").height),
        "n_track_rows_tail_model_exploratory": int(
            hits.filter(pl.col("evidence") == "tail_model_exploratory").height
        ),
        "bg_all_named_genes_in_1mb_windows": len(bg_named),
        "bg_coding_genes_in_1mb_windows": len(bg_coding),
        "n_te_gene_edges": int(te_gene_edges.height),
        "n_unique_regulated_genes_all": int(te_gene_edges["gene_name"].n_unique()),
        "n_unique_regulated_coding_genes": len(genesets["all_regulated_coding"]),
        "n_activating_edges": int(te_gene_edges.filter(pl.col("native_te_effect") == "activating").height),
        "n_repressive_edges": int(te_gene_edges.filter(pl.col("native_te_effect") == "repressive").height),
        "n_splicing_edges": int(te_spl_edges.height),
        "n_polyadenylation_edges": int(te_pa_edges.height),
        "n_tf_te_edges": int(tf_te_edges.height),
        "n_unique_bound_tfs": int(tf_te_edges["transcription_factor"].n_unique()),
        "n_tripartite_chains": int(tripartite.height),
        "n_same_lineage_tripartite": int(tripartite.filter(pl.col("same_lineage_match")).height),
        "n_multigene_hubs_ge2": int(hubs.height),
        "n_multigene_hubs_ge5": int(hubs.filter(pl.col("n_regulated_genes") >= 5).height),
        "n_regulated_tf_trans_hub_edges": int(trans_candidates.height),
        "n_regulated_tf_unique_genes": int(trans_candidates["gene_name"].n_unique()),
        "geneset_sizes": {k: len(v) for k, v in genesets.items()},
    }
    (out_dir / "network_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary
