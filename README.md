# alpha-transpo

Hybrid **AlphaGenome** (`Atlas AVI` + `v1` 714-biosample sweep + `v2` CpG methylation & single-cell follow-up) pipeline for discovering and mechanistically dissecting gene-regulatory human (`hg38`) retrotransposons across all 8 regulatory functionalities.

> **Research Use Only**: Uses Google DeepMind's AlphaGenome research API (`https://deepmind.google.com/science/alphagenome/`). Outputs reflect predicted molecular/regulatory effects only.

## Architecture

1. **Stage 0 — Genome-Wide `hg38` Catalog (`build-catalog`)**: Combines UCSC hg38 RepeatMasker (`LINE`, `SINE`, `LTR`, `Retroposon`; ~4.02M canonical copies), AlphaGenome's GENCODE v46 GTF, and ENCODE Registry V4 cCREs, flagging young low-mappability subfamilies (`milliDiv < 50`).
2. **Stage 1 — Fast Atlas AVI Pre-Screen (`prescreen`)**: Parallel tiled `atlas.query_interval` scan across candidate TE copies with chunked Parquet checkpointing.
3. **Stage 2 — Tissue-Agnostic 1 Mb Causal Perturbation (`perturb-two-pass`)**: Two-pass ($K=1$ triage $\rightarrow$ $K=3$ replicate confirmation) exact Altschul–Erickson dinucleotide-shuffled MNV perturbations on **AlphaGenome v1** across all 12 differential scorers and all 714 biosamples, calibrated empirically against matched non-cCRE negative controls.
4. **Aggregation & Subfamily Enrichment (`aggregate`)**: Separates results across **8 regulatory functionalities** (`gene_expression`, `tss_promoter`, `chromatin_accessibility`, `tf_binding`, `histone_marks`, `chromatin_3d`, `splicing`, `polyadenylation`) and **714 tissues/biosamples** (with Yanai $\tau$ tissue specificity, directionality-aware ranking for local chromatin scorers, and Fisher's exact + BH FDR subfamily enrichment).
5. **Stage 3 — Dissection & AlphaGenome `v2` Follow-Up (`dissect`)**: WT vs. Shuffled multi-track overlays, ISM motif SeqLogos, clickable Atlas deep-links, and parallel **AlphaGenome v2** follow-up (`METHYLATION`, `SC_ATAC`, `SC_GENE_EXPRESSION`) conditioned on each hit's top discovered tissue.

## Quickstart

Requires `uv` and `ALPHAGENOME_API_KEY` in `~/.env`.

```bash
# Install dependencies & run offline tests
uv sync --extra dev
uv run pytest tests/ -v

# Probe API access & MNV length limits
uv run alpha-transpo probe-api

# Build the 4.02M-copy hg38 retrotransposon catalog (cached in data/)
uv run alpha-transpo build-catalog

# Run the calibrated 36-copy pilot
uv run alpha-transpo select-pilot
uv run alpha-transpo prescreen
uv run alpha-transpo perturb --seeds 3
uv run alpha-transpo aggregate --seeds 3
uv run alpha-transpo dissect --top-n 6
```

## Included Reports & Summary Outputs

- **36-copy calibrated pilot**: [results/pilot/pilot_report.md](results/pilot/pilot_report.md)
- **3,000-copy balanced Tier 5a novel discovery screen (446 subfamilies)**: [results/tier5a/tier5a_discovery_report.md](results/tier5a/tier5a_discovery_report.md)
  - Ranked discoveries: `results/tier5a/by_te_summary.tsv`
  - Separated by functionality: `results/tier5a/by_functionality.tsv`
  - Tissue rollups: `results/tier5a/tissue_summary.tsv`
  - Subfamily enrichment: `results/tier5a/subfamily_enrichment.tsv`
  - AlphaGenome `v2` methylation & single-cell follow-up: `results/tier5a/stage3_v2_followup.tsv`
