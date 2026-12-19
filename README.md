# alpha-transpo

Hybrid **AlphaGenome** (`Atlas AVI` + `v1` 714-biosample sweep + `v2` CpG methylation & single-cell follow-up) pipeline for discovering and mechanistically dissecting gene-regulatory human (`hg38`) retrotransposons (`LINE`, `SINE`, `LTR`, `Retroposon`) across all 8 regulatory functionalities, tissue-agnostically with outputs separated by **tissue × functionality**.

> **Research Use Only**: Uses Google DeepMind's AlphaGenome API (`https://deepmind.google.com/science/alphagenome/`). All outputs reflect predicted molecular/regulatory effects only and are strictly for non-clinical research.

---

## 1. Prerequisites & Environment

- **Package manager**: [`uv`](https://docs.astral.sh/uv/) (always run commands with `uv run ...`, never bare `python`/`python3`).
- **SDK version**: `alphagenome>=0.9.0` (tested on `alphagenome==2.1.0`, which exposes `alphagenome.models.v1`, `alphagenome.models.v2`, and `alphagenome.atlas.atlas`).
- **API key**: Store `ALPHAGENOME_API_KEY=<your_key>` in `~/.env` (loaded automatically by `python-dotenv`; never commit `.env`).
- **Optional local GTF**: Set `ALPHAGENOME_GTF_PATH=/path/to/gencode.v46.annotation.gtf.gz.feather` in `~/.env` to skip downloading the 318 MB GENCODE v46 feather file.

```bash
uv sync --extra dev
uv run pytest tests/ -v          # Offline unit tests (8 tests)
uv run alpha-transpo probe-api   # Verify Atlas + v1 + MNV length limits (up to 1,500 bp)
```

---

## 2. Hybrid 3-Stage Architecture (Why `Atlas + v1 + v2`)

| Stage | Model / API | Role | Measured Speed |
|---|---|---|---|
| **Stage 0** (`build-catalog`) | Offline (UCSC `rmsk.txt.gz` + AlphaGenome GENCODE v46 GTF + ENCODE V4 cCREs) | Builds full **4,021,033-copy** canonical `hg38` retrotransposon catalog (`data/catalog/hg38_retrotransposons.parquet`) with gene proximity, genomic compartment, cCRE class, and mappability flags | ~74 s once |
| **Stage 1** (`prescreen`) | **AlphaGenome Atlas** (`atlas.query_interval`) | Fast dense precomputed SNV `AVI_SCORE` + 18 modality attributions tiled across every base of each candidate TE copy; chunked Parquet checkpointing | **~1.5–1.8 copies/s** at 4 workers *(server-side per-key ceiling; >4–6 workers throttles!)* |
| **Stage 2** (`perturb-two-pass`) | **AlphaGenome v1** (`v1.dna_client.score_variant`) | Tissue-agnostic **1 Mb dinucleotide-shuffled MNV** perturbation across **all 12 differential scorers × all 714 biosamples** in 1 call per seed. Two-pass: $K=1$ triage $\rightarrow$ $K=3$ replicate confirmation on top diverse hits + matched negative controls | **~1.3–1.6 copies/s** ($K=1$, 4w); **~1.0 copy/s** ($K=3$, 4w) |
| **Aggregation** (`aggregate`) | Offline (`pandas`/`scipy`) | Directionality-aware replicate aggregation, Yanai $\tau$ tissue specificity, empirical $Z$-score calibration vs. matched non-cCRE negative controls, separated tissue × functionality tables, and Fisher + BH FDR subfamily enrichment | ~25 s for 3.15M rows |
| **Stage 3** (`dissect`) | **AlphaGenome v1 + v2** (`predict_variant`, `score_ism_variants`, `v2.score_variant`) | WT vs. Shuffled multi-track overlays, ISM SeqLogo motif footprints, clickable Atlas deep-links, plus **AlphaGenome v2** follow-up conditioned on each hit's top `v1` tissue (`METHYLATION`, `SC_ATAC`, `SC_GENE_EXPRESSION`) | ~1.5 min for top 8 tracks/ISM + top 35 `v2` |

### Why Hybrid `v1` + `v2`?
- **`v1.score_variant`** is multi-task and **tissue-agnostic**: 1 API call scores all **714 biosamples × 12 modalities** simultaneously.
- **`v2.score_variant`** requires a **single `condition` (1 tissue ontology CURIE) per call**, making broad 714-tissue sweeps ~100× slower—**but** `v2` adds **`METHYLATION` (per-CpG)**, **`SC_ATAC`**, and **`SC_GENE_EXPRESSION`**, which are uniquely valuable for retrotransposon epigenetic silencing/derepression and cell-type specificity.
- Therefore: **Stage 2 discovers across all tissues on `v1`**, and **Stage 3 validates top hits on `v2`** in their discovered tissue (with automatic fallback to the next top `v1` biosample if a specific `v1` CURIE isn't registered in `v2`).

### 8 Regulatory Functionalities Mapped

| `functionality` | AlphaGenome `v1` Scorers | Modality Min Magnitude | Directionality Mode |
|---|---|---:|---|
| `gene_expression` | `RNA_SEQ` | `0.10` | Bidirectional (activating & repressive) |
| `tss_promoter` | `CAGE`, `PROCAP` | `0.25` | Native `activating` (`ALT < REF`) |
| `chromatin_accessibility` | `DNASE`, `ATAC` | `0.25` | Native `activating` (`ALT < REF`) |
| `tf_binding` | `CHIP_TF` | `0.25` | Native `activating` (`ALT < REF`) |
| `histone_marks` | `CHIP_HISTONE` | `0.25` | Native `activating` (`ALT < REF`) |
| `chromatin_3d` | `CONTACT_MAPS` | `0.025` | Bidirectional (insulator/loop disruption) |
| `splicing` | `SPLICE_SITES`, `SPLICE_SITE_USAGE`, `SPLICE_JUNCTIONS` | `0.10` | Bidirectional |
| `polyadenylation` | `POLYADENYLATION` | `0.10` | Bidirectional |

---

## 3. Genome-Wide Screening Tiers (What Can Be Run)

Exact copy counts from the `4,021,033`-copy `hg38` catalog (`ENCODE Registry V4 cCREs`: `PLS` = 7,246; `pELS` = 100,018; `dELS` = 753,437; `CA-CTCF` = 77,042; `CA-H3K4me3` = 45,194; `CA-TF` = 20,187; `CA` = 170,942; `TF` = 95,464; `none` = 2,751,503).

Wall-clock estimates below reflect the **measured** Atlas ceiling (**~1.5–1.8 copies/s = ~5,500–6,300 copies/h** at 4 workers with `--hotspot-min-phred 999.0`) and Stage 2 two-pass speed (**~478 copies in ~9 min**):

| Tier | Scope | Copies | Biological Coverage & Trade-Off | Stage 1 (Atlas, 4w) | Stage 2 (Two-Pass `v1`, 4w) | Status |
|---|---|---:|---|---:|---:|---|
| **Pilot** | 10 literature/cCRE positives + 10 matched negatives + 16 stratified/mappability probes | **36** | Calibrates sensitivity/specificity across all 8 functionalities | ~1 min | ~4 min | **Done** (`results/pilot/`) |
| **Tier 5a** *(1-hr run)* | Balanced across all 10 strata (446 subfamilies, incl. 450 unbiased non-cCRE + 150 young hominid TEs) | **3,000** | Fast genome-wide novel discovery across every mechanism & TE class | **28.5 min** | **9 min** (478 $\rightarrow$ 224 $K=3$) | **Done** (`results/tier5a/`) |
| **Tier 5** *(Full)* | Stratified across all 10 strata (745 subfamilies, incl. 3,500 non-cCRE + 1,000 young TEs) | **25,000** | Deep novel discovery + statistical power for subfamily enrichment (`data/tier5/tier5_cohort.parquet`, 2,500 `PLS` already cached) | ~4–4.5 h | ~45–60 min (~1,800 $\rightarrow$ 450 $K=3$) | Cohort built; ready to resume |
| **Tier 4** | Uniquely mappable `PLS` + `pELS` only | **106,261** | Exhaustive promoter & proximal-enhancer TE screen (misses `dELS`, insulators, splicing) | ~18–20 h | ~2–3 h (top 5%) | Ready via catalog filter |
| **Tier 3** | High-priority cCRE (`PLS`/`pELS`/`CA-CTCF`) + all GENCODE Exon/UTR TEs | **307,097** | Exhaustive promoters, proximal enhancers, 3D insulators, exonization, UTR/polyA (misses `dELS`) | ~2–2.5 days | ~5–6 h (top 5%) | Ready via catalog filter |
| **Tier 2** | All ENCODE cCRE + Promoter (2kb) + Exon + UTR | **1,614,898** | Broadest practical screen incl. all 753k distal enhancers (`dELS`) | ~11–12 days | ~10–12 h (top 2%) | Multi-day / quota-sensitive |
| **Tier 1** | All canonical `hg38` retrotransposons | **4,021,033** | Complete theoretical genome-wide scan incl. 2.75M non-cCRE copies | ~27–30 days | ~12–15 h (top 1%) | Requires long-running / quota planning |
| **Subfamily Deep-Dive** | *All* genome-wide copies of a specific enriched subfamily (e.g., all `LTR41B`, `LTR5_Hs`, `LTR2`, `MER41B`, `SVA_F`) | **~200–3,000** | Exhaustive locus-by-locus regulatory atlas of one TE family in 5–30 min | **2–30 min** | **5–15 min** | Ready via 1-line catalog filter |

---

## 4. Exact CLI Recipes (For Future Sessions)

### A. Build the Genome-Wide Catalog (Required Once After Fresh Clone)
```bash
uv run alpha-transpo build-catalog
```
Creates `data/catalog/hg38_retrotransposons.parquet` (4.02M rows) and `data/catalog/catalog_summary.json`.

### B. Re-Run or Reproduce the 36-Copy Pilot
```bash
uv run alpha-transpo select-pilot
uv run alpha-transpo prescreen --cohort data/pilot/pilot_cohort.parquet --output-dir results/pilot --cache-subdir pilot_stage1_chunks --workers 4 --hotspot-min-phred 15.0
uv run alpha-transpo perturb --cohort data/pilot/pilot_cohort.parquet --stage1-summary results/pilot/stage1_atlas_summary.parquet --cache-dir data/cache/stage2_perturb --seeds 3 --workers 4
uv run alpha-transpo aggregate --cohort data/pilot/pilot_cohort.parquet --stage1-summary results/pilot/stage1_atlas_summary.parquet --cache-dir data/cache/stage2_perturb --output-dir results/pilot --seeds 3
uv run alpha-transpo dissect --results-dir results/pilot --cache-dir data/cache/stage2_perturb --top-n 6 --top-n-v2 6 --report-name pilot_report.md
```

### C. Run Full Tier 5 (25,000 Copies) — Resumable with 500-Copy Checkpoints
```bash
# 1. Build 25,000-copy cohort (745 subfamilies across all 10 strata)
uv run alpha-transpo build-tier5 --total 25000

# 2. Stage 1 Atlas AVI (4 workers is optimal; --hotspot-min-phred 999 skips redundant track lookups)
#    Tip: 2,500 PLS copies are already checkpointed in data/cache/tier5_stage1_chunks/ locally.
uv run alpha-transpo prescreen \
  --cohort data/tier5/tier5_cohort.parquet \
  --output-dir results/tier5 \
  --cache-subdir tier5_stage1_chunks \
  --workers 4 --chunk-size 500 --hotspot-min-phred 999.0

# 3. Select ~1,500-1,800 diverse Stage 2 candidates across all 8 functionalities + non-cCRE + 100 neg controls
uv run alpha-transpo select-tier5-stage2 \
  --cohort data/tier5/tier5_cohort.parquet \
  --stage1-summary results/tier5/stage1_atlas_summary.parquet \
  --stage1-func results/tier5/stage1_atlas_by_functionality.parquet \
  --output data/tier5/tier5_stage2_candidates.parquet \
  --top-overall 400 --top-per-func 160 --top-non-ccre 250 --n-neg 100

# 4. Stage 2 two-pass 1 Mb perturbations (K=1 triage -> K=3 confirmation on top hits + neg controls)
uv run alpha-transpo perturb-two-pass \
  --cohort data/tier5/tier5_stage2_candidates.parquet \
  --stage1-summary results/tier5/stage1_atlas_summary.parquet \
  --cache-dir data/cache/tier5_stage2 \
  --confirm-cohort data/tier5/tier5_stage2_confirmed.parquet \
  --workers 4 --confirm-top-n 400 --max-window-bp 1500

# 5. Aggregate + subfamily enrichment + Stage 3 (tracks, ISM, AlphaGenome v2 on top 50 hits)
uv run alpha-transpo aggregate \
  --cohort data/tier5/tier5_stage2_candidates.parquet \
  --stage1-summary results/tier5/stage1_atlas_summary.parquet \
  --cache-dir data/cache/tier5_stage2 \
  --output-dir results/tier5 --seeds 3 --min-seeds 1

uv run alpha-transpo dissect \
  --results-dir results/tier5 \
  --cache-dir data/cache/tier5_stage2 \
  --top-n 10 --top-n-v2 50 \
  --report-name tier5_discovery_report.md
```

### D. Run a Targeted Subfamily or Custom Tier (e.g., All Genome-Wide `LTR41B` or `LTR5_Hs` Copies)
Filter `data/catalog/hg38_retrotransposons.parquet` into a custom cohort Parquet (include `pilot_group` with ~50–100 `negative_control` rows for empirical calibration and `pilot_label`), then pass `--cohort <custom.parquet>` to `prescreen`, `perturb-two-pass`, `aggregate`, and `dissect`.

---

## 5. Important Methodological Rules & Lessons Learned

1. **Optimal Concurrency**: Use **`--workers 4`** for both Stage 1 (Atlas) and Stage 2 (`v1`). Pushing Stage 1 to 10 workers triggered server throttling and *reduced* speed (`1.75 -> 1.10 copies/s`). Always use `--hotspot-min-phred 999.0` for Stage 1 screens >500 copies.
2. **Interleave Strata Before Running Long Stage 1 Jobs**: If building custom large cohorts, shuffle/interleave strata so partial checkpoints always contain a balanced cross-section of all mechanisms rather than only promoters first.
3. **Dinucleotide Shuffle > Multi-kb Deletion**: AlphaGenome's indel augmentation primarily covered 1–20 bp. We therefore use exact Altschul–Erickson **same-length dinucleotide-shuffled MNVs** (verified up to 1,500 bp; centered on Stage 1's peak hotspot for multi-kb LINE/ERV elements), never padding with `N`s.
4. **Directionality Filtering Is Essential for Local Chromatin Scorers**: Shuffling random non-cCRE DNA can occasionally create *de novo* motifs (`ALT > REF`, positive `raw_score`). `aggregate.py` automatically ranks `tss_promoter`, `chromatin_accessibility`, `tf_binding`, and `histone_marks` by native **activating** effect (`ALT < REF`, `inferred_te_effect == 'activating'`), cutting false positives dramatically.
5. **Empirical Null Calibration > SNV Quantiles**: Multi-base MNVs have wider raw-score distributions than single-nucleotide gnomAD variants. Always use `empirical_z_score` (calibrated against length- and compartment-matched negative controls) plus `passes_magnitude_filter`, not SNV `quantile_score` alone.
6. **Short-Read Mappability Caveat**: Young, near-identical subfamilies (`AluY`, `L1HS`, `L1PA2/3`, `SVA`, `LTR5_Hs`, `HERVK` with `milliDiv < 50`) are flagged with `low_mappability_risk = True`. While ENCODE training tracks can underpredict signal *inside* young repeats, Tier 5a showed AlphaGenome still captures strong signals in `LTR5_Hs`, `AluY`, and `SVA_F`—especially via downstream uniquely-mappable host-gene `RNA_SEQ` and `v2` `SC_GENE_EXPRESSION`.
7. **Polyadenylation Caveat**: `PolyadenylationScorer` specifically scores distal/proximal cleavage-site *ratios* within 400 bp of annotated PAS junctions and yielded 0 hits in pilot/Tier 5a; UTR-embedded regulatory TEs instead show strong signals in `gene_expression` (`RNA_SEQ`) and `splicing`.

---

## 6. Completed Runs & Key Results Already Included in This Repo

- **Pilot (36 copies)**: [results/pilot/pilot_report.md](results/pilot/pilot_report.md)
  - Cleanly recovered known controls (`LTR79 -> COX7B2` testis $Z=54.25$, Chuong et al. `MER41E -> AIM2` T cells $Z=21.33$, `LTR12C -> CCDC13-AS2` testis $Z=16.55$) with `0/10` negative-control hits in `gene_expression`.
- **Tier 5a (3,000 balanced copies, 446 subfamilies, ~39 min)**: [results/tier5a/tier5a_discovery_report.md](results/tier5a/tier5a_discovery_report.md)
  - **350 / 410** Stage 2 discovery candidates hit $\ge 1$ functionality ($Z \ge 2.0$), **259** multi-modal (`0.0%` empirical FPR in `chromatin_3d`, `1.5%` in `gene_expression`, `2.9%` in `splicing`).
  - Standout findings: **`LTR41B`** 3D chromatin (`8.54×`, $p=0.0015$) & **`CTCF`** (`4.02×`, $p=0.015$; ISM recovered canonical `CCCTCTGCTG` CTCF core motif); **`LTR2`** K562 promoter (`Z=151.15`, `v2` `SC_GENE_EXPRESSION = -9.35` + `+1.75` flanking CpG hypermethylation upon shuffling); **`LTR5_Hs`** multi-modal enrichment (`H3K27ac`/TSS/accessibility); novel tissue-specific **`dELS`** enhancers ($\tau = 0.71\text{–}0.81$); and high-confidence **non-cCRE** discoveries (`L1MA1 -> POLR1G`, `L1MB3`, `AluSx1 -> TMEM231`, `AluSq2 -> PCNX4`, `SVA_F`).
  - Compact summary tables in `results/tier5a/`: `by_te_summary.tsv`, `by_functionality.tsv`, `tissue_summary.tsv`, `functionality_summary.tsv`, `subfamily_enrichment.tsv`, `stage3_v2_followup.tsv`, plus plots in `results/tier5a/figures/`. *(Full 1.37M-row `by_tissue_and_functionality.parquet` and `data/` are excluded via `.gitignore` and reproducible via `aggregate` / CLI.)*
