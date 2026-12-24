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
uv run pytest tests/ -v          # Offline unit tests
uv run alpha-transpo probe-api   # Verify Atlas + v1 + MNV length limits (up to 1,500 bp)
```

---

## 2. Hybrid 3-Stage Architecture (Why `Atlas + v1 + v2`)

| Stage | Model / API | Role | Measured Speed |
|---|---|---|---|
| **Stage 0** (`build-catalog`) | Offline (UCSC `rmsk.txt.gz` + AlphaGenome GENCODE v46 GTF + ENCODE V4 cCREs) | Builds full **4,021,033-copy** canonical `hg38` retrotransposon catalog (`data/catalog/hg38_retrotransposons.parquet`) with gene proximity, genomic compartment, cCRE class, and mappability flags | ~74 s once |
| **Stage 1** (`prescreen`) | **AlphaGenome Atlas** (`atlas.query_interval`) | Fast dense precomputed SNV `AVI_SCORE` + 18 modality attributions tiled across every base of each candidate TE copy; chunked Parquet checkpointing | **~1.5–1.8 copies/s** at 4 workers *(server-side per-key ceiling; >4–6 workers throttles!)* |
| **Controls** (`build-matched-cohort`) | Offline | Adds negative controls of the **same repFamily** without cCRE overlap, frequency-matched to the discovery copies on **catalog compartment (including separate exon, UTR and promoter classes), perturbed length, gene density and TSS distance**. Controls are not chosen on Atlas scores; `--extend` tops an existing control set up cell by cell | seconds |
| **Stage 2** (`perturb --seeds 3`) | **AlphaGenome v1** (`v1.dna_client.score_variant`) | Tissue-agnostic **1 Mb dinucleotide-shuffled MNV** perturbation across **all 12 differential scorers × all 714 biosamples** in 1 call per seed. **Every copy — discovery and control — gets the same $K=3$ seeds.** (`perturb-two-pass` remains for very large candidate sets; its confirmation uses fresh seeds 1–3 and must be aggregated with `--skip-triage-seed`.) | **~0.3 copies/s** per 4-worker process at $K=3$ (client-side parsing bound; several processes can run in parallel) |
| **Aggregation** (`aggregate`) | Offline (`polars`/`scipy`) | Replicated, directionality-aware statistic per copy × functionality; **empirical rank within family × compartment × perturbed-length stratum, exploratory capped tail extrapolation and BH screening adjustment**; copies without a matched null are reported as not testable; track-level calls; exact **stratified** subfamily enrichment + BH FDR; `null_calibration.tsv` with per-stratum covariate balance | ~1–2 min per run |
| **Stage 3** (`dissect`) | **AlphaGenome v1 + v2** (`predict_variant`, `score_ism_variants`, `v2.score_variant`) | WT vs. Shuffled multi-track overlays, ISM SeqLogo motif footprints, clickable Atlas deep-links, plus **AlphaGenome v2** follow-up conditioned on each hit's top `v1` tissue (`METHYLATION`, `SC_ATAC`, `SC_GENE_EXPRESSION`) | ~1.5 min for top 8 tracks/ISM + top 35 `v2` |

### Why Hybrid `v1` + `v2`?
- **`v1.score_variant`** is multi-task and **tissue-agnostic**: 1 API call scores all **714 biosamples × 12 modalities** simultaneously.
- **`v2.score_variant`** requires a **single `condition` (1 tissue ontology CURIE) per call**, making broad 714-tissue sweeps ~100× slower—**but** `v2` adds **`METHYLATION` (per-CpG)**, **`SC_ATAC`**, and **`SC_GENE_EXPRESSION`**, which are uniquely valuable for retrotransposon epigenetic silencing/derepression and cell-type specificity.
- Therefore: **Stage 2 discovers across all tissues on `v1`**, and **Stage 3 validates top hits on `v2`** in their discovered tissue (with automatic fallback to the next top `v1` biosample if a specific `v1` CURIE isn't registered in `v2`).

### 8 Regulatory Functionalities Mapped

The functionality of a score is assigned from the **scorer**, not from `output_type`: `PolyadenylationScorer` reports `output_type == RNA_SEQ` and would otherwise be pooled with gene-expression scores.

| `functionality` | AlphaGenome `v1` Scorers | Min Effect Size | Directionality Mode |
|---|---|---:|---|
| `gene_expression` | `RNA_SEQ` (`GeneMaskLFCScorer`) | `0.10` | Bidirectional (activating & repressive) |
| `tss_promoter` | `CAGE`, `PROCAP` | `0.25` | Native `activating` (`ALT < REF`) |
| `chromatin_accessibility` | `DNASE`, `ATAC` | `0.25` | Native `activating` (`ALT < REF`) |
| `tf_binding` | `CHIP_TF` | `0.25` | Native `activating` (`ALT < REF`) |
| `histone_marks` | `CHIP_HISTONE` | `0.25` | Native `activating` (`ALT < REF`) |
| `chromatin_3d` | `CONTACT_MAPS` | `0.025` | Unsigned score (no direction) |
| `splicing` | `SPLICE_SITES`, `SPLICE_SITE_USAGE`, `SPLICE_JUNCTIONS` | `0.10` | Unsigned score (no direction) |
| `polyadenylation` | `POLYADENYLATION` (`PolyadenylationScorer`) | `0.10` | Unsigned score (no direction) |

---

## 3. Genome-Wide Screening Tiers (What Can Be Run)

Exact copy counts from the `4,021,033`-copy `hg38` catalog (`ENCODE Registry V4 cCREs`: `PLS` = 8,750; `pELS` = 101,370; `dELS` = 762,823; `CA-CTCF` = 78,637; `CA-H3K4me3` = 45,965; `CA-TF` = 20,172; `CA` = 163,860; `TF` = 87,953; `none` = 2,751,503; class assigned by priority when a copy overlaps several cCREs).

Wall-clock estimates below reflect the **measured** Atlas ceiling (**~1.5–1.8 copies/s = ~5,500–6,300 copies/h** at 4 workers with `--hotspot-min-phred 999.0`) and Stage 2 at uniform $K=3$ (**~0.3 copies/s per 4-worker process**, i.e. ~1,100 copies/h; several processes can run side by side). The Stage 2 column below still shows the older two-pass estimates and should be read as a lower bound:

| Tier | Scope | Copies | Biological Coverage & Trade-Off | Stage 1 (Atlas, 4w) | Stage 2 (Two-Pass `v1`, 4w) | Status |
|---|---|---:|---|---:|---:|---|
| **Pilot** | 26 positives and probes plus controls | **1,962 analysed** | Descriptive checks across eight functionalities | varies | varies | Complete Atlas coverage (`results/pilot/`) |
| **Tier 5a** *(1-hr run)* | Balanced across all 10 strata (446 subfamilies, incl. 450 unbiased non-cCRE + 150 young hominid TEs) | **3,000** | Fast genome-wide novel discovery across every mechanism & TE class | **28.5 min** | **9 min** (478 $\rightarrow$ 224 $K=3$) | **Done** (`results/tier5a/`) |
| **Tier 5** *(Full)* | Stratified across all 10 strata (745 subfamilies, incl. 3,500 non-cCRE + 1,000 young TEs) | **25,000** | Deep novel discovery + statistical power for subfamily enrichment (`data/tier5/tier5_cohort.parquet`, legacy checkpoints require revalidation) | ~4–4.5 h | ~45–60 min (~1,800 $\rightarrow$ 450 $K=3$) | Cohort built; ready to resume |
| **Tier 4** | Uniquely mappable `PLS` + `pELS` only | **109,027** | Exhaustive promoter & proximal-enhancer TE screen (misses `dELS`, insulators, splicing) | ~18–20 h | ~2–3 h (top 5%) | Ready via catalog filter |
| **Tier 3** | High-priority cCRE (`PLS`/`pELS`/`CA-CTCF`) + all GENCODE Exon/UTR TEs | **310,500** | Exhaustive promoters, proximal enhancers, 3D insulators, exonization, UTR/polyA (misses `dELS`) | ~2–2.5 days | ~5–6 h (top 5%) | Ready via catalog filter |
| **Tier 2** | All ENCODE cCRE + Promoter (2kb) + Exon + UTR | **1,614,826** | Broadest practical screen incl. all 753k distal enhancers (`dELS`) | ~11–12 days | ~10–12 h (top 2%) | Multi-day / quota-sensitive |
| **Tier 1** | All canonical `hg38` retrotransposons | **4,021,033** | Complete theoretical genome-wide scan incl. 2.75M non-cCRE copies | ~27–30 days | ~12–15 h (top 1%) | Requires long-running / quota planning |
| **Subfamily Deep-Dive** | *All* genome-wide copies of a specific enriched subfamily (e.g., all `LTR41B`, `LTR5_Hs`, `LTR2`, `MER41B`, `SVA_F`) | **~200–3,000** | Exhaustive locus-by-locus regulatory atlas of one TE family in 5–30 min | **2–30 min** | **5–15 min** | Ready via 1-line catalog filter |

---

## 4. Exact CLI Recipes (For Future Sessions)

### A. Build the Genome-Wide Catalog (Required Once After Fresh Clone)
```bash
uv run alpha-transpo build-catalog
```
Creates `data/catalog/hg38_retrotransposons.parquet` (4.02M rows) and `data/catalog/catalog_summary.json`.

### B. Build a fresh pilot using the revised control sampler
```bash
uv run alpha-transpo select-pilot     # positives + probes, then matched negative controls
uv run alpha-transpo prescreen --cohort data/pilot/pilot_cohort.parquet --output-dir results/pilot --cache-subdir pilot_stage1_chunks_v2 --workers 4 --hotspot-min-phred 999.0
uv run alpha-transpo perturb --cohort data/pilot/pilot_cohort.parquet --stage1-summary results/pilot/stage1_atlas_summary.parquet --cache-dir data/cache/pilot_stage2_v2 --seeds 3 --workers 4
uv run alpha-transpo aggregate --cohort data/pilot/pilot_cohort.parquet --stage1-summary results/pilot/stage1_atlas_summary.parquet --cache-dir data/cache/pilot_stage2_v2 --output-dir results/pilot --seeds 3
uv run alpha-transpo dissect --results-dir results/pilot --cache-dir data/cache/pilot_stage2_v2 --top-n 6 --top-n-v2 6 --report-name pilot_report.md
```

### C. Run Full Tier 5 (25,000 Copies) — Resumable with 500-Copy Checkpoints
```bash
# 1. Build 25,000-copy cohort (745 subfamilies across all 10 strata)
uv run alpha-transpo build-tier5 --total 25000

# 2. Stage 1 Atlas AVI (4 workers is optimal; --hotspot-min-phred 999 skips redundant track lookups)
#    Only chunks with matching configuration and cohort manifests are reused.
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

# 4. Add matched negative controls, then Stage 1 for the controls (so long controls are centred
#    on their Atlas hotspot exactly like discovery copies), then K=3 for EVERY copy.
uv run alpha-transpo build-matched-cohort \
  --discovery data/tier5/tier5_stage2_candidates.parquet \
  --output data/tier5/tier5_stage2_matched_cohort.parquet --n-controls 800
uv run alpha-transpo prescreen \
  --cohort data/tier5/tier5_stage2_matched_cohort.parquet \
  --output-dir results/tier5_stage2 --cache-subdir tier5_stage2_stage1_chunks \
  --workers 4 --hotspot-min-phred 999.0
uv run alpha-transpo perturb \
  --cohort data/tier5/tier5_stage2_matched_cohort.parquet \
  --stage1-summary results/tier5_stage2/stage1_atlas_summary.parquet \
  --cache-dir data/cache/tier5_stage2_v2 --seeds 3 --workers 4

# 5. Aggregate (descriptive ranks and BH screens) + Stage 3
uv run alpha-transpo aggregate \
  --cohort data/tier5/tier5_stage2_matched_cohort.parquet \
  --stage1-summary results/tier5_stage2/stage1_atlas_summary.parquet \
  --cache-dir data/cache/tier5_stage2_v2 \
  --output-dir results/tier5_stage2 --seeds 3

uv run alpha-transpo dissect \
  --results-dir results/tier5_stage2 \
  --cache-dir data/cache/tier5_stage2_v2 \
  --top-n 10 --top-n-v2 50 \
  --report-name tier5_discovery_report.md
```

### D. Run a Targeted Subfamily or Custom Tier (e.g., All Genome-Wide `LTR41B` or `LTR5_Hs` Copies)
Filter `data/catalog/hg38_retrotransposons.parquet` into a discovery cohort Parquet (with `pilot_group` and `pilot_label`), run `prescreen`, select candidates, then `build-matched-cohort` (check coverage per family × compartment × length stratum, with ≥ 80 controls and an empirical floor of 1/(n+1)), `perturb --seeds 3`, `aggregate`, `dissect`, and optionally `build-networks`.

---

## 5. Important Methodological Rules & Lessons Learned

1. **Optimal Concurrency**: Use **`--workers 4`** for both Stage 1 (Atlas) and Stage 2 (`v1`). Pushing Stage 1 to 10 workers triggered server throttling and *reduced* speed (`1.75 -> 1.10 copies/s`). Always use `--hotspot-min-phred 999.0` for Stage 1 screens >500 copies.
2. **Interleave Strata Before Running Long Stage 1 Jobs**: If building custom large cohorts, shuffle/interleave strata so partial checkpoints always contain a balanced cross-section of all mechanisms rather than only promoters first.
3. **Dinucleotide Shuffle > Multi-kb Deletion**: AlphaGenome's indel augmentation primarily covered 1–20 bp. We therefore use exact Altschul–Erickson **same-length dinucleotide-shuffled MNVs** (verified up to 1,500 bp; centered on Stage 1's peak hotspot for multi-kb LINE/ERV elements), never padding with `N`s.
4. **Directionality Filtering Is Essential for Local Chromatin Scorers**: Shuffling random non-cCRE DNA can occasionally create *de novo* motifs (`ALT > REF`, positive `raw_score`). `aggregate.py` automatically ranks `tss_promoter`, `chromatin_accessibility`, `tf_binding`, and `histone_marks` by native **activating** effect (`ALT < REF`, `inferred_te_effect == 'activating'`). This is a directional choice and excludes native repressive effects for these modalities.
5. **Statistical screens and support**
   - Match on repeat family and exact catalog compartment. Within each cell, bin perturbed lengths using discovery quantiles and merge adjacent bins until there are at least 80 controls where feasible. Bins require both populations and a ratio of median lengths in [0.8, 1.25]. Check `null_calibration.tsv` for residual differences in length, TSS distance, gene density, divergence and Atlas score. These are stratum-level checks.
   - The statistic is a maximum over eligible tracks. Use the same seed set for every copy. A retained track must replicate with consistent sign. Undetected seeds contribute zero. Splicing combines scorers with different scales, so the largest-scale scorer can dominate.
   - For n controls, the upper-tail rank is (1 + number of controls at least as large)/(n+1). The exploratory Pareto model extrapolates only above the largest control, with floor 1/(20n) when supported. Each BH family includes all testable discovery copy × functionality comparisons in a run. Subthreshold effects receive adjustment input one. Raw ranks remain available. The two screens are separate. A called track must reach the smallest called discovery statistic in the same stratum and functionality.
   - **Interpretation** — Ordinary controls lack cCRE overlap. Discovery selection can use Atlas predictions from the same model, and nearby copies and modalities may be dependent. Neither BH column establishes discovery FDR in these cohorts. The leave-one-out control rate checks rank calculations. It cannot predict how many selected calls are false. A second perturbation or a follow-up model score does not supply independent validation.
   - `group_level_tests.tsv` compares selected groups against controls in participating strata using two-sided stratified rank tests. BH spans all reported subsets and functionalities within the run. Subsets need 10 discoveries. Strict exceedance expectations condition on the observed ties under within-stratum label permutations. The chromosome omission range measures sensitivity of the win probability to any one chromosome. It is not a confidence interval.
   - `atlas_sensitivity.tsv` compares non-cCRE copies against other chromosomes, matching family, compartment and perturbed length within a factor of 1.25. It also reports ranks after requiring maximum AVI within two Phred units. Each reference needs 80 controls. The high-AVI indicator uses the 90th percentile of the first reference. These diagnostics measure overlap and sensitivity. They cannot reconstruct selection on individual functionality maxima.
   - Subfamily enrichment uses empirical screen matches and an exact stratified test conditional on cCRE class and null stratum. Network TF enrichment uses the same strata and testable background, including exploratory edges. Evidence labels are preserved in edge tables. Network associations are exploratory.
   - `empirical_z_score` is a ranking aid scaled by the larger of the robust control scale and half the magnitude threshold. Tissue breadth and tau use the run-wide retained biosample panel (`n_tissues_in_run`). The cache keeps scores of magnitude at least 0.05 (0.015 for 3D) and the top 25 per scorer. `has_cached_scores` distinguishes a missing scorer result from retained values. Assay coverage for each locus cannot be reconstructed from these compact caches.
   - The pilot includes handpicked positive examples and sampled controls. Two-pass screens also have selection effects, even when confirmation uses fresh seeds.
6. **Short-Read Mappability Caveat**: Young, near-identical subfamilies (`AluY`, `L1HS`, `L1PA2/3`, `SVA`, `LTR5_Hs`, `HERVK` with `milliDiv < 50`) are flagged with `low_mappability_risk = True` (a divergence/subfamily proxy, not a mappability track; `SVA_E`, `SVA_F` and `L1HS` are always flagged). While ENCODE training tracks can underpredict signal *inside* young repeats, Tier 5a showed AlphaGenome still captures strong signals in `LTR5_Hs`, `AluY`, and `SVA_F`—especially via downstream uniquely-mappable host-gene `RNA_SEQ` and `v2` `SC_GENE_EXPRESSION`.
7. **Polyadenylation Is Scored Separately**: `PolyadenylationScorer` (distal/proximal cleavage-site ratios near annotated PAS) reports `output_type == RNA_SEQ`. Stage 2 caches written before schema v2 did not store the scorer, so its scores were silently pooled into `gene_expression` and `polyadenylation` was always 0; those caches cannot be re-aggregated and are ignored by `perturb`.
8. **Catalog Conventions**: nearest-TSS distance and gene density use the **Ensembl-canonical (MANE Select) transcript TSS** of protein-coding genes; a copy overlapping several cCRE classes gets the highest-priority class (`PLS > pELS > dELS > CA-H3K4me3 > CA-CTCF > CA-TF > TF > CA`); the AlphaGenome GTF feather is 0-based half-open.
9. **Stage 1 Selection Is Length-Stratified (new selections only)**: `max_avi_phred` is a maximum over ~3 × length SNVs, so longer copies score higher by chance. `select_stage2_candidates_from_stage1` now ranks on the percentile of `max_avi_phred` among copies of similar length. The candidate sets analysed in this repo were selected earlier on the raw value and were not re-selected, so they favour longer copies.
10. **Stage 3 `v2` Follow-Up Is Exploratory**: one shuffle seed, no controls, and a max over very different feature counts per output type — it is context for a hit, not a statistical validation.

---

## 6. Revised results after Atlas recovery

The reruns retain the original discovery sets and reanalyse verified Stage 2 caches with three seeds. Controls originally sampled using broader context categories are repartitioned under the new rules. A fresh control draw will produce a different cohort. The group column counts upward shifts with nominal BH q ≤ 0.05 among the eight all-discovery contrasts.

| Run | Testable / discovery | Analysed controls | Empirical screen copies | Exploratory copies (tests) | Group shifts | v2 returned / requested |
|---|---:|---:|---:|---:|---:|---:|
| [Pilot](results/pilot/pilot_report.md) | 9 / 26 | 1,936 | 0 | 1 (1) | Insufficient copies | 6 / 6 |
| [Tier 5a](results/tier5a/tier5a_discovery_report.md) | 77 / 410 | 1,807 | 0 | 23 (50) | 8 / 8 | 40 / 40 |
| [SVA](results/sva_genomewide/sva_genomewide_report.md) | 0 / 504 | 877 | — | — | No supported strata | — |
| [Alu](results/alu_genomewide/alu_genomewide_report.md) | 1,338 / 1,338 | 3,665 | 0 | 292 (567) | 8 / 8 | 40 / 40 |
| [LINE-1](results/line1_genomewide/line1_genomewide_report.md) | 1,424 / 1,424 | 3,631 | 0 | 511 (1,053) | 8 / 8 | 40 / 40 |


**Coverage limits.** Only 78 of 700 non-cCRE Alu discoveries and 3 of 637 non-cCRE LINE-1 discoveries have 80 other-chromosome controls after also matching maximum AVI. No other run has supported discoveries under this diagnostic. The observed group shifts describe the selected samples. Independent validation remains necessary.

**Recovery.** Atlas returned all 672 missing distinct loci, covering 436 pilot and 239 Tier 5a records with three IDs shared. All 1,962 pilot and 2,217 Tier 5a copies have a unique summary and eight functionality records. Stage 2 now includes the 92 pilot and 11 Tier 5a long controls rescored with three seeds at the verified hotspot windows. A separate LINE-1 control contained ambiguous reference bases and remains excluded (see `results/line1_genomewide/pending_recovery.tsv`).

**Follow-up coverage.** Stage 3 draws only from testable discoveries. See `stage3_coverage.tsv` for the requested loci, returned status and evidence labels and `stage3_v2_followup.tsv` for scores. An illustrative example did not pass either screen. SVA lacks a supported reference stratum and has no revised follow-up.

**Reproduction.** Run `uv run python audit/verify_reruns.py` with the local caches and Parquet outputs present. To repeat aggregation use each run's `analysis_cohort.parquet` where present, otherwise the original matched cohort. Use `dissect --top-n 0 --top-n-v2 0` for offline reports in a scratch directory. The live settings were 6 and 6 for pilot, 8 and 40 for Tier 5a, Alu and LINE-1. The default checks require complete Stage 1 coverage. Preserve the same `--max-window-bp` across perturbation and aggregation. A missing, duplicate or incomplete checkpoint must be repaired or explicitly excluded before analysis. The old audit in `audit/statistical_review.md` describes the pre-revision snapshot.
