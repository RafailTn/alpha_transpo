# AlphaGenome Human Retrotransposon Regulatory Screen — Pilot Report

> **Research Use Only**: Generated with AlphaGenome (non-clinical research tool; terms at https://deepmind.google.com/science/alphagenome/). All findings reflect predicted molecular/regulatory effects.

## 1. Genome-Wide `hg38` Catalog Summary

- **Total canonical hg38 retrotransposon copies**: `4,021,033`
- **ENCODE cCRE-overlapping copies**: `1,269,530`
- **Young copies flagged for short-read mappability risk (divergence/subfamily proxy, not a mappability track)**: `44,520`
- **By TE class**: `{'LINE': 1516226, 'SINE': 1779233, 'Retroposon': 5397, 'LTR': 720177}`
- **By genomic compartment**: `{'intergenic_distal_500kb': 1006369, 'promoter_2kb': 433644, 'gene_desert': 350763, 'intergenic_proximal_50kb': 643103, 'exon_overlap': 98374, 'intronic': 1443348, 'utr_overlap': 45432}`

## 2. Cohort & Calibration Across All 8 Functionalities

- **Copies analysed**: `1962` (`26` discovery, `1936` matched negative controls), all with exactly `K=3` shuffle seeds
- **Reference coverage** — 9 / 26 discoveries and 716 / 1936 controls. The BH family contains 72 copy × functionality comparisons.

- **Empirical screen at q ≤ 0.05** — 0 discovery copies. The empirical floor in a stratum with n controls is 1/(n+1).
- **Exploratory tail screen at q ≤ 0.05** — Copies flagged: 1. Tests flagged: 1. 5 tests strictly exceed every matched control.
- **Leave-one-out diagnostic** — 0 empirical and 0 tail-screen control copies. Tail call rate per test is 0.000%. This cannot estimate the false discovery fraction among selected copies.

**Interpretation.** These are model screens. Discovery selection can use the same model and cCRE enrichment. The controls lack cCRE overlap. Neither BH column establishes discovery FDR for selected loci, and the results do not estimate genome-wide prevalence. Unsupported copies have no empirical comparison.

### Methods

Each statistic is the largest eligible absolute mean over tracks. A retained track must replicate with consistent sign. Missing seed rows count as zero. Promoter, accessibility, TF and histone effects require a negative shuffled-minus-reference score. Splicing, 3D and polyadenylation use unsigned magnitudes.

Reference strata use repeat family, catalog compartment and perturbed length. At least 80 controls and a median length ratio within a factor of 1.25 are required. The magnitude filter assigns p = 1 before BH while the raw empirical ranks remain available. Exploratory extrapolation uses a pooled-shape Pareto tail beyond the largest control where supported, bounded below by 1/(20n).

Tissue counts use sign-consistent retained scores, including top-25 rows below the storage threshold. The run-wide biosample panel is a descriptive denominator. A missing cached score cannot establish absence of activity.

### Selection sensitivity

0 of 6 non-cCRE discoveries with Atlas data have at least 80 comparable controls on other chromosomes.
The separate `atlas_sensitivity.tsv` compares non-cCRE copies within family and compartment, length within a factor of 1.25 and maximum AVI within two Phred units. It excludes the focal chromosome. This diagnostic cannot reproduce selection on individual functionality maxima.

### Group contrasts

Two-sided stratified rank comparisons describe selection-associated shifts. The win probability counts ties as half. The chromosome range omits each chromosome in turn and is a sensitivity diagnostic. Strict maximum expectations use within-stratum label permutations with ties.

_No subset has 10 testable discoveries._

### Ranked testable copies

| Rank | Label | Group | TE Subfamily | Class | Compartment | Top Functionality | Top Signed Δ | Rank score | Empirical q | Tail-model q (exploratory) | Top Tissue | Top Target / Gene | Stage 1 AVI Phred | Atlas Link |
|---:|---|---|---|---|---|---|---:|---:|---:|---:|---|---|---:|---|
| 1 | `pos_MER41_AIM2` | positive_control | `MER41E` | LTR | promoter_2kb | `tss_promoter` | `-7.821` | `22.16` | `0.126` | `0.0254` | K562 | `` | 23.6 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr1:159077332:A%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 2 | `disc_LINE_ccre_01` | discovery_candidate | `L1MC5a` | LINE | intronic | `tf_binding` | `-4.258` | `9.67` | `0.126` | `0.0545` | HEK293 | `CTCF` | 19.4 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr7:35676417:C%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 3 | `pos_MER41_APOL1` | positive_control | `MER41G` | LTR | intronic | `tss_promoter` | `-2.529` | `7.64` | `0.126` | `0.126` | K562 | `` | 22.8 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr22:36258584:C%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 4 | `disc_LINE_ccre_02` | discovery_candidate | `L1PA16` | LINE | intronic | `splicing` | `+1.693` | `32.91` | `0.126` | `0.126` | nasal cavity respiratory epithelium epithelial cell of viscerocranial mucosa | `CRYBG1` | 20.6 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr6:106551115:T%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 5 | `pos_LTR10_dELS_enhancer` | positive_control | `LTR10C` | LTR | intronic | `splicing` | `+1.852` | `18.41` | `0.217` | `0.217` | heart | `REV1` | 19.5 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr2:99470621:T%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 6 | `disc_SINE_ccre_02` | discovery_candidate | `AluSz` | SINE | intronic | `tss_promoter` | `-0.957` | `7.66` | `0.231` | `0.231` | fungiform papilla | `` | 19.5 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr19:4924855:T%3EA&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 7 | `disc_intronic_splicing_cand_02` | discovery_candidate | `AluSx` | SINE | intronic | `tf_binding` | `-1.506` | `1.59` | `0.316` | `0.316` | HepG2 | `ZNF687` | 15.9 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr10:24514911:G%3EA&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 8 | `young_lowmap_AluY` | young_mappability_probe | `AluYa5` | SINE | intergenic_proximal_50kb | `histone_marks` | `-0.346` | `0.36` | `0.845` | `0.845` | cerebellum | `H3K4me3` | 6.4 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chrX:30599775:T%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 9 | `disc_SINE_ccre_01` | discovery_candidate | `AluSx4` | SINE | intronic | `polyadenylation` | `+0.011` | `0.04` | `1` | `1` | ascending aorta | `CDH1` | 10.6 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr16:68778059:T%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |

### Functionality Breakdown by Cohort Group (`negative_control` rows: controls called when tested against the other controls; `tau` is descriptive only)

| functionality           | pilot_group             |   n_tes |   n_testable |   n_passes_mag |   n_empirical_hits |   n_tail_model_hits |   n_exceed_all_controls |   median_abs_raw |   max_abs_raw |   median_tau |   empirical_p_cutoff |   tail_model_p_cutoff |   hit_rate |
|:------------------------|:------------------------|--------:|-------------:|---------------:|-------------------:|--------------------:|------------------------:|-----------------:|--------------:|-------------:|---------------------:|----------------------:|-----------:|
| chromatin_3d            | discovery_candidate     |      13 |            5 |              4 |                  0 |                   0 |                       0 |       0.00853693 |     0.0438631 |      0.3891  |                    0 |           0.000352113 |          0 |
| chromatin_3d            | negative_control        |    1936 |          716 |            171 |                  0 |                   0 |                       6 |       0.00697347 |     0.169896  |      0.38815 |                    0 |           0.000352113 |          0 |
| chromatin_3d            | positive_control        |      10 |            3 |              1 |                  0 |                   0 |                       0 |       0.0157775  |     0.0275023 |      0.4494  |                    0 |           0.000352113 |          0 |
| chromatin_3d            | young_mappability_probe |       3 |            1 |              1 |                  0 |                   0 |                       0 |       0.0201761  |     0.0361256 |      0.4659  |                    0 |           0.000352113 |          0 |
| chromatin_accessibility | discovery_candidate     |      13 |            5 |              8 |                  0 |                   0 |                       0 |       1.18181    |     3.58102   |      0.9004  |                    0 |           0.000352113 |          0 |
| chromatin_accessibility | negative_control        |    1936 |          716 |           1112 |                  0 |                   0 |                       6 |       0.333675   |     5.16064   |      0.9625  |                    0 |           0.000352113 |          0 |
| chromatin_accessibility | positive_control        |      10 |            3 |              8 |                  0 |                   0 |                       1 |       2.21051    |     4.27134   |      0.9015  |                    0 |           0.000352113 |          0 |
| chromatin_accessibility | young_mappability_probe |       3 |            1 |              1 |                  0 |                   0 |                       0 |       0.0653189  |     1.84721   |      0.98715 |                    0 |           0.000352113 |          0 |
| gene_expression         | discovery_candidate     |      13 |            5 |              4 |                  0 |                   0 |                       0 |       0.0241834  |     1.39986   |      0.9808  |                    0 |           0.000352113 |          0 |
| gene_expression         | negative_control        |    1936 |          716 |            459 |                  0 |                   0 |                       6 |       0.0280307  |     4.40835   |      0.9709  |                    0 |           0.000352113 |          0 |
| gene_expression         | positive_control        |      10 |            3 |              8 |                  0 |                   0 |                       0 |       0.264292   |     1.90115   |      0.89045 |                    0 |           0.000352113 |          0 |
| gene_expression         | young_mappability_probe |       3 |            1 |              1 |                  0 |                   0 |                       0 |       0.0677477  |     0.278314  |      0.9416  |                    0 |           0.000352113 |          0 |
| histone_marks           | discovery_candidate     |      13 |            5 |             11 |                  0 |                   0 |                       0 |       0.943937   |     4.09855   |      0.9029  |                    0 |           0.000352113 |          0 |
| histone_marks           | negative_control        |    1936 |          716 |           1316 |                  0 |                   0 |                       6 |       0.408221   |     4.43697   |      0.9377  |                    0 |           0.000352113 |          0 |
| histone_marks           | positive_control        |      10 |            3 |             10 |                  0 |                   0 |                       1 |       1.95255    |     3.77661   |      0.81835 |                    0 |           0.000352113 |          0 |
| histone_marks           | young_mappability_probe |       3 |            1 |              2 |                  0 |                   0 |                       0 |       0.345607   |     2.34387   |      0.93895 |                    0 |           0.000352113 |          0 |
| polyadenylation         | discovery_candidate     |      13 |            5 |              2 |                  0 |                   0 |                       0 |       0.00746214 |     5.85791   |      0.96655 |                    0 |           0.000352113 |          0 |
| polyadenylation         | negative_control        |    1936 |          716 |             52 |                  0 |                   0 |                       5 |       0          |     6.87518   |      0.97065 |                    0 |           0.000352113 |          0 |
| polyadenylation         | positive_control        |      10 |            3 |              2 |                  0 |                   0 |                       0 |       0.00247477 |     0.27798   |      0.9644  |                    0 |           0.000352113 |          0 |
| polyadenylation         | young_mappability_probe |       3 |            1 |              0 |                  0 |                   0 |                       0 |       0          |     0         |    nan       |                    0 |           0.000352113 |          0 |
| splicing                | discovery_candidate     |      13 |            5 |              4 |                  0 |                   0 |                       0 |       0.0638631  |     1.82552   |      0.8164  |                    0 |           0.000352113 |          0 |
| splicing                | negative_control        |    1936 |          716 |            466 |                  0 |                   0 |                       5 |       0          |     6.74219   |      0.9238  |                    0 |           0.000352113 |          0 |
| splicing                | positive_control        |      10 |            3 |              9 |                  0 |                   0 |                       0 |       0.794351   |     1.85189   |      0.5678  |                    0 |           0.000352113 |          0 |
| splicing                | young_mappability_probe |       3 |            1 |              1 |                  0 |                   0 |                       0 |       0          |     0.220296  |      0.9058  |                    0 |           0.000352113 |          0 |
| tf_binding              | discovery_candidate     |      13 |            5 |             13 |                  0 |                   0 |                       1 |       0.884626   |     4.25809   |      0.9585  |                    0 |           0.000352113 |          0 |
| tf_binding              | negative_control        |    1936 |          716 |           1537 |                  0 |                   0 |                       6 |       0.560347   |     4.87995   |      0.9721  |                    0 |           0.000352113 |          0 |
| tf_binding              | positive_control        |      10 |            3 |             10 |                  0 |                   0 |                       1 |       1.42668    |     4.25458   |      0.93345 |                    0 |           0.000352113 |          0 |
| tf_binding              | young_mappability_probe |       3 |            1 |              2 |                  0 |                   0 |                       0 |       0.516205   |     0.730004  |      0.98035 |                    0 |           0.000352113 |          0 |
| tss_promoter            | discovery_candidate     |      13 |            5 |              8 |                  0 |                   0 |                       0 |       0.296915   |     3.26217   |      0.9795  |                    0 |           0.000352113 |          0 |
| tss_promoter            | negative_control        |    1936 |          716 |            746 |                  0 |                   0 |                       6 |       0.151438   |     8.58325   |      0.9751  |                    0 |           0.000352113 |          0 |
| tss_promoter            | positive_control        |      10 |            3 |              6 |                  0 |                   1 |                       1 |       1.99785    |     7.82069   |      0.92685 |                    0 |           0.000352113 |          0 |
| tss_promoter            | young_mappability_probe |       3 |            1 |              1 |                  0 |                   0 |                       0 |       0          |     3.24609   |      0.9936  |                    0 |           0.000352113 |          0 |

### Tissue × Functionality Combinations Among Called Copies (empirical and tail screens)

| biosample_name   | ontology_curie   | biosample_type   | functionality   |   n_candidate_tes |   mean_abs_raw |   max_abs_raw |   max_empirical_z |
|:-----------------|:-----------------|:-----------------|:----------------|------------------:|---------------:|--------------:|------------------:|
| K562             | EFO:0002067      | cell_line        | tss_promoter    |                 1 |        7.82069 |       7.82069 |           22.1586 |

### Retrotransposon Subfamily Enrichment (exact test stratified by cCRE class x null stratum, BH FDR over all tested subfamilies)

_No eligible subfamily tests._

## 3. Visualizations

- Calibration across functionalities: `pilot_calibration_by_functionality.png`
- `te_x_functionality_heatmap.png`
- `stage1_atlas_vs_stage2_perturb.png`
- TE × Tissue heatmap (`gene_expression`): `te_x_tissue_gene_expression.png`
- TE × Tissue heatmap (`chromatin_accessibility`): `te_x_tissue_chromatin_accessibility.png`
- TE × Tissue heatmap (`tss_promoter`): `te_x_tissue_tss_promoter.png`
- TE × Tissue heatmap (`tf_binding`): `te_x_tissue_tf_binding.png`
- TE × Tissue heatmap (`splicing`): `te_x_tissue_splicing.png`

## 4. Deep Mechanistic Dissections (Top-Ranked Copies; Called Copies First)

### `pos_MER41_AIM2` (`chr1:159077079-159077518:-:MER41E`)
- **Evidence**: exploratory tail-model candidate (tss_promoter) | empirical q = `0.126` | tail-model q = `0.0254`
- **Top functionality**: `tss_promoter` | **Plotted biosample**: `K562` (`EFO:0002067`)
- **ISM readout**: `CAGE` track `hCAGE EFO:0002067` (plotted biosample)
- **ISM peak 15-bp sequence** (centered at 1-based `159077326`): `GGGCAATTCCCGGAA`
- Track overlay: `dissect_pos_MER41_AIM2_tracks.png`
- ISM SeqLogo: `dissect_pos_MER41_AIM2_ism.png`

### `disc_LINE_ccre_01` (`chr7:35676384-35677409:-:L1MC5a`)
- **Evidence**: NOT called - shown for illustration only | empirical q = `0.126` | tail-model q = `0.0545`
- **Top functionality**: `tf_binding` | **Plotted biosample**: `HEK293` (`EFO:0001182`)
- **ISM readout**: `DNASE` track `EFO:0005904 DNase-seq` (plotted biosample has no track for this output; strongest track across all biosamples used)
- **ISM peak 15-bp sequence** (centered at 1-based `35676411`): `ACCAGTAGGAGTCCC`
- Track overlay: `dissect_disc_LINE_ccre_01_tracks.png`
- ISM SeqLogo: `dissect_disc_LINE_ccre_01_ism.png`

### `pos_MER41_APOL1` (`chr22:36258502-36259070:-:MER41G`)
- **Evidence**: NOT called - shown for illustration only | empirical q = `0.126` | tail-model q = `0.126`
- **Top functionality**: `tss_promoter` | **Plotted biosample**: `K562` (`EFO:0002067`)
- **ISM readout**: `CAGE` track `hCAGE EFO:0002067` (plotted biosample)
- **ISM peak 15-bp sequence** (centered at 1-based `36258567`): `TTGATGCTGAAGAGA`
- Track overlay: `dissect_pos_MER41_APOL1_tracks.png`
- ISM SeqLogo: `dissect_pos_MER41_APOL1_ism.png`

### `disc_LINE_ccre_02` (`chr6:106550984-106551672:-:L1PA16`)
- **Evidence**: NOT called - shown for illustration only | empirical q = `0.126` | tail-model q = `0.126`
- **Top functionality**: `splicing` | **Plotted biosample**: `nasal cavity respiratory epithelium epithelial cell of viscerocranial mucosa` (`CL:2000094`)
- **ISM readout**: `SPLICE_SITES` track `donor` (plotted biosample has no track for this output; strongest track across all biosamples used)
- **ISM peak 15-bp sequence** (centered at 1-based `106551114`): `ACAGGTAGTTTTTCA`
- Track overlay: `dissect_disc_LINE_ccre_02_tracks.png`
- ISM SeqLogo: `dissect_disc_LINE_ccre_02_ism.png`

### `pos_LTR10_dELS_enhancer` (`chr2:99470361-99470953:+:LTR10C`)
- **Evidence**: NOT called - shown for illustration only | empirical q = `0.217` | tail-model q = `0.217`
- **Top functionality**: `splicing` | **Plotted biosample**: `heart` (`UBERON:0000948`)
- **ISM readout**: `SPLICE_SITES` track `donor` (plotted biosample has no track for this output; strongest track across all biosamples used)
- **ISM peak 15-bp sequence** (centered at 1-based `99470622`): `AGGTGTTTTTACCTT`
- Track overlay: `dissect_pos_LTR10_dELS_enhancer_tracks.png`
- ISM SeqLogo: `dissect_pos_LTR10_dELS_enhancer_ism.png`

### `disc_SINE_ccre_02` (`chr19:4924826-4925126:-:AluSz`)
- **Evidence**: NOT called - shown for illustration only | empirical q = `0.231` | tail-model q = `0.231`
- **Top functionality**: `tss_promoter` | **Plotted biosample**: `fungiform papilla` (`UBERON:0002448`)
- **ISM readout**: `CAGE` track `hCAGE UBERON:0002448` (plotted biosample)
- **ISM peak 15-bp sequence** (centered at 1-based `4924871`): `TCGCCCAGGCTGGAA`
- Track overlay: `dissect_disc_SINE_ccre_02_tracks.png`
- ISM SeqLogo: `dissect_disc_SINE_ccre_02_ism.png`

## 4b. AlphaGenome v2 follow-up

Returned scores for 6 of 6 selected copies. See `stage3_coverage.tsv` for evidence labels and missing results. The single-seed follow-up uses the leading v1 tissue where supported or a fallback from the same functionality. Feature counts vary by output, and there are no v2 controls. These maxima are exploratory. Full results are in `stage3_v2_followup.tsv`.

| pilot_label             | repName   | evidence               | biosample_name    | condition_curie   | condition_is_top_v1_tissue   | v2_output_type     |   v2_best_raw_score |   v2_n_features_scored | v2_top_target   |
|:------------------------|:----------|:-----------------------|:------------------|:------------------|:-----------------------------|:-------------------|--------------------:|-----------------------:|:----------------|
| disc_LINE_ccre_01       | L1MC5a    | illustrative           | HEK293            | EFO:0001182       | True                         | METHYLATION        |        -0.0600352   |                     12 | CpG:35676233    |
| disc_LINE_ccre_01       | L1MC5a    | illustrative           | HEK293            | EFO:0001182       | True                         | SC_ATAC            |        -0.0610847   |                      5 |                 |
| disc_LINE_ccre_01       | L1MC5a    | illustrative           | HEK293            | EFO:0001182       | True                         | SC_GENE_EXPRESSION |         0.0095067   |                    196 | PPP1R14BP4      |
| disc_LINE_ccre_01       | L1MC5a    | illustrative           | HEK293            | EFO:0001182       | True                         | RNA_SEQ            |         0.00426102  |                    155 | PPP1R14BP4      |
| disc_LINE_ccre_01       | L1MC5a    | illustrative           | HEK293            | EFO:0001182       | True                         | CAGE               |        -0.0128369   |                      4 |                 |
| disc_LINE_ccre_01       | L1MC5a    | illustrative           | HEK293            | EFO:0001182       | True                         | ATAC               |        -0.395333    |                      2 |                 |
| disc_LINE_ccre_01       | L1MC5a    | illustrative           | HEK293            | EFO:0001182       | True                         | DNASE              |        -0.904626    |                      2 |                 |
| disc_LINE_ccre_01       | L1MC5a    | illustrative           | HEK293            | EFO:0001182       | True                         | CHIP_TF            |        -2.72189     |                    911 | CTCF            |
| disc_LINE_ccre_01       | L1MC5a    | illustrative           | HEK293            | EFO:0001182       | True                         | CHIP_HISTONE       |        -0.259575    |                     43 | H3K4ac          |
| disc_LINE_ccre_01       | L1MC5a    | illustrative           | HEK293            | EFO:0001182       | True                         | SPLICE_SITES       |         0.00527498  |                      2 | HERPUD2         |
| pos_MER41_APOL1         | MER41G    | illustrative           | K562              | EFO:0002067       | True                         | METHYLATION        |        -0.327132    |                     20 | CpG:36258487    |
| pos_MER41_APOL1         | MER41G    | illustrative           | K562              | EFO:0002067       | True                         | SC_ATAC            |        -2.49805     |                      5 |                 |
| pos_MER41_APOL1         | MER41G    | illustrative           | K562              | EFO:0002067       | True                         | SC_GENE_EXPRESSION |        -0.374089    |                    259 | APOL1           |
| pos_MER41_APOL1         | MER41G    | illustrative           | K562              | EFO:0002067       | True                         | RNA_SEQ            |        -0.323034    |                    185 | APOL1           |
| pos_MER41_APOL1         | MER41G    | illustrative           | K562              | EFO:0002067       | True                         | CAGE               |        -1.13684     |                      4 |                 |
| pos_MER41_APOL1         | MER41G    | illustrative           | K562              | EFO:0002067       | True                         | ATAC               |        -1.88605     |                      2 |                 |
| pos_MER41_APOL1         | MER41G    | illustrative           | K562              | EFO:0002067       | True                         | DNASE              |        -2.7182      |                      2 |                 |
| pos_MER41_APOL1         | MER41G    | illustrative           | K562              | EFO:0002067       | True                         | CHIP_TF            |        -2.04077     |                    911 | RBFOX2          |
| pos_MER41_APOL1         | MER41G    | illustrative           | K562              | EFO:0002067       | True                         | CHIP_HISTONE       |        -2.69883     |                     43 | H3K27ac         |
| pos_MER41_APOL1         | MER41G    | illustrative           | K562              | EFO:0002067       | True                         | SPLICE_SITES       |         0.0284393   |                      2 | APOL1           |
| pos_MER41_AIM2          | MER41E    | tail_model_exploratory | K562              | EFO:0002067       | True                         | METHYLATION        |        -0.7303      |                     14 | CpG:159077636   |
| pos_MER41_AIM2          | MER41E    | tail_model_exploratory | K562              | EFO:0002067       | True                         | SC_ATAC            |        -4.27163     |                      5 |                 |
| pos_MER41_AIM2          | MER41E    | tail_model_exploratory | K562              | EFO:0002067       | True                         | SC_GENE_EXPRESSION |        -3.306       |                    294 | AIM2            |
| pos_MER41_AIM2          | MER41E    | tail_model_exploratory | K562              | EFO:0002067       | True                         | RNA_SEQ            |        -3.09443     |                    215 | AIM2            |
| pos_MER41_AIM2          | MER41E    | tail_model_exploratory | K562              | EFO:0002067       | True                         | CAGE               |        -3.08879     |                      4 |                 |
| pos_MER41_AIM2          | MER41E    | tail_model_exploratory | K562              | EFO:0002067       | True                         | ATAC               |        -4.11273     |                      2 |                 |
| pos_MER41_AIM2          | MER41E    | tail_model_exploratory | K562              | EFO:0002067       | True                         | DNASE              |        -5.25442     |                      2 |                 |
| pos_MER41_AIM2          | MER41E    | tail_model_exploratory | K562              | EFO:0002067       | True                         | CHIP_TF            |        -5.20589     |                    911 | POLR2G          |
| pos_MER41_AIM2          | MER41E    | tail_model_exploratory | K562              | EFO:0002067       | True                         | CHIP_HISTONE       |        -4.8088      |                     43 | H3K27ac         |
| pos_MER41_AIM2          | MER41E    | tail_model_exploratory | K562              | EFO:0002067       | True                         | SPLICE_SITES       |         0.906404    |                      2 | AIM2            |
| disc_LINE_ccre_02       | L1PA16    | illustrative           | esophagus         | UBERON:0001043    | False                        | METHYLATION        |         0.0755833   |                      6 | CpG:106550929   |
| disc_LINE_ccre_02       | L1PA16    | illustrative           | esophagus         | UBERON:0001043    | False                        | SC_ATAC            |         0.0881915   |                      5 |                 |
| disc_LINE_ccre_02       | L1PA16    | illustrative           | esophagus         | UBERON:0001043    | False                        | SC_GENE_EXPRESSION |        -0.00865269  |                    161 | RNU6-527P       |
| disc_LINE_ccre_02       | L1PA16    | illustrative           | esophagus         | UBERON:0001043    | False                        | RNA_SEQ            |         0.00483465  |                    115 | LINC02526       |
| disc_LINE_ccre_02       | L1PA16    | illustrative           | esophagus         | UBERON:0001043    | False                        | CAGE               |         0.0564722   |                      4 |                 |
| disc_LINE_ccre_02       | L1PA16    | illustrative           | esophagus         | UBERON:0001043    | False                        | ATAC               |        -0.0282044   |                      2 |                 |
| disc_LINE_ccre_02       | L1PA16    | illustrative           | esophagus         | UBERON:0001043    | False                        | DNASE              |         0.0978177   |                      2 |                 |
| disc_LINE_ccre_02       | L1PA16    | illustrative           | esophagus         | UBERON:0001043    | False                        | CHIP_TF            |         0.350292    |                    911 | EZH2phosphoT487 |
| disc_LINE_ccre_02       | L1PA16    | illustrative           | esophagus         | UBERON:0001043    | False                        | CHIP_HISTONE       |         0.406938    |                     43 | H3K4me1         |
| disc_LINE_ccre_02       | L1PA16    | illustrative           | esophagus         | UBERON:0001043    | False                        | SPLICE_SITES       |         0.0749383   |                      2 | CRYBG1          |
| pos_LTR10_dELS_enhancer | LTR10C    | illustrative           | heart             | UBERON:0000948    | True                         | METHYLATION        |        -0.0603276   |                     26 | CpG:99470068    |
| pos_LTR10_dELS_enhancer | LTR10C    | illustrative           | heart             | UBERON:0000948    | True                         | SC_ATAC            |         0.525617    |                      5 |                 |
| pos_LTR10_dELS_enhancer | LTR10C    | illustrative           | heart             | UBERON:0000948    | True                         | SC_GENE_EXPRESSION |         0.0167296   |                    105 | REV1            |
| pos_LTR10_dELS_enhancer | LTR10C    | illustrative           | heart             | UBERON:0000948    | True                         | RNA_SEQ            |         0.0133533   |                     75 | AFF3            |
| pos_LTR10_dELS_enhancer | LTR10C    | illustrative           | heart             | UBERON:0000948    | True                         | CAGE               |         0.155441    |                      4 |                 |
| pos_LTR10_dELS_enhancer | LTR10C    | illustrative           | heart             | UBERON:0000948    | True                         | ATAC               |         0.668864    |                      2 |                 |
| pos_LTR10_dELS_enhancer | LTR10C    | illustrative           | heart             | UBERON:0000948    | True                         | DNASE              |         0.907235    |                      2 |                 |
| pos_LTR10_dELS_enhancer | LTR10C    | illustrative           | heart             | UBERON:0000948    | True                         | CHIP_TF            |        -0.647251    |                    911 | SETDB1          |
| pos_LTR10_dELS_enhancer | LTR10C    | illustrative           | heart             | UBERON:0000948    | True                         | CHIP_HISTONE       |        -1.34873     |                     43 | H3K9me3         |
| pos_LTR10_dELS_enhancer | LTR10C    | illustrative           | heart             | UBERON:0000948    | True                         | SPLICE_SITES       |         0.0102966   |                      2 | REV1            |
| disc_SINE_ccre_02       | AluSz     | illustrative           | fungiform papilla | UBERON:0002448    | True                         | METHYLATION        |        -0.129966    |                     46 | CpG:4925145     |
| disc_SINE_ccre_02       | AluSz     | illustrative           | fungiform papilla | UBERON:0002448    | True                         | SC_ATAC            |         0.272381    |                      5 |                 |
| disc_SINE_ccre_02       | AluSz     | illustrative           | fungiform papilla | UBERON:0002448    | True                         | SC_GENE_EXPRESSION |        -0.0191891   |                    266 | MIR4747         |
| disc_SINE_ccre_02       | AluSz     | illustrative           | fungiform papilla | UBERON:0002448    | True                         | RNA_SEQ            |        -0.00346613  |                    190 | MIR4747         |
| disc_SINE_ccre_02       | AluSz     | illustrative           | fungiform papilla | UBERON:0002448    | True                         | CAGE               |        -0.252353    |                      4 |                 |
| disc_SINE_ccre_02       | AluSz     | illustrative           | fungiform papilla | UBERON:0002448    | True                         | ATAC               |         0.734151    |                      2 |                 |
| disc_SINE_ccre_02       | AluSz     | illustrative           | fungiform papilla | UBERON:0002448    | True                         | DNASE              |         1.03775     |                      2 |                 |
| disc_SINE_ccre_02       | AluSz     | illustrative           | fungiform papilla | UBERON:0002448    | True                         | CHIP_TF            |         0.434172    |                    911 | RBBP5           |
| disc_SINE_ccre_02       | AluSz     | illustrative           | fungiform papilla | UBERON:0002448    | True                         | CHIP_HISTONE       |         0.176056    |                     43 | H2AFZ           |
| disc_SINE_ccre_02       | AluSz     | illustrative           | fungiform papilla | UBERON:0002448    | True                         | SPLICE_SITES       |         0.000553526 |                      2 | UHRF1           |

## 5. Genome-Wide Scale-Up Projections

Linear extrapolation from this run's median API latencies, assuming 4 concurrent requests and ignoring client-side overhead and throttling (measured wall time was about 2-3x higher).

| Genome-Wide Tier | Approx. Copies | Stage 1 (Atlas AVI) Est. Wall Time | Stage 2 (K=3) Est. Wall Time (if run on top 10%) |
|---|---:|---:|---:|
| Focused Subfamily / Gene-Panel Screen | 1,000 | ~0.1 h | ~0.0 h |
| High-Priority cCRE + Exonized TE Screen | 25,000 | ~1.7 h | ~1.0 h |
| Broad cCRE-Overlapping Genome-Wide Pool | 100,000 | ~6.9 h | ~4.1 h |
