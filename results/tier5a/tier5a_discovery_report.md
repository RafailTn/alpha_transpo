# AlphaGenome Human Retrotransposon Regulatory Screen — Tier5A Discovery Report

> **Research Use Only**: Generated with AlphaGenome (non-clinical research tool; terms at https://deepmind.google.com/science/alphagenome/). All findings reflect predicted molecular/regulatory effects.

## 1. Genome-Wide `hg38` Catalog Summary

- **Total canonical hg38 retrotransposon copies**: `4,021,033`
- **ENCODE cCRE-overlapping copies**: `1,269,530`
- **Young copies flagged for short-read mappability risk (divergence/subfamily proxy, not a mappability track)**: `44,520`
- **By TE class**: `{'LINE': 1516226, 'SINE': 1779233, 'Retroposon': 5397, 'LTR': 720177}`
- **By genomic compartment**: `{'intergenic_distal_500kb': 1006369, 'promoter_2kb': 433644, 'gene_desert': 350763, 'intergenic_proximal_50kb': 643103, 'exon_overlap': 98374, 'intronic': 1443348, 'utr_overlap': 45432}`

## 2. Cohort & Calibration Across All 8 Functionalities

- **Copies analysed**: `2217` (`410` discovery, `1807` matched negative controls), all with exactly `K=3` shuffle seeds
- **Reference coverage** — 77 / 410 discoveries and 537 / 1807 controls. The BH family contains 616 copy × functionality comparisons.

- **Empirical screen at q ≤ 0.05** — 0 discovery copies. The empirical floor in a stratum with n controls is 1/(n+1).
- **Exploratory tail screen at q ≤ 0.05** — Copies flagged: 23. Tests flagged: 50. 89 tests strictly exceed every matched control.
- **Leave-one-out diagnostic** — 0 empirical and 6 tail-screen control copies. Tail call rate per test is 0.163%. This cannot estimate the false discovery fraction among selected copies.

**Interpretation.** These are model screens. Discovery selection can use the same model and cCRE enrichment. The controls lack cCRE overlap. Neither BH column establishes discovery FDR for selected loci, and the results do not estimate genome-wide prevalence. Unsupported copies have no empirical comparison.

### Methods

Each statistic is the largest eligible absolute mean over tracks. A retained track must replicate with consistent sign. Missing seed rows count as zero. Promoter, accessibility, TF and histone effects require a negative shuffled-minus-reference score. Splicing, 3D and polyadenylation use unsigned magnitudes.

Reference strata use repeat family, catalog compartment and perturbed length. At least 80 controls and a median length ratio within a factor of 1.25 are required. The magnitude filter assigns p = 1 before BH while the raw empirical ranks remain available. Exploratory extrapolation uses a pooled-shape Pareto tail beyond the largest control where supported, bounded below by 1/(20n).

Tissue counts use sign-consistent retained scores, including top-25 rows below the storage threshold. The run-wide biosample panel is a descriptive denominator. A missing cached score cannot establish absence of activity.

### Selection sensitivity

0 of 97 non-cCRE discoveries with Atlas data have at least 80 comparable controls on other chromosomes.
The separate `atlas_sensitivity.tsv` compares non-cCRE copies within family and compartment, length within a factor of 1.25 and maximum AVI within two Phred units. It excludes the focal chromosome. This diagnostic cannot reproduce selection on individual functionality maxima.

### Group contrasts

Two-sided stratified rank comparisons describe selection-associated shifts. The win probability counts ties as half. The chromosome range omits each chromosome in turn and is a sensitivity diagnostic. Strict maximum expectations use within-stratum label permutations with ties.

| functionality           | discovery_subset   |   leave_chrom_out_auc_min |   leave_chrom_out_auc_max |   n_discovery_tested |   n_controls |   prob_discovery_exceeds_control |   van_elteren_z |   van_elteren_p_two_sided |   frac_discovery_p_le_0.05 |   frac_controls_p_le_0.05 |   n_exceed_all_controls |   expected_exceed_all |   n_empirical_fdr_hits |   n_tail_model_candidates |        bh_q |
|:------------------------|:-------------------|--------------------------:|--------------------------:|---------------------:|-------------:|---------------------------------:|----------------:|--------------------------:|---------------------------:|--------------------------:|------------------------:|----------------------:|-----------------------:|--------------------------:|------------:|
| chromatin_3d            | all                |                  0.690854 |                  0.71816  |                   77 |          537 |                           0.7048 |           5.782 |               7.40235e-09 |                     0.2338 |                    0.0466 |                       7 |                  0.71 |                      0 |                         1 | 1.97396e-08 |
| chromatin_3d            | cCRE               |                  0.753276 |                  0.792705 |                   52 |          537 |                           0.7703 |           6.403 |               1.52069e-10 |                     0.3269 |                    0.0466 |                       7 |                  0.48 |                      0 |                         1 | 5.34009e-10 |
| chromatin_3d            | non_cCRE           |                  0.541185 |                  0.587227 |                   25 |          537 |                           0.5685 |           1.09  |               0.2756      |                     0.04   |                    0.0466 |                       0 |                  0.23 |                      0 |                         0 | 0.321906    |
| chromatin_accessibility | all                |                  0.735837 |                  0.768101 |                   77 |          537 |                           0.7499 |           7.232 |               4.75233e-13 |                     0.3636 |                    0.0466 |                      17 |                  0.71 |                      0 |                        11 | 2.8514e-12  |
| chromatin_accessibility | cCRE               |                  0.843364 |                  0.885627 |                   52 |          537 |                           0.8561 |           8.545 |               1.28803e-17 |                     0.5192 |                    0.0466 |                      17 |                  0.48 |                      0 |                        11 | 3.09128e-16 |
| chromatin_accessibility | non_cCRE           |                  0.508994 |                  0.5511   |                   25 |          537 |                           0.5289 |           0.522 |               0.601665    |                     0.04   |                    0.0466 |                       0 |                  0.23 |                      0 |                         0 | 0.627824    |
| gene_expression         | all                |                  0.688614 |                  0.723404 |                   77 |          537 |                           0.7078 |           5.978 |               2.26354e-09 |                     0.3377 |                    0.0466 |                      13 |                  0.71 |                      0 |                        10 | 6.79062e-09 |
| gene_expression         | cCRE               |                  0.761123 |                  0.78955  |                   52 |          537 |                           0.776  |           6.595 |               4.23987e-11 |                     0.4231 |                    0.0466 |                      13 |                  0.48 |                      0 |                        10 | 2.03514e-10 |
| gene_expression         | non_cCRE           |                  0.5403   |                  0.592812 |                   25 |          537 |                           0.566  |           1.077 |               0.281668    |                     0.16   |                    0.0466 |                       0 |                  0.23 |                      0 |                         0 | 0.321906    |
| histone_marks           | all                |                  0.753793 |                  0.776006 |                   77 |          537 |                           0.765  |           7.551 |               4.3217e-14  |                     0.3247 |                    0.0466 |                      18 |                  0.71 |                      0 |                         8 | 3.45736e-13 |
| histone_marks           | cCRE               |                  0.843152 |                  0.86876  |                   52 |          537 |                           0.8542 |           8.412 |               4.02043e-17 |                     0.4423 |                    0.0466 |                      17 |                  0.48 |                      0 |                         8 | 4.82452e-16 |
| histone_marks           | non_cCRE           |                  0.557408 |                  0.601186 |                   25 |          537 |                           0.5794 |           1.324 |               0.185356    |                     0.08   |                    0.0466 |                       1 |                  0.23 |                      0 |                         0 | 0.247142    |
| polyadenylation         | all                |                  0.564054 |                  0.597967 |                   77 |          537 |                           0.5723 |           2.217 |               0.0265977   |                     0.1558 |                    0.0466 |                       8 |                  0.71 |                      0 |                         4 | 0.0375497   |
| polyadenylation         | cCRE               |                  0.527197 |                  0.579783 |                   52 |          537 |                           0.5456 |           1.227 |               0.219681    |                     0.1923 |                    0.0466 |                       8 |                  0.48 |                      0 |                         4 | 0.277492    |
| polyadenylation         | non_cCRE           |                  0.613278 |                  0.653917 |                   25 |          537 |                           0.628  |           2.291 |               0.0219836   |                     0.08   |                    0.0466 |                       0 |                  0.23 |                      0 |                         0 | 0.0329755   |
| splicing                | all                |                  0.629834 |                  0.665438 |                   77 |          537 |                           0.647  |           4.201 |               2.65826e-05 |                     0.1948 |                    0.0466 |                       5 |                  0.71 |                      0 |                         1 | 4.90757e-05 |
| splicing                | cCRE               |                  0.56824  |                  0.623245 |                   52 |          537 |                           0.6045 |           2.581 |               0.00985648  |                     0.1731 |                    0.0466 |                       3 |                  0.48 |                      0 |                         1 | 0.0157704   |
| splicing                | non_cCRE           |                  0.708264 |                  0.764338 |                   25 |          537 |                           0.7354 |           3.998 |               6.39576e-05 |                     0.24   |                    0.0466 |                       2 |                  0.23 |                      0 |                         0 | 0.000109642 |
| tf_binding              | all                |                  0.642632 |                  0.671419 |                   77 |          537 |                           0.6593 |           4.577 |               4.72029e-06 |                     0.1558 |                    0.0466 |                       5 |                  0.71 |                      0 |                         3 | 9.44058e-06 |
| tf_binding              | cCRE               |                  0.715033 |                  0.760281 |                   52 |          537 |                           0.7307 |           5.481 |               4.22743e-08 |                     0.2308 |                    0.0466 |                       5 |                  0.48 |                      0 |                         3 | 9.22349e-08 |
| tf_binding              | non_cCRE           |                  0.48729  |                  0.533429 |                   25 |          537 |                           0.5107 |           0.197 |               0.843693    |                     0      |                    0.0466 |                       0 |                  0.23 |                      0 |                         0 | 0.843693    |
| tss_promoter            | all                |                  0.67799  |                  0.702231 |                   77 |          537 |                           0.69   |           5.576 |               2.46002e-08 |                     0.3117 |                    0.0466 |                      16 |                  0.71 |                      0 |                        12 | 5.90405e-08 |
| tss_promoter            | cCRE               |                  0.745501 |                  0.781962 |                   52 |          537 |                           0.7644 |           6.4   |               1.55753e-10 |                     0.4231 |                    0.0466 |                      16 |                  0.48 |                      0 |                        12 | 5.34009e-10 |
| tss_promoter            | non_cCRE           |                  0.499967 |                  0.557796 |                   25 |          537 |                           0.5353 |           0.643 |               0.520088    |                     0.08   |                    0.0466 |                       0 |                  0.23 |                      0 |                         0 | 0.567369    |

### Ranked testable copies

| Rank | Label | Group | TE Subfamily | Class | Compartment | Top Functionality | Top Signed Δ | Rank score | Empirical q | Tail-model q (exploratory) | Top Tissue | Top Target / Gene | Stage 1 AVI Phred | Atlas Link |
|---:|---|---|---|---|---|---|---:|---:|---:|---:|---|---|---:|---|
| 1 | `young_hominid_lineage_specific_515` | young_mappability_probe | `L1PA2` | LINE | intronic | `gene_expression` | `-1.695` | `33.67` | `0.0849` | `0.0228` | mesendoderm | `ENSG00000231255` | 24.7 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr7:87040260:G%3EA&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 2 | `ccre_PLS_promoter_39` | discovery_ccre_promoter | `MIRc` | SINE | promoter_2kb | `gene_expression` | `-2.686` | `53.36` | `0.0849` | `0.0228` | CD14-positive monocyte | `SDSL` | 32.1 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr12:113422217:T%3EC&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 3 | `ccre_PLS_promoter_143` | discovery_ccre_promoter | `MIR3` | SINE | promoter_2kb | `tss_promoter` | `-6.587` | `42.45` | `0.0849` | `0.0228` | GM12878 | `` | 34.3 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr1:174874358:C%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 4 | `ccre_PLS_promoter_41` | discovery_ccre_promoter | `MIRb` | SINE | promoter_2kb | `tss_promoter` | `-6.536` | `42.12` | `0.0849` | `0.0228` | K562 | `` | 24.5 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr22:38034408:C%3ET&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 5 | `ccre_PLS_promoter_203` | discovery_ccre_promoter | `MIR` | SINE | promoter_2kb | `gene_expression` | `-3.077` | `61.19` | `0.0849` | `0.0228` | small intestine | `TMED11P` | 23.7 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr4:1136290:T%3EC&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 6 | `ccre_pELS_proximal_enhancer_359` | discovery_ccre_enhancer | `AluSg` | SINE | promoter_2kb | `chromatin_accessibility` | `-3.796` | `30.37` | `0.0849` | `0.0261` | placenta | `` | 23.2 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr6:31929614:G%3EC&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 7 | `ccre_PLS_promoter_385` | discovery_ccre_promoter | `MIR` | SINE | promoter_2kb | `gene_expression` | `-2.753` | `54.71` | `0.0849` | `0.0228` | immature natural killer cell | `ENSG00000264254` | 22.2 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr18:5310294:A%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 8 | `ccre_CTCF_insulator_1972` | discovery_ccre_insulator | `L1MD2` | LINE | intronic | `chromatin_accessibility` | `-4.496` | `13.21` | `0.0849` | `0.0228` | WTC11 | `` | 21.1 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr12:39807252:A%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 9 | `ccre_PLS_promoter_234` | discovery_ccre_promoter | `MIRc` | SINE | promoter_2kb | `polyadenylation` | `+1.054` | `21.09` | `0.0849` | `0.0228` | heart | `HSPB6` | 24.5 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr19:35757177:G%3EA&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 10 | `ccre_pELS_proximal_enhancer_2173` | discovery_ccre_enhancer | `MER31B` | LTR | promoter_2kb | `tss_promoter` | `-4.366` | `20.79` | `0.0849` | `0.0336` | K562 | `` | 22.4 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr5:142388872:A%3EC&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 11 | `young_hominid_lineage_specific_964` | young_mappability_probe | `L1HS` | LINE | intronic | `gene_expression` | `-0.712` | `14.00` | `0.0849` | `0.0228` | H7 | `RAG1` | 22.3 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr11:36557199:C%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 12 | `ccre_pELS_proximal_enhancer_3102` | discovery_ccre_enhancer | `AluJr4` | SINE | promoter_2kb | `chromatin_accessibility` | `-5.669` | `45.35` | `0.0849` | `0.0228` | fibroblast of dermis | `` | 22.2 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr2:68465422:T%3EA&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 13 | `ccre_dELS_distal_enhancer_1441` | discovery_ccre_enhancer | `HAL1` | LINE | intronic | `gene_expression` | `-0.411` | `7.99` | `0.0849` | `0.0261` | immature natural killer cell | `SLC18A2-AS1` | 26.3 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr10:117260217:C%3ET&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 14 | `ccre_pELS_proximal_enhancer_2343` | discovery_ccre_enhancer | `MER41A` | LTR | promoter_2kb | `tss_promoter` | `-4.503` | `21.47` | `0.0849` | `0.0331` | Calu3 | `` | 19.4 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr12:133079869:T%3EA&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 15 | `ccre_PLS_promoter_212` | discovery_ccre_promoter | `L1ME3` | LINE | promoter_2kb | `tss_promoter` | `-3.016` | `10.12` | `0.0849` | `0.0336` | A673 | `` | 20.3 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr2:169789929:A%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 16 | `ccre_pELS_proximal_enhancer_3455` | discovery_ccre_enhancer | `AluJr4` | SINE | promoter_2kb | `chromatin_accessibility` | `-3.356` | `26.85` | `0.0849` | `0.0336` | fibroblast of dermis | `` | 21.5 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr16:69242158:G%3EA&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 17 | `ccre_pELS_proximal_enhancer_2967` | discovery_ccre_enhancer | `MER51A` | LTR | promoter_2kb | `tss_promoter` | `-4.170` | `19.82` | `0.0849` | `0.0347` | Caco-2 | `` | 21.2 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr12:79991115:G%3EC&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 18 | `ccre_pELS_proximal_enhancer_1451` | discovery_ccre_enhancer | `AluSq` | SINE | promoter_2kb | `polyadenylation` | `+0.950` | `19.00` | `0.0849` | `0.0397` | kidney | `ENSG00000268797` | 16.9 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr19:40812666:C%3ET&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 19 | `ccre_PLS_promoter_129` | discovery_ccre_promoter | `L1PA11` | LINE | promoter_2kb | `gene_expression` | `-1.482` | `28.98` | `0.0849` | `0.0397` | B cell | `ENSG00000288548` | 21.6 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr6:5072560:C%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 20 | `ccre_CTCF_insulator_2551` | discovery_ccre_insulator | `L1ME2` | LINE | intronic | `chromatin_accessibility` | `-2.534` | `7.08` | `0.0849` | `0.0483` | IMR-90 | `` | 24.6 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr2:171800883:A%3EC&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |

### Functionality Breakdown by Cohort Group (`negative_control` rows: controls called when tested against the other controls; `tau` is descriptive only)

| functionality           | pilot_group              |   n_tes |   n_testable |   n_passes_mag |   n_empirical_hits |   n_tail_model_hits |   n_exceed_all_controls |   median_abs_raw |   max_abs_raw |   median_tau |   empirical_p_cutoff |   tail_model_p_cutoff |   hit_rate |
|:------------------------|:-------------------------|--------:|-------------:|---------------:|-------------------:|--------------------:|------------------------:|-----------------:|--------------:|-------------:|---------------------:|----------------------:|-----------:|
| chromatin_3d            | discovery_ccre_enhancer  |     109 |           24 |             17 |                  0 |                   0 |                       2 |       0.00929768 |     0.391365  |      0.4152  |                    0 |             0.0040206 |          0 |
| chromatin_3d            | discovery_ccre_insulator |      41 |            8 |             10 |                  0 |                   0 |                       0 |       0.00928556 |     0.30216   |      0.4651  |                    0 |             0.0040206 |          0 |
| chromatin_3d            | discovery_ccre_promoter  |      93 |           17 |             14 |                  0 |                   1 |                       3 |       0.0101682  |     0.290211  |      0.4624  |                    0 |             0.0040206 |          0 |
| chromatin_3d            | discovery_novel_non_ccre |      38 |           22 |              1 |                  0 |                   0 |                       0 |       0.00573275 |     0.0387713 |      0.40925 |                    0 |             0.0040206 |          0 |
| chromatin_3d            | discovery_splicing_exon  |      42 |            0 |              1 |                  0 |                   0 |                       0 |       0.00661996 |     0.0563407 |      0.3873  |                    0 |             0.0040206 |        nan |
| chromatin_3d            | discovery_utr_polyA      |      59 |            0 |              1 |                  0 |                   0 |                       0 |       0.00561521 |     0.0330558 |      0.3573  |                    0 |             0.0040206 |        nan |
| chromatin_3d            | negative_control         |    1807 |          537 |             50 |                  0 |                   0 |                       5 |       0.0041067  |     0.115799  |      0.3757  |                    0 |             0.0040206 |          0 |
| chromatin_3d            | young_mappability_probe  |      28 |            6 |             10 |                  0 |                   0 |                       2 |       0.0204151  |     0.0529971 |      0.4158  |                    0 |             0.0040206 |          0 |
| chromatin_accessibility | discovery_ccre_enhancer  |     109 |           24 |            101 |                  0 |                   4 |                       6 |       1.86237    |     8.70133   |      0.90955 |                    0 |             0.0040206 |          0 |
| chromatin_accessibility | discovery_ccre_insulator |      41 |            8 |             38 |                  0 |                   3 |                       4 |       1.90695    |     4.90634   |      0.9194  |                    0 |             0.0040206 |          0 |
| chromatin_accessibility | discovery_ccre_promoter  |      93 |           17 |             82 |                  0 |                   3 |                       6 |       1.86628    |     7.8876    |      0.8961  |                    0 |             0.0040206 |          0 |
| chromatin_accessibility | discovery_novel_non_ccre |      38 |           22 |             16 |                  0 |                   0 |                       0 |       0.194626   |     1.67014   |      0.97285 |                    0 |             0.0040206 |          0 |
| chromatin_accessibility | discovery_splicing_exon  |      42 |            0 |             31 |                  0 |                   0 |                       0 |       0.337892   |     4.95054   |      0.9483  |                    0 |             0.0040206 |        nan |
| chromatin_accessibility | discovery_utr_polyA      |      59 |            0 |             44 |                  0 |                   0 |                       0 |       0.54083    |     4.60827   |      0.95055 |                    0 |             0.0040206 |        nan |
| chromatin_accessibility | negative_control         |    1807 |          537 |           1056 |                  0 |                   2 |                       5 |       0.335357   |     4.9494    |      0.95605 |                    0 |             0.0040206 |          0 |
| chromatin_accessibility | young_mappability_probe  |      28 |            6 |             14 |                  0 |                   1 |                       1 |       0.213884   |     4.2976    |      0.9913  |                    0 |             0.0040206 |          0 |
| gene_expression         | discovery_ccre_enhancer  |     109 |           24 |             48 |                  0 |                   1 |                       2 |       0.0641567  |     3.14707   |      0.96025 |                    0 |             0.0040206 |          0 |
| gene_expression         | discovery_ccre_insulator |      41 |            8 |              1 |                  0 |                   0 |                       0 |       0.02127    |     0.174116  |      0.9724  |                    0 |             0.0040206 |          0 |
| gene_expression         | discovery_ccre_promoter  |      93 |           17 |             88 |                  0 |                   7 |                       8 |       0.66029    |     7.58342   |      0.8586  |                    0 |             0.0040206 |          0 |
| gene_expression         | discovery_novel_non_ccre |      38 |           22 |              5 |                  0 |                   0 |                       0 |       0.0242548  |     0.479819  |      0.9725  |                    0 |             0.0040206 |          0 |
| gene_expression         | discovery_splicing_exon  |      42 |            0 |             18 |                  0 |                   0 |                       0 |       0.0569317  |     3.34546   |      0.9482  |                    0 |             0.0040206 |        nan |
| gene_expression         | discovery_utr_polyA      |      59 |            0 |             25 |                  0 |                   0 |                       0 |       0.0845597  |     1.39388   |      0.9243  |                    0 |             0.0040206 |        nan |
| gene_expression         | negative_control         |    1807 |          537 |            348 |                  0 |                   1 |                       5 |       0.0229394  |     3.28698   |      0.9728  |                    0 |             0.0040206 |          0 |
| gene_expression         | young_mappability_probe  |      28 |            6 |             15 |                  0 |                   2 |                       3 |       0.11149    |     1.69487   |      0.89145 |                    0 |             0.0040206 |          0 |
| histone_marks           | discovery_ccre_enhancer  |     109 |           24 |             99 |                  0 |                   1 |                       5 |       1.20899    |     5.93693   |      0.8802  |                    0 |             0.0040206 |          0 |
| histone_marks           | discovery_ccre_insulator |      41 |            8 |             41 |                  0 |                   0 |                       1 |       0.888635   |     3.71753   |      0.8977  |                    0 |             0.0040206 |          0 |
| histone_marks           | discovery_ccre_promoter  |      93 |           17 |             83 |                  0 |                   6 |                       9 |       1.69401    |     6.34447   |      0.8584  |                    0 |             0.0040206 |          0 |
| histone_marks           | discovery_novel_non_ccre |      38 |           22 |             24 |                  0 |                   0 |                       1 |       0.351056   |     1.39066   |      0.93645 |                    0 |             0.0040206 |          0 |
| histone_marks           | discovery_splicing_exon  |      42 |            0 |             34 |                  0 |                   0 |                       0 |       0.58724    |     4.88394   |      0.8976  |                    0 |             0.0040206 |        nan |
| histone_marks           | discovery_utr_polyA      |      59 |            0 |             36 |                  0 |                   0 |                       0 |       0.313206   |     3.18831   |      0.9039  |                    0 |             0.0040206 |        nan |
| histone_marks           | negative_control         |    1807 |          537 |            986 |                  0 |                   1 |                       5 |       0.276322   |     4.1563    |      0.93445 |                    0 |             0.0040206 |          0 |
| histone_marks           | young_mappability_probe  |      28 |            6 |             25 |                  0 |                   1 |                       2 |       0.863001   |     6.74441   |      0.9539  |                    0 |             0.0040206 |          0 |
| polyadenylation         | discovery_ccre_enhancer  |     109 |           24 |             12 |                  0 |                   1 |                       4 |       0          |     0.949857  |      0.97    |                    0 |             0.0040206 |          0 |
| polyadenylation         | discovery_ccre_insulator |      41 |            8 |              0 |                  0 |                   0 |                       0 |       0          |     0.0273561 |      0.9682  |                    0 |             0.0040206 |          0 |
| polyadenylation         | discovery_ccre_promoter  |      93 |           17 |             18 |                  0 |                   2 |                       3 |       0          |     6.02326   |      0.9272  |                    0 |             0.0040206 |          0 |
| polyadenylation         | discovery_novel_non_ccre |      38 |           22 |              1 |                  0 |                   0 |                       0 |       0.0118065  |     2.48508   |      0.96825 |                    0 |             0.0040206 |          0 |
| polyadenylation         | discovery_splicing_exon  |      42 |            0 |              6 |                  0 |                   0 |                       0 |       0.0113628  |     1.03346   |      0.96705 |                    0 |             0.0040206 |        nan |
| polyadenylation         | discovery_utr_polyA      |      59 |            0 |             30 |                  0 |                   0 |                       0 |       0.113702   |     5.65847   |      0.7039  |                    0 |             0.0040206 |        nan |
| polyadenylation         | negative_control         |    1807 |          537 |             53 |                  0 |                   1 |                       5 |       0          |    10.924     |      0.9708  |                    0 |             0.0040206 |          0 |
| polyadenylation         | young_mappability_probe  |      28 |            6 |              3 |                  0 |                   1 |                       1 |       0          |     1.48413   |      0.9634  |                    0 |             0.0040206 |          0 |
| splicing                | discovery_ccre_enhancer  |     109 |           24 |             41 |                  0 |                   0 |                       0 |       0          |     6.51302   |      0.6139  |                    0 |             0.0040206 |          0 |
| splicing                | discovery_ccre_insulator |      41 |            8 |              5 |                  0 |                   0 |                       0 |       0          |     2.2168    |      0.95    |                    0 |             0.0040206 |          0 |
| splicing                | discovery_ccre_promoter  |      93 |           17 |             44 |                  0 |                   0 |                       2 |       0.0333354  |     8.79948   |      0.5263  |                    0 |             0.0040206 |          0 |
| splicing                | discovery_novel_non_ccre |      38 |           22 |             26 |                  0 |                   0 |                       2 |       0.224564   |     2.61426   |      0.5093  |                    0 |             0.0040206 |          0 |
| splicing                | discovery_splicing_exon  |      42 |            0 |             39 |                  0 |                   0 |                       0 |       1.18848    |     7.02474   |      0.4168  |                    0 |             0.0040206 |        nan |
| splicing                | discovery_utr_polyA      |      59 |            0 |             52 |                  0 |                   0 |                       0 |       0.975749   |     7.85286   |      0.421   |                    0 |             0.0040206 |        nan |
| splicing                | negative_control         |    1807 |          537 |            433 |                  0 |                   0 |                       5 |       0.0144857  |     8.6276    |      0.9245  |                    0 |             0.0040206 |          0 |
| splicing                | young_mappability_probe  |      28 |            6 |             13 |                  0 |                   1 |                       1 |       0.0853574  |     7.71745   |      0.60095 |                    0 |             0.0040206 |          0 |
| tf_binding              | discovery_ccre_enhancer  |     109 |           24 |            102 |                  0 |                   1 |                       1 |       1.1629     |     6.32861   |      0.9444  |                    0 |             0.0040206 |          0 |
| tf_binding              | discovery_ccre_insulator |      41 |            8 |             40 |                  0 |                   1 |                       1 |       1.2252     |     6.11458   |      0.8947  |                    0 |             0.0040206 |          0 |
| tf_binding              | discovery_ccre_promoter  |      93 |           17 |             90 |                  0 |                   0 |                       2 |       1.22959    |     5.85525   |      0.9283  |                    0 |             0.0040206 |          0 |
| tf_binding              | discovery_novel_non_ccre |      38 |           22 |             29 |                  0 |                   0 |                       0 |       0.443569   |     1.45675   |      0.9693  |                    0 |             0.0040206 |          0 |
| tf_binding              | discovery_splicing_exon  |      42 |            0 |             29 |                  0 |                   0 |                       0 |       0.405618   |     4.64774   |      0.964   |                    0 |             0.0040206 |        nan |
| tf_binding              | discovery_utr_polyA      |      59 |            0 |             48 |                  0 |                   0 |                       0 |       0.550304   |     3.15579   |      0.9699  |                    0 |             0.0040206 |        nan |
| tf_binding              | negative_control         |    1807 |          537 |           1312 |                  0 |                   2 |                       5 |       0.479055   |     6.88652   |      0.9687  |                    0 |             0.0040206 |          0 |
| tf_binding              | young_mappability_probe  |      28 |            6 |             20 |                  0 |                   1 |                       1 |       0.667564   |     5.49347   |      0.9858  |                    0 |             0.0040206 |          0 |
| tss_promoter            | discovery_ccre_enhancer  |     109 |           24 |             86 |                  0 |                   5 |                       7 |       0.911078   |     6.94423   |      0.94225 |                    0 |             0.0040206 |          0 |
| tss_promoter            | discovery_ccre_insulator |      41 |            8 |             25 |                  0 |                   0 |                       0 |       0.362277   |     3.94668   |      0.9516  |                    0 |             0.0040206 |          0 |
| tss_promoter            | discovery_ccre_promoter  |      93 |           17 |             82 |                  0 |                   6 |                       8 |       2.16803    |     9.17494   |      0.8144  |                    0 |             0.0040206 |          0 |
| tss_promoter            | discovery_novel_non_ccre |      38 |           22 |             13 |                  0 |                   0 |                       0 |       0.110225   |     1.50795   |      0.9777  |                    0 |             0.0040206 |          0 |
| tss_promoter            | discovery_splicing_exon  |      42 |            0 |             28 |                  0 |                   0 |                       0 |       0.475267   |     6.56779   |      0.9025  |                    0 |             0.0040206 |        nan |
| tss_promoter            | discovery_utr_polyA      |      59 |            0 |             34 |                  0 |                   0 |                       0 |       0.264499   |     4.04541   |      0.93865 |                    0 |             0.0040206 |        nan |
| tss_promoter            | negative_control         |    1807 |          537 |            649 |                  0 |                   0 |                       5 |       0.161176   |     4.48908   |      0.96795 |                    0 |             0.0040206 |          0 |
| tss_promoter            | young_mappability_probe  |      28 |            6 |             10 |                  0 |                   1 |                       1 |       0.0359092  |     8.45168   |      0.99715 |                    0 |             0.0040206 |          0 |

### Tissue × Functionality Combinations Among Called Copies (empirical and tail screens)

| biosample_name                                            | ontology_curie   | biosample_type   | functionality   |   n_candidate_tes |   mean_abs_raw |   max_abs_raw |   max_empirical_z |
|:----------------------------------------------------------|:-----------------|:-----------------|:----------------|------------------:|---------------:|--------------:|------------------:|
| Caco-2                                                    | EFO:0001099      | cell_line        | tss_promoter    |                 7 |        4.26112 |       8.45168 |           35.4222 |
| immature natural killer cell                              | CL:0000823       | primary_cell     | gene_expression |                 5 |        1.48145 |       2.75339 |           54.7126 |
| K562                                                      | EFO:0002067      | cell_line        | tss_promoter    |                 5 |        3.67798 |       6.53576 |           42.1182 |
| basophil                                                  | CL:0000767       | primary_cell     | tss_promoter    |                 5 |        3.61023 |       6.36196 |           40.9751 |
| monocyte                                                  | CL:0000576       | primary_cell     | tss_promoter    |                 5 |        3.69534 |       5.84781 |           37.5934 |
| CD14-positive monocyte                                    | CL:0001054       | primary_cell     | histone_marks   |                 5 |        2.54874 |       3.04856 |           20.5755 |
| CD4-positive, CD25-positive, alpha-beta regulatory T cell | CL:0000792       | primary_cell     | gene_expression |                 4 |        1.35272 |       2.60807 |           51.8063 |
| CD8-positive, alpha-beta memory T cell                    | CL:0000909       | primary_cell     | gene_expression |                 4 |        1.38074 |       2.51307 |           49.9063 |
| CD8-positive, alpha-beta T cell                           | CL:0000625       | primary_cell     | gene_expression |                 4 |        1.19099 |       2.51132 |           49.8713 |
| natural killer cell                                       | CL:0000623       | primary_cell     | gene_expression |                 4 |        1.50616 |       2.4912  |           49.4689 |
| venous blood                                              | UBERON:0013756   | tissue           | gene_expression |                 4 |        1.5012  |       2.47647 |           49.1744 |
| CD4-positive, alpha-beta memory T cell                    | CL:0000897       | primary_cell     | gene_expression |                 4 |        1.46466 |       2.46852 |           49.0154 |
| naive thymus-derived CD8-positive, alpha-beta T cell      | CL:0000900       | primary_cell     | gene_expression |                 4 |        1.47734 |       2.46564 |           48.9578 |
| naive thymus-derived CD4-positive, alpha-beta T cell      | CL:0000895       | primary_cell     | gene_expression |                 4 |        1.40679 |       2.45934 |           48.8318 |
| T-cell                                                    | CL:0000084       | primary_cell     | gene_expression |                 4 |        1.44392 |       2.41407 |           47.9263 |
| CD4-positive, alpha-beta T cell                           | CL:0000624       | primary_cell     | gene_expression |                 4 |        1.19062 |       2.32117 |           46.0684 |
| B cell                                                    | CL:0000236       | primary_cell     | gene_expression |                 4 |        1.45778 |       2.15017 |           42.6483 |
| peripheral blood mononuclear cell                         | CL:2000001       | primary_cell     | gene_expression |                 4 |        1.46359 |       2.06477 |           40.9404 |
| mononuclear cell                                          | CL:0000842       | primary_cell     | gene_expression |                 4 |        1.28817 |       1.89875 |           37.6199 |
| eosinophil                                                | CL:0000771       | primary_cell     | tss_promoter    |                 4 |        3.94764 |       5.71202 |           36.7003 |
| Calu3                                                     | EFO:0002819      | cell_line        | tss_promoter    |                 4 |        4.13275 |       5.6323  |           36.176  |
| common myeloid progenitor, CD34-positive                  | CL:0001059       | primary_cell     | gene_expression |                 4 |        1.04759 |       1.76072 |           34.8593 |
| T-helper 17 cell                                          | CL:0000899       | primary_cell     | gene_expression |                 4 |        1.15656 |       1.68631 |           33.3711 |
| natural killer cell                                       | CL:0000623       | primary_cell     | tss_promoter    |                 4 |        3.12306 |       4.37218 |           27.8878 |
| CD14-positive monocyte                                    | CL:0001054       | primary_cell     | gene_expression |                 3 |        1.53415 |       2.68554 |           53.3557 |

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

### `young_hominid_lineage_specific_515` (`chr7:87039756-87045768:+:L1PA2`)
- **Evidence**: exploratory tail-model candidate (gene_expression,tss_promoter,chromatin_accessibility,histone_marks,tf_binding,polyadenylation,splicing) | empirical q = `0.0849` | tail-model q = `0.0228`
- **Top functionality**: `gene_expression` | **Plotted biosample**: `mesendoderm` (`NTR:0000856`)
- **ISM readout**: `DNASE` track `NTR:0000856 DNase-seq` (plotted biosample)
- **ISM peak 15-bp sequence** (centered at 1-based `87040253`): `GCTCGAACTGGGTGG`
- Track overlay: `dissect_young_hominid_lineage_specific_515_tracks.png`
- ISM SeqLogo: `dissect_young_hominid_lineage_specific_515_ism.png`

### `ccre_PLS_promoter_143` (`chr1:174874333-174874445:-:MIR3`)
- **Evidence**: exploratory tail-model candidate (tss_promoter,histone_marks,gene_expression,polyadenylation) | empirical q = `0.0849` | tail-model q = `0.0228`
- **Top functionality**: `tss_promoter` | **Plotted biosample**: `GM12878` (`EFO:0002784`)
- **ISM readout**: `CAGE` track `hCAGE EFO:0002784` (plotted biosample)
- **ISM peak 15-bp sequence** (centered at 1-based `174874335`): `CCAGGAATCTATTCT`
- Track overlay: `dissect_ccre_PLS_promoter_143_tracks.png`
- ISM SeqLogo: `dissect_ccre_PLS_promoter_143_ism.png`

### `ccre_pELS_proximal_enhancer_359` (`chr6:31929442-31929741:+:AluSg`)
- **Evidence**: exploratory tail-model candidate (chromatin_accessibility,histone_marks,tf_binding,tss_promoter) | empirical q = `0.0849` | tail-model q = `0.0261`
- **Top functionality**: `chromatin_accessibility` | **Plotted biosample**: `placenta` (`UBERON:0001987`)
- **ISM readout**: `DNASE` track `UBERON:0001987 DNase-seq` (plotted biosample)
- **ISM peak 15-bp sequence** (centered at 1-based `31929617`): `TCAGGAGGCTGAGGC`
- Track overlay: `dissect_ccre_pELS_proximal_enhancer_359_tracks.png`
- ISM SeqLogo: `dissect_ccre_pELS_proximal_enhancer_359_ism.png`

### `ccre_PLS_promoter_234` (`chr19:35757163-35757360:-:MIRc`)
- **Evidence**: exploratory tail-model candidate (polyadenylation,gene_expression) | empirical q = `0.0849` | tail-model q = `0.0228`
- **Top functionality**: `polyadenylation` | **Plotted biosample**: `heart` (`UBERON:0000948`)
- **ISM readout**: `DNASE` track `UBERON:0000948 DNase-seq` (plotted biosample)
- **ISM peak 15-bp sequence** (centered at 1-based `35757193`): `ATGCCTGGCAAATGC`
- Track overlay: `dissect_ccre_PLS_promoter_234_tracks.png`
- ISM SeqLogo: `dissect_ccre_PLS_promoter_234_ism.png`

### `ccre_PLS_promoter_201` (`chr19:32666068-32666230:-:L1M5`)
- **Evidence**: exploratory tail-model candidate (histone_marks) | empirical q = `0.0849` | tail-model q = `0.0483`
- **Top functionality**: `histone_marks` | **Plotted biosample**: `skeletal muscle tissue` (`UBERON:0001134`)
- **ISM readout**: `DNASE` track `UBERON:0011907 DNase-seq` (plotted biosample has no track for this output; strongest track across all biosamples used)
- **ISM peak 15-bp sequence** (centered at 1-based `32666129`): `TTCTTCGATGTCCTC`
- Track overlay: `dissect_ccre_PLS_promoter_201_tracks.png`
- ISM SeqLogo: `dissect_ccre_PLS_promoter_201_ism.png`

### `ccre_PLS_promoter_39` (`chr12:113422145-113422229:+:MIRc`)
- **Evidence**: exploratory tail-model candidate (gene_expression,tss_promoter,histone_marks,chromatin_accessibility,chromatin_3d) | empirical q = `0.0849` | tail-model q = `0.0228`
- **Top functionality**: `gene_expression` | **Plotted biosample**: `CD14-positive monocyte` (`CL:0001054`)
- **ISM readout**: `DNASE` track `CL:0001054 DNase-seq` (plotted biosample)
- **ISM peak 15-bp sequence** (centered at 1-based `113422191`): `ATAAGTTCCCTTTTC`
- Track overlay: `dissect_ccre_PLS_promoter_39_tracks.png`
- ISM SeqLogo: `dissect_ccre_PLS_promoter_39_ism.png`

### `ccre_PLS_promoter_41` (`chr22:38034345-38034469:+:MIRb`)
- **Evidence**: exploratory tail-model candidate (tss_promoter,histone_marks,gene_expression,chromatin_accessibility) | empirical q = `0.0849` | tail-model q = `0.0228`
- **Top functionality**: `tss_promoter` | **Plotted biosample**: `K562` (`EFO:0002067`)
- **ISM readout**: `CAGE` track `hCAGE EFO:0002067` (plotted biosample)
- **ISM peak 15-bp sequence** (centered at 1-based `38034423`): `AACCCTTCTCTGGGC`
- Track overlay: `dissect_ccre_PLS_promoter_41_tracks.png`
- ISM SeqLogo: `dissect_ccre_PLS_promoter_41_ism.png`

### `ccre_PLS_promoter_203` (`chr4:1136282-1136406:-:MIR`)
- **Evidence**: exploratory tail-model candidate (gene_expression,tss_promoter,histone_marks,chromatin_accessibility) | empirical q = `0.0849` | tail-model q = `0.0228`
- **Top functionality**: `gene_expression` | **Plotted biosample**: `small intestine` (`UBERON:0002108`)
- **ISM readout**: `DNASE` track `UBERON:0002108 DNase-seq` (plotted biosample)
- **ISM peak 15-bp sequence** (centered at 1-based `1136317`): `ACAGACTCAGTCACC`
- Track overlay: `dissect_ccre_PLS_promoter_203_tracks.png`
- ISM SeqLogo: `dissect_ccre_PLS_promoter_203_ism.png`

## 4b. AlphaGenome v2 follow-up

Returned scores for 40 of 40 selected copies. See `stage3_coverage.tsv` for evidence labels and missing results. The single-seed follow-up uses the leading v1 tissue where supported or a fallback from the same functionality. Feature counts vary by output, and there are no v2 controls. These maxima are exploratory. Full results are in `stage3_v2_followup.tsv`.

| pilot_label                        | repName   | evidence               | biosample_name         | condition_curie   | condition_is_top_v1_tissue   | v2_output_type     |   v2_best_raw_score |   v2_n_features_scored | v2_top_target   |
|:-----------------------------------|:----------|:-----------------------|:-----------------------|:------------------|:-----------------------------|:-------------------|--------------------:|-----------------------:|:----------------|
| young_hominid_lineage_specific_515 | L1PA2     | tail_model_exploratory | mesendoderm            | NTR:0000856       | True                         | METHYLATION        |          -0.329268  |                     18 | CpG:87039604    |
| young_hominid_lineage_specific_515 | L1PA2     | tail_model_exploratory | mesendoderm            | NTR:0000856       | True                         | SC_ATAC            |          -2.08535   |                      5 |                 |
| young_hominid_lineage_specific_515 | L1PA2     | tail_model_exploratory | mesendoderm            | NTR:0000856       | True                         | SC_GENE_EXPRESSION |          -2.30619   |                    119 | GRM3-AS1        |
| young_hominid_lineage_specific_515 | L1PA2     | tail_model_exploratory | mesendoderm            | NTR:0000856       | True                         | RNA_SEQ            |          -2.10674   |                     85 | ENSG00000231255 |
| young_hominid_lineage_specific_515 | L1PA2     | tail_model_exploratory | mesendoderm            | NTR:0000856       | True                         | CAGE               |          -1.10981   |                      4 |                 |
| young_hominid_lineage_specific_515 | L1PA2     | tail_model_exploratory | mesendoderm            | NTR:0000856       | True                         | ATAC               |          -1.7171    |                      2 |                 |
| young_hominid_lineage_specific_515 | L1PA2     | tail_model_exploratory | mesendoderm            | NTR:0000856       | True                         | DNASE              |          -2.14569   |                      2 |                 |
| young_hominid_lineage_specific_515 | L1PA2     | tail_model_exploratory | mesendoderm            | NTR:0000856       | True                         | CHIP_TF            |          -3.87399   |                    911 | POLR2G          |
| young_hominid_lineage_specific_515 | L1PA2     | tail_model_exploratory | mesendoderm            | NTR:0000856       | True                         | CHIP_HISTONE       |          -2.05887   |                     43 | H3K27ac         |
| young_hominid_lineage_specific_515 | L1PA2     | tail_model_exploratory | mesendoderm            | NTR:0000856       | True                         | SPLICE_SITES       |           0.826011  |                      2 | ELAPOR2         |
| ccre_PLS_promoter_143              | MIR3      | tail_model_exploratory | GM12878                | EFO:0002784       | True                         | METHYLATION        |           2.08405   |                     28 | CpG:174874459   |
| ccre_PLS_promoter_143              | MIR3      | tail_model_exploratory | GM12878                | EFO:0002784       | True                         | SC_ATAC            |          -2.08693   |                      5 |                 |
| ccre_PLS_promoter_143              | MIR3      | tail_model_exploratory | GM12878                | EFO:0002784       | True                         | SC_GENE_EXPRESSION |          -0.147052  |                    147 | ENSG00000237249 |
| ccre_PLS_promoter_143              | MIR3      | tail_model_exploratory | GM12878                | EFO:0002784       | True                         | RNA_SEQ            |          -0.121065  |                    105 | ENSG00000237249 |
| ccre_PLS_promoter_143              | MIR3      | tail_model_exploratory | GM12878                | EFO:0002784       | True                         | CAGE               |          -5.50267   |                      4 |                 |
| ccre_PLS_promoter_143              | MIR3      | tail_model_exploratory | GM12878                | EFO:0002784       | True                         | ATAC               |          -2.8111    |                      2 |                 |
| ccre_PLS_promoter_143              | MIR3      | tail_model_exploratory | GM12878                | EFO:0002784       | True                         | DNASE              |          -2.56475   |                      2 |                 |
| ccre_PLS_promoter_143              | MIR3      | tail_model_exploratory | GM12878                | EFO:0002784       | True                         | CHIP_TF            |          -1.70199   |                    911 | SAP130          |
| ccre_PLS_promoter_143              | MIR3      | tail_model_exploratory | GM12878                | EFO:0002784       | True                         | CHIP_HISTONE       |          -1.99421   |                     43 | H3K4me3         |
| ccre_PLS_promoter_143              | MIR3      | tail_model_exploratory | GM12878                | EFO:0002784       | True                         | SPLICE_SITES       |           0.539661  |                      2 | RABGAP1L        |
| ccre_pELS_proximal_enhancer_359    | AluSg     | tail_model_exploratory | placenta               | UBERON:0001987    | True                         | METHYLATION        |           2.65426   |                     24 | CpG:31929760    |
| ccre_pELS_proximal_enhancer_359    | AluSg     | tail_model_exploratory | placenta               | UBERON:0001987    | True                         | SC_ATAC            |          -2.6089    |                      5 |                 |
| ccre_pELS_proximal_enhancer_359    | AluSg     | tail_model_exploratory | placenta               | UBERON:0001987    | True                         | SC_GENE_EXPRESSION |          -0.315114  |                    847 | C2              |
| ccre_pELS_proximal_enhancer_359    | AluSg     | tail_model_exploratory | placenta               | UBERON:0001987    | True                         | RNA_SEQ            |          -0.392845  |                    605 | C2              |
| ccre_pELS_proximal_enhancer_359    | AluSg     | tail_model_exploratory | placenta               | UBERON:0001987    | True                         | CAGE               |          -0.170589  |                      4 |                 |
| ccre_pELS_proximal_enhancer_359    | AluSg     | tail_model_exploratory | placenta               | UBERON:0001987    | True                         | ATAC               |          -2.41932   |                      2 |                 |
| ccre_pELS_proximal_enhancer_359    | AluSg     | tail_model_exploratory | placenta               | UBERON:0001987    | True                         | DNASE              |          -4.60207   |                      2 |                 |
| ccre_pELS_proximal_enhancer_359    | AluSg     | tail_model_exploratory | placenta               | UBERON:0001987    | True                         | CHIP_TF            |          -2.05263   |                    911 | ZNF687          |
| ccre_pELS_proximal_enhancer_359    | AluSg     | tail_model_exploratory | placenta               | UBERON:0001987    | True                         | CHIP_HISTONE       |          -3.05201   |                     43 | H3K27ac         |
| ccre_pELS_proximal_enhancer_359    | AluSg     | tail_model_exploratory | placenta               | UBERON:0001987    | True                         | SPLICE_SITES       |           0.0134946 |                      4 | C2              |
| ccre_PLS_promoter_234              | MIRc      | tail_model_exploratory | heart                  | UBERON:0000948    | True                         | METHYLATION        |           0.166965  |                    124 | CpG:35757420    |
| ccre_PLS_promoter_234              | MIRc      | tail_model_exploratory | heart                  | UBERON:0000948    | True                         | SC_ATAC            |           0.240291  |                      5 |                 |
| ccre_PLS_promoter_234              | MIRc      | tail_model_exploratory | heart                  | UBERON:0000948    | True                         | SC_GENE_EXPRESSION |           0.629086  |                    637 | HSPB6           |
| ccre_PLS_promoter_234              | MIRc      | tail_model_exploratory | heart                  | UBERON:0000948    | True                         | RNA_SEQ            |           0.326778  |                    470 | HSPB6           |
| ccre_PLS_promoter_234              | MIRc      | tail_model_exploratory | heart                  | UBERON:0000948    | True                         | CAGE               |           0.638123  |                      4 |                 |
| ccre_PLS_promoter_234              | MIRc      | tail_model_exploratory | heart                  | UBERON:0000948    | True                         | ATAC               |           0.345543  |                      2 |                 |
| ccre_PLS_promoter_234              | MIRc      | tail_model_exploratory | heart                  | UBERON:0000948    | True                         | DNASE              |           0.42      |                      2 |                 |
| ccre_PLS_promoter_234              | MIRc      | tail_model_exploratory | heart                  | UBERON:0000948    | True                         | CHIP_TF            |           0.527865  |                    911 | CTCF            |
| ccre_PLS_promoter_234              | MIRc      | tail_model_exploratory | heart                  | UBERON:0000948    | True                         | CHIP_HISTONE       |          -0.377306  |                     43 | H3K4me1         |
| ccre_PLS_promoter_234              | MIRc      | tail_model_exploratory | heart                  | UBERON:0000948    | True                         | SPLICE_SITES       |           0.0667385 |                      2 | HSPB6           |
| ccre_PLS_promoter_201              | L1M5      | tail_model_exploratory | skeletal muscle tissue | UBERON:0001134    | True                         | METHYLATION        |           2.22738   |                     42 | CpG:32666291    |
| ccre_PLS_promoter_201              | L1M5      | tail_model_exploratory | skeletal muscle tissue | UBERON:0001134    | True                         | SC_ATAC            |          -2.29283   |                      5 |                 |
| ccre_PLS_promoter_201              | L1M5      | tail_model_exploratory | skeletal muscle tissue | UBERON:0001134    | True                         | SC_GENE_EXPRESSION |          -4.46303   |                    224 | ENSG00000267557 |
| ccre_PLS_promoter_201              | L1M5      | tail_model_exploratory | skeletal muscle tissue | UBERON:0001134    | True                         | RNA_SEQ            |          -1.59611   |                    165 | ENSG00000267557 |
| ccre_PLS_promoter_201              | L1M5      | tail_model_exploratory | skeletal muscle tissue | UBERON:0001134    | True                         | CAGE               |          -0.941784  |                      4 |                 |
| ccre_PLS_promoter_201              | L1M5      | tail_model_exploratory | skeletal muscle tissue | UBERON:0001134    | True                         | ATAC               |          -2.11699   |                      2 |                 |
| ccre_PLS_promoter_201              | L1M5      | tail_model_exploratory | skeletal muscle tissue | UBERON:0001134    | True                         | DNASE              |          -3.37547   |                      2 |                 |
| ccre_PLS_promoter_201              | L1M5      | tail_model_exploratory | skeletal muscle tissue | UBERON:0001134    | True                         | CHIP_TF            |          -2.44082   |                    911 | ZNF687          |
| ccre_PLS_promoter_201              | L1M5      | tail_model_exploratory | skeletal muscle tissue | UBERON:0001134    | True                         | CHIP_HISTONE       |          -5.26534   |                     43 | H3K27ac         |
| ccre_PLS_promoter_201              | L1M5      | tail_model_exploratory | skeletal muscle tissue | UBERON:0001134    | True                         | SPLICE_SITES       |           0.0383027 |                      2 | ANKRD27         |
| ccre_PLS_promoter_39               | MIRc      | tail_model_exploratory | venous blood           | UBERON:0013756    | False                        | METHYLATION        |           1.37455   |                     44 | CpG:113422113   |
| ccre_PLS_promoter_39               | MIRc      | tail_model_exploratory | venous blood           | UBERON:0013756    | False                        | SC_ATAC            |          -2.00257   |                      5 |                 |
| ccre_PLS_promoter_39               | MIRc      | tail_model_exploratory | venous blood           | UBERON:0013756    | False                        | SC_GENE_EXPRESSION |          -1.78298   |                    217 | SDSL            |
| ccre_PLS_promoter_39               | MIRc      | tail_model_exploratory | venous blood           | UBERON:0013756    | False                        | RNA_SEQ            |          -1.77517   |                    155 | SDSL            |
| ccre_PLS_promoter_39               | MIRc      | tail_model_exploratory | venous blood           | UBERON:0013756    | False                        | CAGE               |          -2.26062   |                      4 |                 |
| ccre_PLS_promoter_39               | MIRc      | tail_model_exploratory | venous blood           | UBERON:0013756    | False                        | ATAC               |          -2.35168   |                      2 |                 |
| ccre_PLS_promoter_39               | MIRc      | tail_model_exploratory | venous blood           | UBERON:0013756    | False                        | DNASE              |          -2.54736   |                      2 |                 |
| ccre_PLS_promoter_39               | MIRc      | tail_model_exploratory | venous blood           | UBERON:0013756    | False                        | CHIP_TF            |          -2.04813   |                    911 | POLR2G          |
| ccre_PLS_promoter_39               | MIRc      | tail_model_exploratory | venous blood           | UBERON:0013756    | False                        | CHIP_HISTONE       |          -1.77044   |                     43 | H3K27ac         |
| ccre_PLS_promoter_39               | MIRc      | tail_model_exploratory | venous blood           | UBERON:0013756    | False                        | SPLICE_SITES       |           0.0945516 |                      2 | SDS             |
| ccre_PLS_promoter_203              | MIR       | tail_model_exploratory | small intestine        | UBERON:0002108    | True                         | METHYLATION        |           0.609684  |                     24 | CpG:1136030     |
| ccre_PLS_promoter_203              | MIR       | tail_model_exploratory | small intestine        | UBERON:0002108    | True                         | SC_ATAC            |          -1.37186   |                      5 |                 |
| ccre_PLS_promoter_203              | MIR       | tail_model_exploratory | small intestine        | UBERON:0002108    | True                         | SC_GENE_EXPRESSION |          -1.69179   |                    294 | TMED11P         |
| ccre_PLS_promoter_203              | MIR       | tail_model_exploratory | small intestine        | UBERON:0002108    | True                         | RNA_SEQ            |          -2.09807   |                    210 | TMED11P         |
| ccre_PLS_promoter_203              | MIR       | tail_model_exploratory | small intestine        | UBERON:0002108    | True                         | CAGE               |          -2.38454   |                      4 |                 |
| ccre_PLS_promoter_203              | MIR       | tail_model_exploratory | small intestine        | UBERON:0002108    | True                         | ATAC               |          -1.50914   |                      2 |                 |
| ccre_PLS_promoter_203              | MIR       | tail_model_exploratory | small intestine        | UBERON:0002108    | True                         | DNASE              |          -2.26269   |                      2 |                 |
| ccre_PLS_promoter_203              | MIR       | tail_model_exploratory | small intestine        | UBERON:0002108    | True                         | CHIP_TF            |          -1.30883   |                    911 | POLR2AphosphoS5 |
| ccre_PLS_promoter_203              | MIR       | tail_model_exploratory | small intestine        | UBERON:0002108    | True                         | CHIP_HISTONE       |          -1.35463   |                     43 | H3K4me1         |
| ccre_PLS_promoter_41               | MIRb      | tail_model_exploratory | K562                   | EFO:0002067       | True                         | METHYLATION        |           2.27402   |                     68 | CpG:38034506    |
| ccre_PLS_promoter_41               | MIRb      | tail_model_exploratory | K562                   | EFO:0002067       | True                         | SC_ATAC            |          -1.56608   |                      5 |                 |
| ccre_PLS_promoter_41               | MIRb      | tail_model_exploratory | K562                   | EFO:0002067       | True                         | SC_GENE_EXPRESSION |          -1.83163   |                    392 | ENSG00000222044 |
| ccre_PLS_promoter_41               | MIRb      | tail_model_exploratory | K562                   | EFO:0002067       | True                         | RNA_SEQ            |          -1.14347   |                    285 | ENSG00000222044 |
| ccre_PLS_promoter_41               | MIRb      | tail_model_exploratory | K562                   | EFO:0002067       | True                         | CAGE               |          -0.58425   |                      4 |                 |
| ccre_PLS_promoter_41               | MIRb      | tail_model_exploratory | K562                   | EFO:0002067       | True                         | ATAC               |          -2.21748   |                      2 |                 |
| ccre_PLS_promoter_41               | MIRb      | tail_model_exploratory | K562                   | EFO:0002067       | True                         | DNASE              |          -3.65132   |                      2 |                 |
| ccre_PLS_promoter_41               | MIRb      | tail_model_exploratory | K562                   | EFO:0002067       | True                         | CHIP_TF            |          -4.96059   |                    911 | MAX             |
| ccre_PLS_promoter_41               | MIRb      | tail_model_exploratory | K562                   | EFO:0002067       | True                         | CHIP_HISTONE       |          -2.12829   |                     43 | H3K27ac         |
| ccre_PLS_promoter_41               | MIRb      | tail_model_exploratory | K562                   | EFO:0002067       | True                         | SPLICE_SITES       |           0.0117518 |                      2 | POLR2F          |
| ccre_CTCF_insulator_1972           | L1MD2     | tail_model_exploratory | WTC11                  | EFO:0009747       | True                         | METHYLATION        |          -0.225033  |                     14 | CpG:39806982    |

## 5. Genome-Wide Scale-Up Projections

Linear extrapolation from this run's median API latencies, assuming 4 concurrent requests and ignoring client-side overhead and throttling (measured wall time was about 2-3x higher).

| Genome-Wide Tier | Approx. Copies | Stage 1 (Atlas AVI) Est. Wall Time | Stage 2 (K=3) Est. Wall Time (if run on top 10%) |
|---|---:|---:|---:|
| Focused Subfamily / Gene-Panel Screen | 1,000 | ~0.0 h | ~0.0 h |
| High-Priority cCRE + Exonized TE Screen | 25,000 | ~1.2 h | ~1.0 h |
| Broad cCRE-Overlapping Genome-Wide Pool | 100,000 | ~4.7 h | ~4.1 h |
