# AlphaGenome Human Retrotransposon Regulatory Screen — Alu Genomewide Report

> **Research Use Only**: Generated with AlphaGenome (non-clinical research tool; terms at https://deepmind.google.com/science/alphagenome/). All findings reflect predicted molecular/regulatory effects.

## 1. Genome-Wide `hg38` Catalog Summary

- **Total canonical hg38 retrotransposon copies**: `4,021,033`
- **ENCODE cCRE-overlapping copies**: `1,269,530`
- **Young copies flagged for short-read mappability risk (divergence/subfamily proxy, not a mappability track)**: `44,520`
- **By TE class**: `{'LINE': 1516226, 'SINE': 1779233, 'Retroposon': 5397, 'LTR': 720177}`
- **By genomic compartment**: `{'intergenic_distal_500kb': 1006369, 'promoter_2kb': 433644, 'gene_desert': 350763, 'intergenic_proximal_50kb': 643103, 'exon_overlap': 98374, 'intronic': 1443348, 'utr_overlap': 45432}`

## 2. Cohort & Calibration Across All 8 Functionalities

- **Copies analysed**: `5003` (`1338` discovery, `3665` matched negative controls), all with exactly `K=3` shuffle seeds
- **Reference coverage** — 1338 / 1338 discoveries and 3665 / 3665 controls. The BH family contains 10704 copy × functionality comparisons.

- **Empirical screen at q ≤ 0.05** — 0 discovery copies. The empirical floor in a stratum with n controls is 1/(n+1).
- **Exploratory tail screen at q ≤ 0.05** — Copies flagged: 292. Tests flagged: 567. 883 tests strictly exceed every matched control.
- **Leave-one-out diagnostic** — 0 empirical and 70 tail-screen control copies. Tail call rate per test is 0.249%. This cannot estimate the false discovery fraction among selected copies.

**Interpretation.** These are model screens. Discovery selection can use the same model and cCRE enrichment. The controls lack cCRE overlap. Neither BH column establishes discovery FDR for selected loci, and the results do not estimate genome-wide prevalence. Unsupported copies have no empirical comparison.

### Methods

Each statistic is the largest eligible absolute mean over tracks. A retained track must replicate with consistent sign. Missing seed rows count as zero. Promoter, accessibility, TF and histone effects require a negative shuffled-minus-reference score. Splicing, 3D and polyadenylation use unsigned magnitudes.

Reference strata use repeat family, catalog compartment and perturbed length. At least 80 controls and a median length ratio within a factor of 1.25 are required. The magnitude filter assigns p = 1 before BH while the raw empirical ranks remain available. Exploratory extrapolation uses a pooled-shape Pareto tail beyond the largest control where supported, bounded below by 1/(20n).

Tissue counts use sign-consistent retained scores, including top-25 rows below the storage threshold. The run-wide biosample panel is a descriptive denominator. A missing cached score cannot establish absence of activity.

### Selection sensitivity

78 of 700 non-cCRE discoveries with Atlas data have at least 80 comparable controls on other chromosomes.
The separate `atlas_sensitivity.tsv` compares non-cCRE copies within family and compartment, length within a factor of 1.25 and maximum AVI within two Phred units. It excludes the focal chromosome. This diagnostic cannot reproduce selection on individual functionality maxima.

### Group contrasts

Two-sided stratified rank comparisons describe selection-associated shifts. The win probability counts ties as half. The chromosome range omits each chromosome in turn and is a sensitivity diagnostic. Strict maximum expectations use within-stratum label permutations with ties.

| functionality           | discovery_subset   |   leave_chrom_out_auc_min |   leave_chrom_out_auc_max |   n_discovery_tested |   n_controls |   prob_discovery_exceeds_control |   van_elteren_z |   van_elteren_p_two_sided |   frac_discovery_p_le_0.05 |   frac_controls_p_le_0.05 |   n_exceed_all_controls |   expected_exceed_all |   n_empirical_fdr_hits |   n_tail_model_candidates |         bh_q |
|:------------------------|:-------------------|--------------------------:|--------------------------:|---------------------:|-------------:|---------------------------------:|----------------:|--------------------------:|---------------------------:|--------------------------:|------------------------:|----------------------:|-----------------------:|--------------------------:|-------------:|
| chromatin_3d            | all                |                  0.620633 |                  0.639425 |                 1338 |         3665 |                           0.6265 |          14.191 |              1.0431e-45   |                     0.1637 |                    0.0469 |                      45 |                 10.46 |                      0 |                        20 | 2.27584e-45  |
| chromatin_3d            | cCRE               |                  0.675426 |                  0.694472 |                  638 |         3665 |                           0.6818 |          14.796 |              1.5532e-49   |                     0.2335 |                    0.0469 |                      35 |                  4.86 |                      0 |                        18 | 3.72768e-49  |
| chromatin_3d            | non_cCRE           |                  0.57016  |                  0.587995 |                  700 |         3665 |                           0.5762 |           6.624 |              3.49817e-11  |                     0.1    |                    0.0469 |                      10 |                  5.6  |                      0 |                         2 | 4.1978e-11   |
| chromatin_accessibility | all                |                  0.645423 |                  0.654819 |                 1338 |         3665 |                           0.6485 |          16.293 |              1.10307e-59  |                     0.225  |                    0.0469 |                     164 |                 10.46 |                      0 |                       141 | 5.29473e-59  |
| chromatin_accessibility | cCRE               |                  0.732228 |                  0.74671  |                  638 |         3665 |                           0.7371 |          19.649 |              5.86473e-86  |                     0.3605 |                    0.0469 |                     138 |                  4.86 |                      0 |                       123 | 4.69178e-85  |
| chromatin_accessibility | non_cCRE           |                  0.561208 |                  0.574126 |                  700 |         3665 |                           0.5678 |           5.685 |              1.30681e-08  |                     0.1014 |                    0.0469 |                      26 |                  5.6  |                      0 |                        18 | 1.42561e-08  |
| gene_expression         | all                |                  0.640489 |                  0.651655 |                 1338 |         3665 |                           0.6435 |          15.306 |              7.0148e-53   |                     0.1876 |                    0.0469 |                     105 |                 10.46 |                      0 |                        59 | 1.87061e-52  |
| gene_expression         | cCRE               |                  0.691707 |                  0.701836 |                  638 |         3665 |                           0.696  |          15.551 |              1.56392e-54  |                     0.2649 |                    0.0469 |                      79 |                  4.86 |                      0 |                        50 | 4.69177e-54  |
| gene_expression         | non_cCRE           |                  0.590236 |                  0.604771 |                  700 |         3665 |                           0.5957 |           7.886 |              3.13086e-15  |                     0.1171 |                    0.0469 |                      26 |                  5.6  |                      0 |                         9 | 4.42004e-15  |
| histone_marks           | all                |                  0.693112 |                  0.701829 |                 1338 |         3665 |                           0.6968 |          21.497 |              1.67352e-102 |                     0.2339 |                    0.0469 |                     150 |                 10.46 |                      0 |                       109 | 4.01645e-101 |
| histone_marks           | cCRE               |                  0.744161 |                  0.756387 |                  638 |         3665 |                           0.7516 |          20.036 |              2.68202e-89  |                     0.3166 |                    0.0469 |                     113 |                  4.86 |                      0 |                        90 | 3.21843e-88  |
| histone_marks           | non_cCRE           |                  0.643233 |                  0.652701 |                  700 |         3665 |                           0.647  |          12.616 |              1.71793e-36  |                     0.1586 |                    0.0469 |                      37 |                  5.6  |                      0 |                        19 | 3.17156e-36  |
| polyadenylation         | all                |                  0.550945 |                  0.559312 |                 1338 |         3665 |                           0.5543 |           6.926 |              4.32493e-12  |                     0.1383 |                    0.0357 |                      80 |                  9.56 |                      0 |                        34 | 5.76658e-12  |
| polyadenylation         | cCRE               |                  0.562411 |                  0.572375 |                  638 |         3665 |                           0.568  |           6.06  |              1.35735e-09  |                     0.1536 |                    0.0357 |                      44 |                  4.48 |                      0 |                        17 | 1.55126e-09  |
| polyadenylation         | non_cCRE           |                  0.537528 |                  0.550662 |                  700 |         3665 |                           0.5417 |           4.414 |              1.01411e-05  |                     0.1243 |                    0.0357 |                      36 |                  5.05 |                      0 |                        17 | 1.0582e-05   |
| splicing                | all                |                  0.604515 |                  0.615425 |                 1338 |         3665 |                           0.6092 |          12.365 |              4.05056e-35  |                     0.1428 |                    0.0333 |                      84 |                  7.58 |                      0 |                         8 | 6.94382e-35  |
| splicing                | cCRE               |                  0.617472 |                  0.628263 |                  638 |         3665 |                           0.622  |          10.337 |              4.81259e-25  |                     0.1317 |                    0.0333 |                      35 |                  3.74 |                      0 |                         1 | 7.70015e-25  |
| splicing                | non_cCRE           |                  0.59129  |                  0.612567 |                  700 |         3665 |                           0.5975 |           9.055 |              1.36975e-19  |                     0.1529 |                    0.0333 |                      49 |                  3.83 |                      0 |                         7 | 2.05463e-19  |
| tf_binding              | all                |                  0.613016 |                  0.622449 |                 1338 |         3665 |                           0.616  |          12.676 |              7.98965e-37  |                     0.1756 |                    0.0469 |                     129 |                 10.46 |                      0 |                        92 | 1.59793e-36  |
| tf_binding              | cCRE               |                  0.696399 |                  0.711658 |                  638 |         3665 |                           0.7011 |          15.961 |              2.37201e-57  |                     0.2806 |                    0.0469 |                     107 |                  4.86 |                      0 |                        80 | 9.31164e-57  |
| tf_binding              | non_cCRE           |                  0.531585 |                  0.546418 |                  700 |         3665 |                           0.5384 |           3.497 |              0.000471136  |                     0.08   |                    0.0469 |                      22 |                  5.6  |                      0 |                        12 | 0.000471136  |
| tss_promoter            | all                |                  0.632222 |                  0.642463 |                 1338 |         3665 |                           0.6389 |          15.953 |              2.7159e-57   |                     0.1943 |                    0.0469 |                     126 |                 10.46 |                      0 |                       104 | 9.31164e-57  |
| tss_promoter            | cCRE               |                  0.7027   |                  0.714545 |                  638 |         3665 |                           0.7088 |          18.273 |              1.35289e-74  |                     0.2915 |                    0.0469 |                     108 |                  4.86 |                      0 |                        90 | 8.11734e-74  |
| tss_promoter            | non_cCRE           |                  0.568609 |                  0.579465 |                  700 |         3665 |                           0.5752 |           6.801 |              1.0364e-11   |                     0.1057 |                    0.0469 |                      18 |                  5.6  |                      0 |                        14 | 1.30914e-11  |

### Ranked testable copies

| Rank | Label | Group | TE Subfamily | Class | Compartment | Top Functionality | Top Signed Δ | Rank score | Empirical q | Tail-model q (exploratory) | Top Tissue | Top Target / Gene | Stage 1 AVI Phred | Atlas Link |
|---:|---|---|---|---|---|---|---:|---:|---:|---:|---|---|---:|---|
| 1 | `M3_tier2_other_cCRE_prom_50253` | discovery_ccre_enhancer | `AluSz6` | SINE | intronic | `polyadenylation` | `+2.313` | `46.14` | `0.13` | `0.0203` | CD14-positive monocyte | `ENSG00000270299` | 24.6 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr20:660645:A%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 2 | `M3_tier2_other_cCRE_prom_182585` | discovery_ccre_enhancer | `AluYk3` | SINE | intergenic_proximal_50kb | `tss_promoter` | `-6.931` | `55.45` | `0.13` | `0.0203` | K562 | `` | 23.4 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr13:107913705:G%3EA&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 3 | `M1_tier4_PLS_pELS_41720` | discovery_ccre_enhancer | `AluJo` | SINE | promoter_2kb | `chromatin_accessibility` | `-6.808` | `54.46` | `0.13` | `0.0203` | EH | `` | 22.2 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr16:23538788:A%3ET&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 4 | `M3_tier2_other_cCRE_prom_150325` | discovery_ccre_enhancer | `AluY` | SINE | intronic | `tss_promoter` | `-8.056` | `64.45` | `0.13` | `0.0203` | K562 | `` | 24.7 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr13:23248452:G%3ET&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 5 | `M1_tier4_PLS_pELS_1357` | discovery_ccre_promoter | `AluYc` | SINE | promoter_2kb | `tss_promoter` | `-5.322` | `42.58` | `0.13` | `0.0203` | K562 | `` | 27.0 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr4:72038993:C%3EA&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 6 | `M1_tier4_PLS_pELS_10086` | discovery_ccre_promoter | `AluY` | SINE | exon_overlap | `tss_promoter` | `-8.920` | `71.36` | `0.13` | `0.0203` | K562 | `` | 29.4 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr13:83102396:G%3ET&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 7 | `M1_tier4_PLS_pELS_13160` | discovery_ccre_promoter | `AluY` | SINE | exon_overlap | `tss_promoter` | `-7.800` | `62.40` | `0.13` | `0.0203` | K562 | `` | 25.5 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr14:26843436:C%3EA&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 8 | `M1_tier4_PLS_pELS_31127` | discovery_ccre_promoter | `AluY` | SINE | exon_overlap | `tss_promoter` | `-7.644` | `61.15` | `0.13` | `0.0203` | K562 | `` | 24.6 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr16:8112769:G%3ET&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 9 | `M1_tier4_PLS_pELS_7434` | discovery_ccre_promoter | `AluY` | SINE | exon_overlap | `tss_promoter` | `-6.961` | `55.69` | `0.13` | `0.0203` | K562 | `` | 27.1 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr6:49950284:G%3ET&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 10 | `M1_tier4_PLS_pELS_29781` | discovery_ccre_enhancer | `AluY` | SINE | exon_overlap | `tss_promoter` | `-6.834` | `54.67` | `0.13` | `0.0203` | K562 | `` | 25.2 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr21:22209907:C%3EA&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 11 | `M3_tier2_other_cCRE_prom_219346` | discovery_ccre_enhancer | `AluSx` | SINE | intergenic_proximal_50kb | `chromatin_accessibility` | `-4.274` | `34.19` | `0.13` | `0.0203` | EH | `` | 21.7 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr13:19794405:C%3ET&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 12 | `M3_tier2_other_cCRE_prom_212323` | discovery_ccre_enhancer | `AluYm1` | SINE | intronic | `gene_expression` | `-1.936` | `38.39` | `0.13` | `0.0203` | K562 | `RNA5SP302` | 26.1 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr10:14677524:G%3EC&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 13 | `M1_tier4_PLS_pELS_30765` | discovery_ccre_promoter | `AluSx1` | SINE | promoter_2kb | `chromatin_accessibility` | `-4.781` | `37.84` | `0.13` | `0.0203` | HeLa-S3 | `` | 25.4 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr7:75772395:G%3EA&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 14 | `M1_tier4_PLS_pELS_26757` | discovery_ccre_enhancer | `AluY` | SINE | promoter_2kb | `chromatin_accessibility` | `-3.465` | `27.72` | `0.13` | `0.0203` | HCT116 | `` | 29.3 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr6:73224535:G%3EC&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 15 | `M1_tier4_PLS_pELS_1589` | discovery_ccre_enhancer | `AluSq2` | SINE | intronic | `chromatin_accessibility` | `-3.897` | `31.18` | `0.13` | `0.0203` | memory B cell | `` | 23.2 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr1:26315804:C%3ET&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 16 | `M3_tier2_other_cCRE_prom_83271` | discovery_ccre_enhancer | `AluY` | SINE | intergenic_distal_500kb | `histone_marks` | `-2.852` | `9.85` | `0.13` | `0.0203` | Panc1 | `H3K4me3` | 24.7 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr1:26637043:C%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 17 | `M3_tier2_other_cCRE_prom_260288` | discovery_ccre_enhancer | `AluSx3` | SINE | intergenic_distal_500kb | `gene_expression` | `-0.593` | `11.60` | `0.13` | `0.0203` | CD14-positive monocyte | `LINC01960` | 21.7 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr2:174032366:T%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 18 | `M3_tier2_other_cCRE_prom_328351` | discovery_ccre_enhancer | `AluY` | SINE | intergenic_distal_500kb | `tss_promoter` | `-5.975` | `47.80` | `0.13` | `0.0203` | K562 | `` | 23.9 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr7:145784895:G%3EA&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 19 | `M2_tier3_CTCF_exon_UTR_12298` | discovery_ccre_enhancer | `AluYe5` | SINE | utr_overlap | `tss_promoter` | `-6.785` | `54.28` | `0.13` | `0.0203` | K562 | `` | 29.8 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr12:15348703:C%3EA&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 20 | `M3_tier2_other_cCRE_prom_281892` | discovery_ccre_enhancer | `AluY` | SINE | gene_desert | `gene_expression` | `-5.116` | `102.07` | `0.138` | `0.0203` | K562 | `ENSG00000231136` | 24.2 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr21:22190694:C%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |

### Functionality Breakdown by Cohort Group (`negative_control` rows: controls called when tested against the other controls; `tau` is descriptive only)

| functionality           | pilot_group               |   n_tes |   n_testable |   n_passes_mag |   n_empirical_hits |   n_tail_model_hits |   n_exceed_all_controls |   median_abs_raw |   max_abs_raw |   median_tau |   empirical_p_cutoff |   tail_model_p_cutoff |   hit_rate |
|:------------------------|:--------------------------|--------:|-------------:|---------------:|-------------------:|--------------------:|------------------------:|-----------------:|--------------:|-------------:|---------------------:|----------------------:|-----------:|
| chromatin_3d            | discovery_ccre_enhancer   |     452 |          452 |             46 |                  0 |                  11 |                      23 |       0.011836   |     0.238461  |      0.38235 |                    0 |            0.00264592 |          0 |
| chromatin_3d            | discovery_ccre_insulator  |      32 |           32 |              8 |                  0 |                   4 |                       6 |       0.0131587  |     0.28965   |      0.40725 |                    0 |            0.00264592 |          0 |
| chromatin_3d            | discovery_ccre_other      |     101 |          101 |              7 |                  0 |                   2 |                       4 |       0.0121677  |     0.28345   |      0.3882  |                    0 |            0.00264592 |          0 |
| chromatin_3d            | discovery_ccre_promoter   |      36 |           36 |             10 |                  0 |                   1 |                       2 |       0.0165644  |     0.0573217 |      0.36845 |                    0 |            0.00264592 |          0 |
| chromatin_3d            | discovery_non_ccre_genome |     405 |          405 |              9 |                  0 |                   0 |                       3 |       0.0103246  |     0.0763306 |      0.3793  |                    0 |            0.00264592 |          0 |
| chromatin_3d            | discovery_novel_non_ccre  |     107 |          107 |              3 |                  0 |                   0 |                       4 |       0.0107078  |     0.0465309 |      0.3668  |                    0 |            0.00264592 |          0 |
| chromatin_3d            | discovery_splicing_exon   |      71 |           71 |              6 |                  0 |                   2 |                       3 |       0.0104757  |     0.0621227 |      0.3734  |                    0 |            0.00264592 |          0 |
| chromatin_3d            | discovery_utr_polyA       |     134 |          134 |              2 |                  0 |                   0 |                       0 |       0.0105021  |     0.0372607 |      0.3734  |                    0 |            0.00264592 |          0 |
| chromatin_3d            | negative_control          |    3665 |         3665 |             54 |                  0 |                  13 |                      27 |       0.00949169 |     0.117265  |      0.3687  |                    0 |            0.00264592 |          0 |
| chromatin_accessibility | discovery_ccre_enhancer   |     452 |          452 |            317 |                  0 |                  92 |                     106 |       0.695393   |     9.09903   |      0.9786  |                    0 |            0.00264592 |          0 |
| chromatin_accessibility | discovery_ccre_insulator  |      32 |           32 |             25 |                  0 |                   8 |                       9 |       0.902465   |     4.64334   |      0.9558  |                    0 |            0.00264592 |          0 |
| chromatin_accessibility | discovery_ccre_other      |     101 |          101 |             64 |                  0 |                   9 |                       9 |       0.459777   |     5.86726   |      0.9889  |                    0 |            0.00264592 |          0 |
| chromatin_accessibility | discovery_ccre_promoter   |      36 |           36 |             26 |                  0 |                  11 |                      11 |       1.17054    |     5.26509   |      0.9809  |                    0 |            0.00264592 |          0 |
| chromatin_accessibility | discovery_non_ccre_genome |     405 |          405 |            180 |                  0 |                  10 |                      14 |       0.178999   |     3.77012   |      0.98975 |                    0 |            0.00264592 |          0 |
| chromatin_accessibility | discovery_novel_non_ccre  |     107 |          107 |             51 |                  0 |                   6 |                      10 |       0.186451   |     3.36047   |      0.9867  |                    0 |            0.00264592 |          0 |
| chromatin_accessibility | discovery_splicing_exon   |      71 |           71 |             35 |                  0 |                   1 |                       1 |       0.247005   |     3.13079   |      0.9807  |                    0 |            0.00264592 |          0 |
| chromatin_accessibility | discovery_utr_polyA       |     134 |          134 |             63 |                  0 |                   4 |                       4 |       0.211525   |     2.78214   |      0.99085 |                    0 |            0.00264592 |          0 |
| chromatin_accessibility | negative_control          |    3665 |         3665 |           1285 |                  0 |                  12 |                      27 |       0.0783095  |     3.16955   |      0.99    |                    0 |            0.00264592 |          0 |
| gene_expression         | discovery_ccre_enhancer   |     452 |          452 |            215 |                  0 |                  33 |                      51 |       0.0888336  |     5.11628   |      0.957   |                    0 |            0.00264592 |          0 |
| gene_expression         | discovery_ccre_insulator  |      32 |           32 |              8 |                  0 |                   0 |                       1 |       0.0372963  |     1.35677   |      0.96695 |                    0 |            0.00264592 |          0 |
| gene_expression         | discovery_ccre_other      |     101 |          101 |             37 |                  0 |                   5 |                       9 |       0.0584672  |     2.11452   |      0.96835 |                    0 |            0.00264592 |          0 |
| gene_expression         | discovery_ccre_promoter   |      36 |           36 |             31 |                  0 |                  12 |                      17 |       1.45456    |     6.12535   |      0.92075 |                    0 |            0.00264592 |          0 |
| gene_expression         | discovery_non_ccre_genome |     405 |          405 |             59 |                  0 |                   7 |                      18 |       0.0255235  |     2.13202   |      0.9723  |                    0 |            0.00264592 |          0 |
| gene_expression         | discovery_novel_non_ccre  |     107 |          107 |             49 |                  0 |                   1 |                       5 |       0.0860957  |     1.7906    |      0.9563  |                    0 |            0.00264592 |          0 |
| gene_expression         | discovery_splicing_exon   |      71 |           71 |             37 |                  0 |                   1 |                       3 |       0.106307   |     7.40645   |      0.9476  |                    0 |            0.00264592 |          0 |
| gene_expression         | discovery_utr_polyA       |     134 |          134 |             72 |                  0 |                   0 |                       1 |       0.11984    |     1.8133    |      0.919   |                    0 |            0.00264592 |          0 |
| gene_expression         | negative_control          |    3665 |         3665 |            613 |                  0 |                  10 |                      27 |       0.023651   |     2.59352   |      0.972   |                    0 |            0.00264592 |          0 |
| histone_marks           | discovery_ccre_enhancer   |     452 |          452 |            369 |                  0 |                  70 |                      85 |       0.569941   |     6.99569   |      0.9375  |                    0 |            0.00264592 |          0 |
| histone_marks           | discovery_ccre_insulator  |      32 |           32 |             26 |                  0 |                   1 |                       2 |       0.718024   |     2.90983   |      0.94005 |                    0 |            0.00264592 |          0 |
| histone_marks           | discovery_ccre_other      |     101 |          101 |             74 |                  0 |                   6 |                      11 |       0.465251   |     4.14438   |      0.965   |                    0 |            0.00264592 |          0 |
| histone_marks           | discovery_ccre_promoter   |      36 |           36 |             30 |                  0 |                  12 |                      13 |       1.4681     |     5.43721   |      0.9455  |                    0 |            0.00264592 |          0 |
| histone_marks           | discovery_non_ccre_genome |     405 |          405 |            314 |                  0 |                   6 |                      18 |       0.428935   |     3.04866   |      0.9705  |                    0 |            0.00264592 |          0 |
| histone_marks           | discovery_novel_non_ccre  |     107 |          107 |             77 |                  0 |                  13 |                      17 |       0.363984   |     4.19371   |      0.96685 |                    0 |            0.00264592 |          0 |
| histone_marks           | discovery_splicing_exon   |      71 |           71 |             53 |                  0 |                   0 |                       0 |       0.410682   |     1.45712   |      0.9536  |                    0 |            0.00264592 |          0 |
| histone_marks           | discovery_utr_polyA       |     134 |          134 |             84 |                  0 |                   1 |                       4 |       0.331788   |     3.88464   |      0.9586  |                    0 |            0.00264592 |          0 |
| histone_marks           | negative_control          |    3665 |         3665 |           1868 |                  0 |                   9 |                      27 |       0.254183   |     2.94094   |      0.9733  |                    0 |            0.00264592 |          0 |
| polyadenylation         | discovery_ccre_enhancer   |     452 |          452 |             82 |                  0 |                  16 |                      40 |       0.00868562 |     5.82202   |      0.9648  |                    0 |            0.00264592 |          0 |
| polyadenylation         | discovery_ccre_insulator  |      32 |           32 |              2 |                  0 |                   0 |                       0 |       0.00159771 |     1.94093   |      0.9686  |                    0 |            0.00264592 |          0 |
| polyadenylation         | discovery_ccre_other      |     101 |          101 |              4 |                  0 |                   1 |                       1 |       0          |     0.963195  |      0.9691  |                    0 |            0.00264592 |          0 |
| polyadenylation         | discovery_ccre_promoter   |      36 |           36 |              2 |                  0 |                   0 |                       1 |       0          |     4.42543   |      0.959   |                    0 |            0.00264592 |          0 |
| polyadenylation         | discovery_non_ccre_genome |     405 |          405 |             28 |                  0 |                  12 |                      16 |       0          |     5.0373    |      0.9693  |                    0 |            0.00264592 |          0 |
| polyadenylation         | discovery_novel_non_ccre  |     107 |          107 |             10 |                  0 |                   3 |                       4 |       0.00118696 |     1.91496   |      0.9665  |                    0 |            0.00264592 |          0 |
| polyadenylation         | discovery_splicing_exon   |      71 |           71 |             12 |                  0 |                   2 |                       3 |       0.00555096 |     5.21278   |      0.9667  |                    0 |            0.00264592 |          0 |
| polyadenylation         | discovery_utr_polyA       |     134 |          134 |             55 |                  0 |                   0 |                      15 |       0.0393917  |     6.32165   |      0.80015 |                    0 |            0.00264592 |          0 |
| polyadenylation         | negative_control          |    3665 |         3665 |             95 |                  0 |                   9 |                      24 |       0          |     2.66655   |      0.9711  |                    0 |            0.00264592 |          0 |
| splicing                | discovery_ccre_enhancer   |     452 |          452 |            264 |                  0 |                   0 |                      31 |       0.215098   |     9.61719   |      0.4423  |                    0 |            0.00264592 |          0 |
| splicing                | discovery_ccre_insulator  |      32 |           32 |             13 |                  0 |                   0 |                       0 |       0.0428034  |     5.48177   |      0.6159  |                    0 |            0.00264592 |          0 |
| splicing                | discovery_ccre_other      |     101 |          101 |             43 |                  0 |                   1 |                       1 |       0.0656942  |     5.73307   |      0.6752  |                    0 |            0.00264592 |          0 |
| splicing                | discovery_ccre_promoter   |      36 |           36 |             14 |                  0 |                   0 |                       2 |       0          |     5.13151   |      0.4592  |                    0 |            0.00264592 |          0 |
| splicing                | discovery_non_ccre_genome |     405 |          405 |            130 |                  0 |                   3 |                      13 |       0          |     8.4349    |      0.4769  |                    0 |            0.00264592 |          0 |
| splicing                | discovery_novel_non_ccre  |     107 |          107 |             60 |                  0 |                   4 |                       7 |       0.140625   |    10.1198    |      0.4186  |                    0 |            0.00264592 |          0 |
| splicing                | discovery_splicing_exon   |      71 |           71 |             54 |                  0 |                   0 |                      11 |       1.37199    |     7.80599   |      0.3492  |                    0 |            0.00264592 |          0 |
| splicing                | discovery_utr_polyA       |     134 |          134 |            113 |                  0 |                   0 |                      19 |       1.38232    |    10.1406    |      0.3875  |                    0 |            0.00264592 |          0 |
| splicing                | negative_control          |    3665 |         3665 |           1220 |                  0 |                   1 |                      18 |       0.0348409  |     7.31576   |      0.796   |                    0 |            0.00264592 |          0 |
| tf_binding              | discovery_ccre_enhancer   |     452 |          452 |            438 |                  0 |                  51 |                      70 |       0.999363   |     6.25907   |      0.97315 |                    0 |            0.00264592 |          0 |
| tf_binding              | discovery_ccre_insulator  |      32 |           32 |             32 |                  0 |                   6 |                       7 |       1.46973    |     6.24142   |      0.86595 |                    0 |            0.00264592 |          0 |
| tf_binding              | discovery_ccre_other      |     101 |          101 |             95 |                  0 |                   9 |                      11 |       0.87735    |     7.00892   |      0.9804  |                    0 |            0.00264592 |          0 |
| tf_binding              | discovery_ccre_promoter   |      36 |           36 |             36 |                  0 |                  13 |                      17 |       1.89141    |     6.81991   |      0.9823  |                    0 |            0.00264592 |          0 |
| tf_binding              | discovery_non_ccre_genome |     405 |          405 |            373 |                  0 |                   8 |                      13 |       0.714374   |     5.14585   |      0.98015 |                    0 |            0.00264592 |          0 |
| tf_binding              | discovery_novel_non_ccre  |     107 |          107 |             85 |                  0 |                   4 |                       7 |       0.71107    |     4.37736   |      0.98025 |                    0 |            0.00264592 |          0 |
| tf_binding              | discovery_splicing_exon   |      71 |           71 |             67 |                  0 |                   0 |                       0 |       0.812727   |     2.36238   |      0.9794  |                    0 |            0.00264592 |          0 |
| tf_binding              | discovery_utr_polyA       |     134 |          134 |            119 |                  0 |                   1 |                       4 |       0.629789   |     4.07573   |      0.9785  |                    0 |            0.00264592 |          0 |
| tf_binding              | negative_control          |    3665 |         3665 |           3272 |                  0 |                   8 |                      27 |       0.606792   |     3.85668   |      0.9804  |                    0 |            0.00264592 |          0 |
| tss_promoter            | discovery_ccre_enhancer   |     452 |          452 |            262 |                  0 |                  66 |                      80 |       0.413852   |     8.05583   |      0.9875  |                    0 |            0.00264592 |          0 |
| tss_promoter            | discovery_ccre_insulator  |      32 |           32 |             19 |                  0 |                   0 |                       2 |       0.290154   |     2.22016   |      0.9832  |                    0 |            0.00264592 |          0 |
| tss_promoter            | discovery_ccre_other      |     101 |          101 |             41 |                  0 |                   8 |                       9 |       0.110783   |     6.77328   |      0.9947  |                    0 |            0.00264592 |          0 |
| tss_promoter            | discovery_ccre_promoter   |      36 |           36 |             25 |                  0 |                  15 |                      16 |       2.0222     |     8.92001   |      0.9924  |                    0 |            0.00264592 |          0 |
| tss_promoter            | discovery_non_ccre_genome |     405 |          405 |            139 |                  0 |                   5 |                       6 |       0          |     6.05478   |      0.9942  |                    0 |            0.00264592 |          0 |
| tss_promoter            | discovery_novel_non_ccre  |     107 |          107 |             34 |                  0 |                   0 |                       2 |       0          |     2.66469   |      0.9966  |                    0 |            0.00264592 |          0 |
| tss_promoter            | discovery_splicing_exon   |      71 |           71 |             30 |                  0 |                   5 |                       5 |       0.171567   |     3.75309   |      0.9933  |                    0 |            0.00264592 |          0 |
| tss_promoter            | discovery_utr_polyA       |     134 |          134 |             51 |                  0 |                   5 |                       6 |       0.094721   |     4.50742   |      0.9823  |                    0 |            0.00264592 |          0 |
| tss_promoter            | negative_control          |    3665 |         3665 |            809 |                  0 |                  11 |                      27 |       0          |     4.0545    |      0.9928  |                    0 |            0.00264592 |          0 |

### Tissue × Functionality Combinations Among Called Copies (empirical and tail screens)

| biosample_name                 | ontology_curie   | biosample_type   | functionality           |   n_candidate_tes |   mean_abs_raw |   max_abs_raw |   max_empirical_z |
|:-------------------------------|:-----------------|:-----------------|:------------------------|------------------:|---------------:|--------------:|------------------:|
| K562                           | EFO:0002067      | cell_line        | tss_promoter            |                67 |        4.77312 |       8.92001 |           71.3601 |
| K562                           | EFO:0002067      | cell_line        | tf_binding              |                56 |        3.72509 |       6.81991 |           19.3808 |
| MG63                           | EFO:0002234      | cell_line        | chromatin_accessibility |                38 |        4.15513 |       8.03253 |           64.2602 |
| EH                             | EFO:0007748      | cell_line        | chromatin_accessibility |                35 |        4.50878 |       9.09903 |           72.7922 |
| fibroblast of dermis           | CL:0002551       | primary_cell     | chromatin_accessibility |                35 |        4.35915 |       8.35813 |           66.865  |
| amniotic epithelial cell       | CL:0002536       | primary_cell     | chromatin_accessibility |                32 |        3.99067 |       7.6567  |           61.2536 |
| GM23248                        | EFO:0005723      | cell_line        | chromatin_accessibility |                31 |        4.34027 |       8.65891 |           69.2713 |
| K562                           | EFO:0002067      | cell_line        | histone_marks           |                31 |        3.24218 |       5.43721 |           25.479  |
| GM04504                        | CLO:0018812      | cell_line        | chromatin_accessibility |                30 |        4.40057 |       8.69249 |           69.5399 |
| stromal cell of bone marrow    | CL:0010001       | primary_cell     | chromatin_accessibility |                30 |        4.27754 |       8.56063 |           68.485  |
| fibroblast of mammary gland    | CL:0002555       | primary_cell     | chromatin_accessibility |                30 |        4.3524  |       8.50671 |           68.0537 |
| choroid plexus epithelial cell | CL:0000706       | primary_cell     | chromatin_accessibility |                30 |        3.86426 |       7.74966 |           61.9973 |
| K562                           | EFO:0002067      | cell_line        | chromatin_accessibility |                30 |        3.41535 |       5.91405 |           47.3124 |
| AG10803                        | CLO:0021511      | cell_line        | chromatin_accessibility |                29 |        3.99264 |       7.70534 |           61.6427 |
| skeletal muscle myoblast       | CL:0000515       | primary_cell     | chromatin_accessibility |                29 |        3.87656 |       6.76184 |           54.0947 |
| M059J                          | EFO:0005697      | cell_line        | chromatin_accessibility |                28 |        4.13729 |       8.31774 |           66.542  |
| foreskin fibroblast            | CL:1001608       | primary_cell     | chromatin_accessibility |                28 |        4.01747 |       7.94718 |           63.5774 |
| GM04503                        | CLO:0018813      | cell_line        | chromatin_accessibility |                28 |        3.77305 |       7.92315 |           63.3852 |
| LHCN-M2                        | EFO:0005714      | cell_line        | chromatin_accessibility |                28 |        4.17365 |       7.39471 |           59.1577 |
| fibroblast of skin of back     | CL:0011022       | primary_cell     | chromatin_accessibility |                27 |        4.10259 |       8.93246 |           71.4597 |
| fibroblast of skin of scalp    | NTR:0000524      | primary_cell     | chromatin_accessibility |                27 |        4.04189 |       8.12604 |           65.0083 |
| cardiac fibroblast             | CL:0002548       | primary_cell     | chromatin_accessibility |                27 |        4.01109 |       8.09296 |           64.7437 |
| RPMI7951                       | EFO:0005712      | cell_line        | chromatin_accessibility |                27 |        4.01348 |       7.79575 |           62.366  |
| iris pigment epithelial cell   | CL:0002565       | primary_cell     | chromatin_accessibility |                26 |        3.80111 |       7.69819 |           61.5855 |
| skeletal muscle cell           | CL:0000188       | primary_cell     | chromatin_accessibility |                26 |        4.06629 |       7.64859 |           61.1887 |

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

### `M3_tier2_other_cCRE_prom_50253` (`chr20:660479-660649:+:AluSz6`)
- **Evidence**: exploratory tail-model candidate (polyadenylation,tss_promoter,chromatin_accessibility,gene_expression,tf_binding,histone_marks) | empirical q = `0.13` | tail-model q = `0.0203`
- **Top functionality**: `polyadenylation` | **Plotted biosample**: `CD14-positive monocyte` (`CL:0001054`)
- **ISM readout**: `DNASE` track `CL:0001054 DNase-seq` (plotted biosample)
- **ISM peak 15-bp sequence** (centered at 1-based `660615`): `GACACAGCAAGACTC`
- Track overlay: `dissect_M3_tier2_other_cCRE_prom_50253_tracks.png`
- ISM SeqLogo: `dissect_M3_tier2_other_cCRE_prom_50253_ism.png`

### `M3_tier2_other_cCRE_prom_182585` (`chr13:107913491-107913798:+:AluYk3`)
- **Evidence**: exploratory tail-model candidate (tss_promoter,histone_marks,tf_binding,chromatin_accessibility,gene_expression) | empirical q = `0.13` | tail-model q = `0.0203`
- **Top functionality**: `tss_promoter` | **Plotted biosample**: `K562` (`EFO:0002067`)
- **ISM readout**: `CAGE` track `hCAGE EFO:0002067` (plotted biosample)
- **ISM peak 15-bp sequence** (centered at 1-based `107913701`): `CCCGGGAGGCGGAGC`
- Track overlay: `dissect_M3_tier2_other_cCRE_prom_182585_tracks.png`
- ISM SeqLogo: `dissect_M3_tier2_other_cCRE_prom_182585_ism.png`

### `M1_tier4_PLS_pELS_41720` (`chr16:23538576-23538863:+:AluJo`)
- **Evidence**: exploratory tail-model candidate (chromatin_accessibility,tss_promoter,histone_marks,tf_binding,chromatin_3d) | empirical q = `0.13` | tail-model q = `0.0203`
- **Top functionality**: `chromatin_accessibility` | **Plotted biosample**: `EH` (`EFO:0007748`)
- **ISM readout**: `DNASE` track `EFO:0007748 DNase-seq` (plotted biosample)
- **ISM peak 15-bp sequence** (centered at 1-based `23538807`): `TGGTGAGTCATGATT`
- Track overlay: `dissect_M1_tier4_PLS_pELS_41720_tracks.png`
- ISM SeqLogo: `dissect_M1_tier4_PLS_pELS_41720_ism.png`

### `M3_tier2_other_cCRE_prom_212323` (`chr10:14677339-14677645:+:AluYm1`)
- **Evidence**: exploratory tail-model candidate (gene_expression,tf_binding,histone_marks,chromatin_3d,tss_promoter) | empirical q = `0.13` | tail-model q = `0.0203`
- **Top functionality**: `gene_expression` | **Plotted biosample**: `K562` (`EFO:0002067`)
- **ISM readout**: `DNASE` track `EFO:0002067 DNase-seq` (plotted biosample)
- **ISM peak 15-bp sequence** (centered at 1-based `14677524`): `AGGCTGAGGCAGGAG`
- Track overlay: `dissect_M3_tier2_other_cCRE_prom_212323_tracks.png`
- ISM SeqLogo: `dissect_M3_tier2_other_cCRE_prom_212323_ism.png`

### `M3_tier2_other_cCRE_prom_83271` (`chr1:26636878-26637170:-:AluY`)
- **Evidence**: exploratory tail-model candidate (histone_marks,tf_binding,tss_promoter,gene_expression,chromatin_accessibility) | empirical q = `0.13` | tail-model q = `0.0203`
- **Top functionality**: `histone_marks` | **Plotted biosample**: `Panc1` (`EFO:0002713`)
- **ISM readout**: `DNASE` track `EFO:0002713 DNase-seq` (plotted biosample)
- **ISM peak 15-bp sequence** (centered at 1-based `26637030`): `GCACCCGCCACCATG`
- Track overlay: `dissect_M3_tier2_other_cCRE_prom_83271_tracks.png`
- ISM SeqLogo: `dissect_M3_tier2_other_cCRE_prom_83271_ism.png`

### `M1_tier4_PLS_pELS_40726` (`chr6:152875793-152876094:+:AluY`)
- **Evidence**: exploratory tail-model candidate (tf_binding,tss_promoter,histone_marks,gene_expression) | empirical q = `0.13` | tail-model q = `0.0203`
- **Top functionality**: `tf_binding` | **Plotted biosample**: `K562` (`EFO:0002067`)
- **ISM readout**: `DNASE` track `EFO:0002067 DNase-seq` (plotted biosample)
- **ISM peak 15-bp sequence** (centered at 1-based `152875976`): `AGGCTGAGGCAGGAA`
- Track overlay: `dissect_M1_tier4_PLS_pELS_40726_tracks.png`
- ISM SeqLogo: `dissect_M1_tier4_PLS_pELS_40726_ism.png`

### `M3_tier2_other_cCRE_prom_248056` (`chr19:52237933-52238076:-:FRAM`)
- **Evidence**: exploratory tail-model candidate (chromatin_3d,chromatin_accessibility,tf_binding) | empirical q = `0.13` | tail-model q = `0.0203`
- **Top functionality**: `chromatin_3d` | **Plotted biosample**: `HFFc6` (`EFO:0009318`)
- **ISM readout**: `DNASE` track `EFO:0009318 DNase-seq` (plotted biosample)
- **ISM peak 15-bp sequence** (centered at 1-based `52237975`): `ACCCAGTGGCGATCA`
- Track overlay: `dissect_M3_tier2_other_cCRE_prom_248056_tracks.png`
- ISM SeqLogo: `dissect_M3_tier2_other_cCRE_prom_248056_ism.png`

### `M3_tier2_other_cCRE_prom_80428` (`chr10:70210767-70211062:-:AluY`)
- **Evidence**: exploratory tail-model candidate (splicing) | empirical q = `0.13` | tail-model q = `0.0321`
- **Top functionality**: `splicing` | **Plotted biosample**: `transverse colon` (`UBERON:0001157`)
- **ISM readout**: `SPLICE_SITES` track `donor` (plotted biosample has no track for this output; strongest track across all biosamples used)
- **ISM peak 15-bp sequence** (centered at 1-based `70210993`): `ATCTCCTGACCTCAT`
- Track overlay: `dissect_M3_tier2_other_cCRE_prom_80428_tracks.png`
- ISM SeqLogo: `dissect_M3_tier2_other_cCRE_prom_80428_ism.png`

## 4b. AlphaGenome v2 follow-up

Returned scores for 40 of 40 selected copies. See `stage3_coverage.tsv` for evidence labels and missing results. The single-seed follow-up uses the leading v1 tissue where supported or a fallback from the same functionality. Feature counts vary by output, and there are no v2 controls. These maxima are exploratory. Full results are in `stage3_v2_followup.tsv`.

| pilot_label                     | repName   | evidence               | biosample_name   | condition_curie   | condition_is_top_v1_tissue   | v2_output_type     |   v2_best_raw_score |   v2_n_features_scored | v2_top_target   |
|:--------------------------------|:----------|:-----------------------|:-----------------|:------------------|:-----------------------------|:-------------------|--------------------:|-----------------------:|:----------------|
| M3_tier2_other_cCRE_prom_182585 | AluYk3    | tail_model_exploratory | K562             | EFO:0002067       | True                         | METHYLATION        |          1.6673     |                     32 | CpG:107913855   |
| M3_tier2_other_cCRE_prom_182585 | AluYk3    | tail_model_exploratory | K562             | EFO:0002067       | True                         | SC_ATAC            |         -4.60124    |                      5 |                 |
| M3_tier2_other_cCRE_prom_182585 | AluYk3    | tail_model_exploratory | K562             | EFO:0002067       | True                         | SC_GENE_EXPRESSION |         -0.926065   |                     77 | ENSG00000274718 |
| M3_tier2_other_cCRE_prom_182585 | AluYk3    | tail_model_exploratory | K562             | EFO:0002067       | True                         | RNA_SEQ            |         -1.93616    |                     60 | ENSG00000274718 |
| M3_tier2_other_cCRE_prom_182585 | AluYk3    | tail_model_exploratory | K562             | EFO:0002067       | True                         | CAGE               |         -2.7936     |                      4 |                 |
| M3_tier2_other_cCRE_prom_182585 | AluYk3    | tail_model_exploratory | K562             | EFO:0002067       | True                         | ATAC               |         -3.91436    |                      2 |                 |
| M3_tier2_other_cCRE_prom_182585 | AluYk3    | tail_model_exploratory | K562             | EFO:0002067       | True                         | DNASE              |         -4.20469    |                      2 |                 |
| M3_tier2_other_cCRE_prom_182585 | AluYk3    | tail_model_exploratory | K562             | EFO:0002067       | True                         | CHIP_TF            |         -5.24893    |                    911 | POLR2G          |
| M3_tier2_other_cCRE_prom_182585 | AluYk3    | tail_model_exploratory | K562             | EFO:0002067       | True                         | CHIP_HISTONE       |         -4.86259    |                     43 | H3K4me3         |
| M1_tier4_PLS_pELS_41720         | AluJo     | tail_model_exploratory | EH               | EFO:0007748       | True                         | METHYLATION        |         -0.250883   |                     22 | CpG:23538357    |
| M1_tier4_PLS_pELS_41720         | AluJo     | tail_model_exploratory | EH               | EFO:0007748       | True                         | SC_ATAC            |         -3.29322    |                      5 |                 |
| M1_tier4_PLS_pELS_41720         | AluJo     | tail_model_exploratory | EH               | EFO:0007748       | True                         | SC_GENE_EXPRESSION |          0.0591044  |                    224 | SUB1P4          |
| M1_tier4_PLS_pELS_41720         | AluJo     | tail_model_exploratory | EH               | EFO:0007748       | True                         | RNA_SEQ            |         -0.0547113  |                    165 | GGA2            |
| M1_tier4_PLS_pELS_41720         | AluJo     | tail_model_exploratory | EH               | EFO:0007748       | True                         | CAGE               |         -0.19066    |                      4 |                 |
| M1_tier4_PLS_pELS_41720         | AluJo     | tail_model_exploratory | EH               | EFO:0007748       | True                         | ATAC               |         -3.3566     |                      2 |                 |
| M1_tier4_PLS_pELS_41720         | AluJo     | tail_model_exploratory | EH               | EFO:0007748       | True                         | DNASE              |         -6.09473    |                      2 |                 |
| M1_tier4_PLS_pELS_41720         | AluJo     | tail_model_exploratory | EH               | EFO:0007748       | True                         | CHIP_TF            |         -1.79416    |                    911 | ZNF687          |
| M1_tier4_PLS_pELS_41720         | AluJo     | tail_model_exploratory | EH               | EFO:0007748       | True                         | CHIP_HISTONE       |         -3.01189    |                     43 | H3K27ac         |
| M1_tier4_PLS_pELS_41720         | AluJo     | tail_model_exploratory | EH               | EFO:0007748       | True                         | SPLICE_SITES       |          0.00867584 |                      2 | EARS2           |
| M3_tier2_other_cCRE_prom_212323 | AluYm1    | tail_model_exploratory | K562             | EFO:0002067       | True                         | METHYLATION        |         -1.24347    |                     26 | CpG:14677821    |
| M3_tier2_other_cCRE_prom_212323 | AluYm1    | tail_model_exploratory | K562             | EFO:0002067       | True                         | SC_ATAC            |         -0.903563   |                      5 |                 |
| M3_tier2_other_cCRE_prom_212323 | AluYm1    | tail_model_exploratory | K562             | EFO:0002067       | True                         | SC_GENE_EXPRESSION |         -3.2196     |                    189 | RNA5SP302       |
| M3_tier2_other_cCRE_prom_212323 | AluYm1    | tail_model_exploratory | K562             | EFO:0002067       | True                         | RNA_SEQ            |         -1.4547     |                    140 | RNA5SP302       |
| M3_tier2_other_cCRE_prom_212323 | AluYm1    | tail_model_exploratory | K562             | EFO:0002067       | True                         | CAGE               |         -0.304063   |                      4 |                 |
| M3_tier2_other_cCRE_prom_212323 | AluYm1    | tail_model_exploratory | K562             | EFO:0002067       | True                         | ATAC               |          0.426087   |                      2 |                 |
| M3_tier2_other_cCRE_prom_212323 | AluYm1    | tail_model_exploratory | K562             | EFO:0002067       | True                         | DNASE              |          1.97522    |                      2 |                 |
| M3_tier2_other_cCRE_prom_212323 | AluYm1    | tail_model_exploratory | K562             | EFO:0002067       | True                         | CHIP_TF            |          2.81626    |                    911 | RAD21           |
| M3_tier2_other_cCRE_prom_212323 | AluYm1    | tail_model_exploratory | K562             | EFO:0002067       | True                         | CHIP_HISTONE       |         -2.96051    |                     43 | H3K4me2         |
| M3_tier2_other_cCRE_prom_212323 | AluYm1    | tail_model_exploratory | K562             | EFO:0002067       | True                         | SPLICE_SITES       |          0.696864   |                      2 | FAM107B         |
| M3_tier2_other_cCRE_prom_50253  | AluSz6    | tail_model_exploratory | venous blood     | UBERON:0013756    | False                        | METHYLATION        |          1.10872    |                     32 | CpG:660436      |
| M3_tier2_other_cCRE_prom_50253  | AluSz6    | tail_model_exploratory | venous blood     | UBERON:0013756    | False                        | SC_ATAC            |         -2.93201    |                      5 |                 |
| M3_tier2_other_cCRE_prom_50253  | AluSz6    | tail_model_exploratory | venous blood     | UBERON:0013756    | False                        | SC_GENE_EXPRESSION |         -2.14808    |                    210 | SCRT2           |
| M3_tier2_other_cCRE_prom_50253  | AluSz6    | tail_model_exploratory | venous blood     | UBERON:0013756    | False                        | RNA_SEQ            |         -1.60963    |                    150 | SCRT2           |
| M3_tier2_other_cCRE_prom_50253  | AluSz6    | tail_model_exploratory | venous blood     | UBERON:0013756    | False                        | CAGE               |         -2.58205    |                      4 |                 |
| M3_tier2_other_cCRE_prom_50253  | AluSz6    | tail_model_exploratory | venous blood     | UBERON:0013756    | False                        | ATAC               |         -3.11255    |                      2 |                 |
| M3_tier2_other_cCRE_prom_50253  | AluSz6    | tail_model_exploratory | venous blood     | UBERON:0013756    | False                        | DNASE              |         -3.66772    |                      2 |                 |
| M3_tier2_other_cCRE_prom_50253  | AluSz6    | tail_model_exploratory | venous blood     | UBERON:0013756    | False                        | CHIP_TF            |         -3.0502     |                    911 | POLR2AphosphoS5 |
| M3_tier2_other_cCRE_prom_50253  | AluSz6    | tail_model_exploratory | venous blood     | UBERON:0013756    | False                        | CHIP_HISTONE       |         -3.99383    |                     43 | H3K27ac         |
| M3_tier2_other_cCRE_prom_50253  | AluSz6    | tail_model_exploratory | venous blood     | UBERON:0013756    | False                        | SPLICE_SITES       |          0.0291752  |                      2 | ENSG00000270299 |
| M3_tier2_other_cCRE_prom_83271  | AluY      | tail_model_exploratory | Panc1            | EFO:0002713       | True                         | METHYLATION        |          2.21328    |                     24 | CpG:26636847    |
| M3_tier2_other_cCRE_prom_83271  | AluY      | tail_model_exploratory | Panc1            | EFO:0002713       | True                         | SC_ATAC            |         -2.82103    |                      5 |                 |
| M3_tier2_other_cCRE_prom_83271  | AluY      | tail_model_exploratory | Panc1            | EFO:0002713       | True                         | SC_GENE_EXPRESSION |         -0.303292   |                    371 | ENSG00000229247 |
| M3_tier2_other_cCRE_prom_83271  | AluY      | tail_model_exploratory | Panc1            | EFO:0002713       | True                         | RNA_SEQ            |         -0.312018   |                    265 | ENSG00000229247 |
| M3_tier2_other_cCRE_prom_83271  | AluY      | tail_model_exploratory | Panc1            | EFO:0002713       | True                         | CAGE               |          0.183478   |                      4 |                 |
| M3_tier2_other_cCRE_prom_83271  | AluY      | tail_model_exploratory | Panc1            | EFO:0002713       | True                         | ATAC               |         -2.7011     |                      2 |                 |
| M3_tier2_other_cCRE_prom_83271  | AluY      | tail_model_exploratory | Panc1            | EFO:0002713       | True                         | DNASE              |         -3.86699    |                      2 |                 |
| M3_tier2_other_cCRE_prom_83271  | AluY      | tail_model_exploratory | Panc1            | EFO:0002713       | True                         | CHIP_TF            |         -3.22854    |                    911 | RBFOX2          |
| M3_tier2_other_cCRE_prom_83271  | AluY      | tail_model_exploratory | Panc1            | EFO:0002713       | True                         | CHIP_HISTONE       |         -4.89681    |                     43 | H3K4me3         |
| M1_tier4_PLS_pELS_40726         | AluY      | tail_model_exploratory | K562             | EFO:0002067       | True                         | METHYLATION        |          0.942027   |                     16 | CpG:152875715   |
| M1_tier4_PLS_pELS_40726         | AluY      | tail_model_exploratory | K562             | EFO:0002067       | True                         | SC_ATAC            |         -3.61119    |                      5 |                 |
| M1_tier4_PLS_pELS_40726         | AluY      | tail_model_exploratory | K562             | EFO:0002067       | True                         | SC_GENE_EXPRESSION |         -6.40004    |                    119 | LINC02840       |
| M1_tier4_PLS_pELS_40726         | AluY      | tail_model_exploratory | K562             | EFO:0002067       | True                         | RNA_SEQ            |         -3.77104    |                     90 | LINC02840       |
| M1_tier4_PLS_pELS_40726         | AluY      | tail_model_exploratory | K562             | EFO:0002067       | True                         | CAGE               |         -1.89618    |                      4 |                 |
| M1_tier4_PLS_pELS_40726         | AluY      | tail_model_exploratory | K562             | EFO:0002067       | True                         | ATAC               |         -3.31011    |                      2 |                 |
| M1_tier4_PLS_pELS_40726         | AluY      | tail_model_exploratory | K562             | EFO:0002067       | True                         | DNASE              |         -2.58431    |                      2 |                 |
| M1_tier4_PLS_pELS_40726         | AluY      | tail_model_exploratory | K562             | EFO:0002067       | True                         | CHIP_TF            |         -4.13219    |                    911 | POLR2G          |
| M1_tier4_PLS_pELS_40726         | AluY      | tail_model_exploratory | K562             | EFO:0002067       | True                         | CHIP_HISTONE       |         -4.60024    |                     43 | H3K4me3         |
| M3_tier2_other_cCRE_prom_80428  | AluY      | tail_model_exploratory | transverse colon | UBERON:0001157    | True                         | METHYLATION        |          0.0786324  |                      8 | CpG:70210232    |
| M3_tier2_other_cCRE_prom_80428  | AluY      | tail_model_exploratory | transverse colon | UBERON:0001157    | True                         | SC_ATAC            |          0.306732   |                      5 |                 |
| M3_tier2_other_cCRE_prom_80428  | AluY      | tail_model_exploratory | transverse colon | UBERON:0001157    | True                         | SC_GENE_EXPRESSION |         -0.0699031  |                    140 | PPA1            |
| M3_tier2_other_cCRE_prom_80428  | AluY      | tail_model_exploratory | transverse colon | UBERON:0001157    | True                         | RNA_SEQ            |         -0.119669   |                    105 | PPA1            |
| M3_tier2_other_cCRE_prom_80428  | AluY      | tail_model_exploratory | transverse colon | UBERON:0001157    | True                         | CAGE               |          0.912498   |                      4 |                 |
| M3_tier2_other_cCRE_prom_80428  | AluY      | tail_model_exploratory | transverse colon | UBERON:0001157    | True                         | ATAC               |          0.70489    |                      2 |                 |
| M3_tier2_other_cCRE_prom_80428  | AluY      | tail_model_exploratory | transverse colon | UBERON:0001157    | True                         | DNASE              |          1.55972    |                      2 |                 |
| M3_tier2_other_cCRE_prom_80428  | AluY      | tail_model_exploratory | transverse colon | UBERON:0001157    | True                         | CHIP_TF            |          0.548545   |                    911 | MYC             |
| M3_tier2_other_cCRE_prom_80428  | AluY      | tail_model_exploratory | transverse colon | UBERON:0001157    | True                         | CHIP_HISTONE       |          0.317616   |                     43 | H3K36me3        |
| M3_tier2_other_cCRE_prom_80428  | AluY      | tail_model_exploratory | transverse colon | UBERON:0001157    | True                         | SPLICE_SITES       |          0.97       |                      2 | PPA1            |
| M3_tier2_other_cCRE_prom_248056 | FRAM      | tail_model_exploratory | HFFc6            | EFO:0009318       | True                         | METHYLATION        |          2.96177    |                     18 | CpG:52237875    |
| M3_tier2_other_cCRE_prom_248056 | FRAM      | tail_model_exploratory | HFFc6            | EFO:0009318       | True                         | SC_ATAC            |         -1.7664     |                      5 |                 |
| M3_tier2_other_cCRE_prom_248056 | FRAM      | tail_model_exploratory | HFFc6            | EFO:0009318       | True                         | SC_GENE_EXPRESSION |         -0.164224   |                    434 | ENSG00000277562 |
| M3_tier2_other_cCRE_prom_248056 | FRAM      | tail_model_exploratory | HFFc6            | EFO:0009318       | True                         | RNA_SEQ            |         -0.0639024  |                    310 | ENSG00000277562 |
| M3_tier2_other_cCRE_prom_248056 | FRAM      | tail_model_exploratory | HFFc6            | EFO:0009318       | True                         | CAGE               |         -0.186492   |                      4 |                 |
| M3_tier2_other_cCRE_prom_248056 | FRAM      | tail_model_exploratory | HFFc6            | EFO:0009318       | True                         | ATAC               |         -2.1148     |                      2 |                 |
| M3_tier2_other_cCRE_prom_248056 | FRAM      | tail_model_exploratory | HFFc6            | EFO:0009318       | True                         | DNASE              |         -2.98394    |                      2 |                 |
| M3_tier2_other_cCRE_prom_248056 | FRAM      | tail_model_exploratory | HFFc6            | EFO:0009318       | True                         | CHIP_TF            |         -5.78233    |                    911 | CTCF            |
| M3_tier2_other_cCRE_prom_248056 | FRAM      | tail_model_exploratory | HFFc6            | EFO:0009318       | True                         | CHIP_HISTONE       |          1.06203    |                     43 | H3K9me3         |
| M3_tier2_other_cCRE_prom_150325 | AluY      | tail_model_exploratory | K562             | EFO:0002067       | True                         | METHYLATION        |         -2.26523    |                     44 | CpG:23248044    |
| M3_tier2_other_cCRE_prom_150325 | AluY      | tail_model_exploratory | K562             | EFO:0002067       | True                         | SC_ATAC            |         -2.76019    |                      5 |                 |
| M3_tier2_other_cCRE_prom_150325 | AluY      | tail_model_exploratory | K562             | EFO:0002067       | True                         | SC_GENE_EXPRESSION |         -0.382427   |                    189 | RNU6-58P        |
| M3_tier2_other_cCRE_prom_150325 | AluY      | tail_model_exploratory | K562             | EFO:0002067       | True                         | RNA_SEQ            |         -0.22565    |                    140 | SGCG            |

## 5. Genome-Wide Scale-Up Projections

Linear extrapolation from this run's median API latencies, assuming 4 concurrent requests and ignoring client-side overhead and throttling (measured wall time was about 2-3x higher).

| Genome-Wide Tier | Approx. Copies | Stage 1 (Atlas AVI) Est. Wall Time | Stage 2 (K=3) Est. Wall Time (if run on top 10%) |
|---|---:|---:|---:|
| Focused Subfamily / Gene-Panel Screen | 1,000 | ~0.1 h | ~0.0 h |
| High-Priority cCRE + Exonized TE Screen | 25,000 | ~1.8 h | ~1.0 h |
| Broad cCRE-Overlapping Genome-Wide Pool | 100,000 | ~7.2 h | ~4.1 h |
