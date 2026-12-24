# AlphaGenome Human Retrotransposon Regulatory Screen — LINE-1 Genomewide Report

> **Research Use Only**: Generated with AlphaGenome (non-clinical research tool; terms at https://deepmind.google.com/science/alphagenome/). All findings reflect predicted molecular/regulatory effects.

## 1. Genome-Wide `hg38` Catalog Summary

- **Total canonical hg38 retrotransposon copies**: `4,021,033`
- **ENCODE cCRE-overlapping copies**: `1,269,530`
- **Young copies flagged for short-read mappability risk (divergence/subfamily proxy, not a mappability track)**: `44,520`
- **By TE class**: `{'LINE': 1516226, 'SINE': 1779233, 'Retroposon': 5397, 'LTR': 720177}`
- **By genomic compartment**: `{'intergenic_distal_500kb': 1006369, 'promoter_2kb': 433644, 'gene_desert': 350763, 'intergenic_proximal_50kb': 643103, 'exon_overlap': 98374, 'intronic': 1443348, 'utr_overlap': 45432}`

## 2. Cohort & Calibration Across All 8 Functionalities

- **Copies analysed**: `5055` (`1424` discovery, `3631` matched negative controls), all with exactly `K=3` shuffle seeds
- **Reference coverage** — 1424 / 1424 discoveries and 3631 / 3631 controls. The BH family contains 11392 copy × functionality comparisons.
- **Coverage notes** — Missing Atlas records: 0. Excluded controls with unavailable or unverifiable Stage 2 results: 1. See `pending_recovery.tsv`. Short copies use their entire sequence.
- **Empirical screen at q ≤ 0.05** — 0 discovery copies. The empirical floor in a stratum with n controls is 1/(n+1).
- **Exploratory tail screen at q ≤ 0.05** — Copies flagged: 511. Tests flagged: 1053. 1376 tests strictly exceed every matched control.
- **Leave-one-out diagnostic** — 0 empirical and 90 tail-screen control copies. Tail call rate per test is 0.317%. This cannot estimate the false discovery fraction among selected copies.

**Interpretation.** These are model screens. Discovery selection can use the same model and cCRE enrichment. The controls lack cCRE overlap. Neither BH column establishes discovery FDR for selected loci, and the results do not estimate genome-wide prevalence. Unsupported copies have no empirical comparison.

### Methods

Each statistic is the largest eligible absolute mean over tracks. A retained track must replicate with consistent sign. Missing seed rows count as zero. Promoter, accessibility, TF and histone effects require a negative shuffled-minus-reference score. Splicing, 3D and polyadenylation use unsigned magnitudes.

Reference strata use repeat family, catalog compartment and perturbed length. At least 80 controls and a median length ratio within a factor of 1.25 are required. The magnitude filter assigns p = 1 before BH while the raw empirical ranks remain available. Exploratory extrapolation uses a pooled-shape Pareto tail beyond the largest control where supported, bounded below by 1/(20n).

Tissue counts use sign-consistent retained scores, including top-25 rows below the storage threshold. The run-wide biosample panel is a descriptive denominator. A missing cached score cannot establish absence of activity.

### Selection sensitivity

3 of 637 non-cCRE discoveries with Atlas data have at least 80 comparable controls on other chromosomes.
The separate `atlas_sensitivity.tsv` compares non-cCRE copies within family and compartment, length within a factor of 1.25 and maximum AVI within two Phred units. It excludes the focal chromosome. This diagnostic cannot reproduce selection on individual functionality maxima.

### Group contrasts

Two-sided stratified rank comparisons describe selection-associated shifts. The win probability counts ties as half. The chromosome range omits each chromosome in turn and is a sensitivity diagnostic. Strict maximum expectations use within-stratum label permutations with ties.

| functionality           | discovery_subset   |   leave_chrom_out_auc_min |   leave_chrom_out_auc_max |   n_discovery_tested |   n_controls |   prob_discovery_exceeds_control |   van_elteren_z |   van_elteren_p_two_sided |   frac_discovery_p_le_0.05 |   frac_controls_p_le_0.05 |   n_exceed_all_controls |   expected_exceed_all |   n_empirical_fdr_hits |   n_tail_model_candidates |         bh_q |
|:------------------------|:-------------------|--------------------------:|--------------------------:|---------------------:|-------------:|---------------------------------:|----------------:|--------------------------:|---------------------------:|--------------------------:|------------------------:|----------------------:|-----------------------:|--------------------------:|-------------:|
| chromatin_3d            | all                |                  0.767683 |                  0.772221 |                 1424 |         3631 |                           0.7702 |          28.731 |              1.57901e-181 |                     0.2978 |                    0.0465 |                     159 |                 10.24 |                      0 |                       113 | 1.26321e-180 |
| chromatin_3d            | cCRE               |                  0.843833 |                  0.849155 |                  787 |         3631 |                           0.8467 |          29.27  |              2.49302e-188 |                     0.4193 |                    0.0465 |                     144 |                  5.57 |                      0 |                       109 | 2.99162e-187 |
| chromatin_3d            | non_cCRE           |                  0.671285 |                  0.679906 |                  637 |         3631 |                           0.6756 |          13.802 |              2.49321e-43  |                     0.1476 |                    0.0465 |                      15 |                  4.66 |                      0 |                         4 | 3.73982e-43  |
| chromatin_accessibility | all                |                  0.694709 |                  0.703567 |                 1424 |         3631 |                           0.6981 |          22.435 |              1.79922e-111 |                     0.2886 |                    0.0465 |                     214 |                 10.24 |                      0 |                       193 | 4.79793e-111 |
| chromatin_accessibility | cCRE               |                  0.782164 |                  0.789879 |                  787 |         3631 |                           0.7853 |          24.96  |              1.66096e-137 |                     0.4358 |                    0.0465 |                     198 |                  5.57 |                      0 |                       181 | 7.97261e-137 |
| chromatin_accessibility | non_cCRE           |                  0.584038 |                  0.596908 |                  637 |         3631 |                           0.5905 |           7.619 |              2.5485e-14   |                     0.1068 |                    0.0465 |                      16 |                  4.66 |                      0 |                        12 | 2.6593e-14   |
| gene_expression         | all                |                  0.725382 |                  0.733655 |                 1424 |         3631 |                           0.7288 |          23.172 |              8.69762e-119 |                     0.2809 |                    0.0465 |                     199 |                 10.24 |                      0 |                       161 | 2.60929e-118 |
| gene_expression         | cCRE               |                  0.776239 |                  0.784397 |                  787 |         3631 |                           0.7796 |          23.269 |              9.18637e-120 |                     0.3799 |                    0.0465 |                     161 |                  5.57 |                      0 |                       136 | 3.14961e-119 |
| gene_expression         | non_cCRE           |                  0.661484 |                  0.671765 |                  637 |         3631 |                           0.666  |          11.965 |              5.40497e-33  |                     0.1586 |                    0.0465 |                      38 |                  4.66 |                      0 |                        25 | 7.20663e-33  |
| histone_marks           | all                |                  0.745784 |                  0.757142 |                 1424 |         3631 |                           0.7507 |          27.005 |              1.28379e-160 |                     0.3659 |                    0.0465 |                     247 |                 10.24 |                      0 |                       203 | 7.70272e-160 |
| histone_marks           | cCRE               |                  0.861078 |                  0.868756 |                  787 |         3631 |                           0.8647 |          30.804 |              2.33386e-208 |                     0.5388 |                    0.0465 |                     217 |                  5.57 |                      0 |                       177 | 5.60126e-207 |
| histone_marks           | non_cCRE           |                  0.602328 |                  0.616908 |                  637 |         3631 |                           0.6098 |           8.761 |              1.94031e-18  |                     0.1523 |                    0.0465 |                      30 |                  4.66 |                      0 |                        26 | 2.11671e-18  |
| polyadenylation         | all                |                  0.603581 |                  0.611854 |                 1424 |         3631 |                           0.6085 |          13.003 |              1.18044e-38  |                     0.1629 |                    0.035  |                      95 |                  9.57 |                      0 |                        50 | 1.6665e-38   |
| polyadenylation         | cCRE               |                  0.597177 |                  0.607606 |                  787 |         3631 |                           0.6009 |          10.444 |              1.56242e-25  |                     0.1753 |                    0.035  |                      51 |                  5.26 |                      0 |                        30 | 1.97359e-25  |
| polyadenylation         | non_cCRE           |                  0.609274 |                  0.626536 |                  637 |         3631 |                           0.6179 |           9.926 |              3.22086e-23  |                     0.1476 |                    0.035  |                      44 |                  4.35 |                      0 |                        20 | 3.86504e-23  |
| splicing                | all                |                  0.679171 |                  0.687895 |                 1424 |         3631 |                           0.6832 |          21.535 |              7.3151e-103  |                     0.2121 |                    0.0314 |                     125 |                  7.07 |                      0 |                        41 | 1.59602e-102 |
| splicing                | cCRE               |                  0.670105 |                  0.679316 |                  787 |         3631 |                           0.6745 |          17.526 |              9.14513e-69  |                     0.1906 |                    0.0314 |                      63 |                  3.65 |                      0 |                        16 | 1.56774e-68  |
| splicing                | non_cCRE           |                  0.686979 |                  0.702209 |                  637 |         3631 |                           0.6939 |          16.253 |              2.11595e-59  |                     0.2386 |                    0.0314 |                      62 |                  3.42 |                      0 |                        25 | 3.38552e-59  |
| tf_binding              | all                |                  0.664543 |                  0.67491  |                 1424 |         3631 |                           0.67   |          18.456 |              4.65082e-76  |                     0.2268 |                    0.0465 |                     125 |                 10.24 |                      0 |                       103 | 8.58613e-76  |
| tf_binding              | cCRE               |                  0.748575 |                  0.756686 |                  787 |         3631 |                           0.7512 |          21.495 |              1.7368e-102  |                     0.3329 |                    0.0465 |                     116 |                  5.57 |                      0 |                        95 | 3.4736e-102  |
| tf_binding              | non_cCRE           |                  0.559549 |                  0.57531  |                  637 |         3631 |                           0.5697 |           5.453 |              4.94701e-08  |                     0.0958 |                    0.0465 |                       9 |                  4.66 |                      0 |                         8 | 4.94701e-08  |
| tss_promoter            | all                |                  0.708995 |                  0.719517 |                 1424 |         3631 |                           0.7134 |          22.143 |              1.22634e-108 |                     0.3006 |                    0.0465 |                     212 |                 10.24 |                      0 |                       189 | 2.94322e-108 |
| tss_promoter            | cCRE               |                  0.769935 |                  0.780624 |                  787 |         3631 |                           0.775  |          23.659 |              9.48374e-124 |                     0.3977 |                    0.0465 |                     175 |                  5.57 |                      0 |                       160 | 3.7935e-123  |
| tss_promoter            | non_cCRE           |                  0.631176 |                  0.644339 |                  637 |         3631 |                           0.6373 |           9.565 |              1.12249e-21  |                     0.1805 |                    0.0465 |                      37 |                  4.66 |                      0 |                        29 | 1.28285e-21  |

### Ranked testable copies

| Rank | Label | Group | TE Subfamily | Class | Compartment | Top Functionality | Top Signed Δ | Rank score | Empirical q | Tail-model q (exploratory) | Top Tissue | Top Target / Gene | Stage 1 AVI Phred | Atlas Link |
|---:|---|---|---|---|---|---|---:|---:|---:|---:|---|---|---:|---|
| 1 | `M3_tier2_other_cCRE_prom_207060` | discovery_ccre_enhancer | `L1M7` | LINE | intronic | `tss_promoter` | `-9.010` | `71.06` | `0.0862` | `0.0158` | A673 | `` | 23.8 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr3:111484807:C%3EA&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 2 | `M3_tier2_other_cCRE_prom_423384` | discovery_ccre_enhancer | `HAL1b` | LINE | intronic | `tss_promoter` | `-8.510` | `67.06` | `0.0862` | `0.0158` | endothelial cell of umbilical vein | `` | 24.0 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr5:132782428:C%3ET&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 3 | `M3_tier2_other_cCRE_prom_552342` | discovery_ccre_enhancer | `L1ME4b` | LINE | intronic | `histone_marks` | `-4.742` | `37.22` | `0.0862` | `0.0158` | HepG2 | `H3K4me2` | 24.4 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr11:65306115:G%3EC&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 4 | `M1_tier4_PLS_pELS_42053` | discovery_ccre_enhancer | `L1MB3` | LINE | promoter_2kb | `histone_marks` | `-5.382` | `30.78` | `0.0862` | `0.0158` | GM12878 | `H3K27ac` | 24.9 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr2:10745744:G%3ET&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 5 | `M3_tier2_other_cCRE_prom_43925` | discovery_ccre_enhancer | `L1MA2` | LINE | intergenic_distal_500kb | `chromatin_accessibility` | `-5.386` | `16.83` | `0.0862` | `0.0158` | Caki2 | `` | 22.3 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr4:74682895:T%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 6 | `M3_tier2_other_cCRE_prom_100979` | discovery_ccre_enhancer | `L1PA2` | LINE | intronic | `tss_promoter` | `-8.452` | `67.59` | `0.0862` | `0.0158` | Caco-2 | `` | 24.7 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr7:87040260:G%3EA&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 7 | `M2_tier3_CTCF_exon_UTR_36485` | discovery_splicing_exon | `L1PA15-16` | LINE | exon_overlap | `chromatin_accessibility` | `-5.684` | `13.74` | `0.0862` | `0.0158` | choroid plexus epithelial cell | `` | 24.4 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr13:24968558:C%3EA&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 8 | `M3_tier2_other_cCRE_prom_94088` | discovery_ccre_enhancer | `L1M5` | LINE | intergenic_distal_500kb | `tss_promoter` | `-7.035` | `45.12` | `0.0935` | `0.0158` | endothelial cell of umbilical vein | `` | 23.9 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr7:44378899:G%3EA&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 9 | `M3_tier2_other_cCRE_prom_108331` | discovery_ccre_enhancer | `L1MC1` | LINE | intergenic_distal_500kb | `tss_promoter` | `-6.551` | `41.97` | `0.0935` | `0.0158` | A673 | `` | 23.5 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr7:158977233:C%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 10 | `M1_tier4_PLS_pELS_34179` | discovery_ccre_promoter | `L1PA2` | LINE | exon_overlap | `tss_promoter` | `-8.557` | `33.09` | `0.0862` | `0.0158` | Caco-2 | `` | 23.6 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr14:57112714:G%3EA&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 11 | `M2_tier3_CTCF_exon_UTR_37095` | discovery_ccre_enhancer | `L1PA16` | LINE | exon_overlap | `chromatin_3d` | `+0.336` | `26.55` | `0.0862` | `0.0158` | H1-hESC | `` | 24.1 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr13:52570098:T%3EC&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 12 | `M1_tier4_PLS_pELS_16847` | discovery_ccre_promoter | `L1PA2` | LINE | exon_overlap | `tf_binding` | `-6.377` | `15.12` | `0.0862` | `0.0158` | K562 | `POLR2G` | 23.6 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr11:27220029:C%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 13 | `M3_tier2_other_cCRE_prom_182854` | discovery_ccre_enhancer | `L1MEh` | LINE | intronic | `tss_promoter` | `-8.422` | `29.76` | `0.0862` | `0.0158` | K562 | `` | 24.1 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr22:39832867:A%3EC&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 14 | `M3_tier2_other_cCRE_prom_503211` | discovery_ccre_enhancer | `L1PA2` | LINE | intronic | `gene_expression` | `-2.566` | `51.01` | `0.0862` | `0.0158` | K562 | `SLC44A5` | 23.8 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr1:75376310:A%3ET&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 15 | `M1_tier4_PLS_pELS_22191` | discovery_ccre_enhancer | `L1PA2` | LINE | exon_overlap | `tss_promoter` | `-7.699` | `29.69` | `0.0862` | `0.0158` | Caco-2 | `` | 24.0 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr8:76308610:G%3EA&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 16 | `M3_tier2_other_cCRE_prom_428538` | discovery_ccre_enhancer | `L1MC5a` | LINE | intronic | `tss_promoter` | `-8.576` | `67.59` | `0.0862` | `0.0158` | MCF 10A | `` | 22.3 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr12:121277208:T%3EC&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 17 | `M4_tier1_non_cCRE_660552` | discovery_non_ccre_genome | `L1MC5a` | LINE | intronic | `histone_marks` | `-5.991` | `47.21` | `0.0862` | `0.0158` | RWPE2 | `H3K27ac` | 21.9 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr7:143633483:A%3EC&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 18 | `M3_tier2_other_cCRE_prom_394225` | discovery_ccre_other | `L1ME3` | LINE | promoter_2kb | `tss_promoter` | `-4.001` | `31.22` | `0.0862` | `0.0158` | K562 | `` | 24.0 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr11:3336613:G%3ET&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 19 | `M3_tier2_other_cCRE_prom_343872` | discovery_ccre_enhancer | `L1ME4a` | LINE | intergenic_proximal_50kb | `tss_promoter` | `-7.553` | `37.01` | `0.0862` | `0.0158` | endothelial cell of umbilical vein | `` | 22.7 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr6:31072836:G%3EC&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 20 | `M3_tier2_other_cCRE_prom_148230` | discovery_ccre_enhancer | `L1ME2` | LINE | intergenic_proximal_50kb | `tss_promoter` | `-5.185` | `25.17` | `0.0862` | `0.0158` | A673 | `` | 24.9 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr3:13452952:G%3ET&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |

### Functionality Breakdown by Cohort Group (`negative_control` rows: controls called when tested against the other controls; `tau` is descriptive only)

| functionality           | pilot_group               |   n_tes |   n_testable |   n_passes_mag |   n_empirical_hits |   n_tail_model_hits |   n_exceed_all_controls |   median_abs_raw |   max_abs_raw |   median_tau |   empirical_p_cutoff |   tail_model_p_cutoff |   hit_rate |
|:------------------------|:--------------------------|--------:|-------------:|---------------:|-------------------:|--------------------:|------------------------:|-----------------:|--------------:|-------------:|---------------------:|----------------------:|-----------:|
| chromatin_3d            | discovery_ccre_enhancer   |     550 |          550 |            171 |                  0 |                  80 |                     106 |      0.0126707   |     0.671235  |      0.4285  |                    0 |            0.00459907 |          0 |
| chromatin_3d            | discovery_ccre_insulator  |      55 |           55 |             24 |                  0 |                  18 |                      21 |      0.0207822   |     0.478468  |      0.4129  |                    0 |            0.00459907 |          0 |
| chromatin_3d            | discovery_ccre_other      |     116 |          116 |             27 |                  0 |                   7 |                      13 |      0.01247     |     0.42316   |      0.41155 |                    0 |            0.00459907 |          0 |
| chromatin_3d            | discovery_ccre_promoter   |      33 |           33 |             14 |                  0 |                   2 |                       2 |      0.0143911   |     0.0970707 |      0.462   |                    0 |            0.00459907 |          0 |
| chromatin_3d            | discovery_non_ccre_genome |     341 |          341 |             42 |                  0 |                   3 |                      13 |      0.00540084  |     0.107842  |      0.3981  |                    0 |            0.00459907 |          0 |
| chromatin_3d            | discovery_novel_non_ccre  |      71 |           71 |              2 |                  0 |                   1 |                       2 |      0.00473385  |     0.0495073 |      0.3569  |                    0 |            0.00459907 |          0 |
| chromatin_3d            | discovery_splicing_exon   |     102 |          102 |              9 |                  0 |                   1 |                       1 |      0.00523328  |     0.261727  |      0.38935 |                    0 |            0.00459907 |          0 |
| chromatin_3d            | discovery_utr_polyA       |     156 |          156 |              3 |                  0 |                   1 |                       1 |      0.00631533  |     0.0628396 |      0.38055 |                    0 |            0.00459907 |          0 |
| chromatin_3d            | negative_control          |    3631 |         3631 |             76 |                  0 |                   9 |                      26 |      0.00390166  |     0.12388   |      0.3718  |                    0 |            0.00459907 |          0 |
| chromatin_accessibility | discovery_ccre_enhancer   |     550 |          550 |            459 |                  0 |                 138 |                     152 |      1.62617     |     8.84729   |      0.9032  |                    0 |            0.00459907 |          0 |
| chromatin_accessibility | discovery_ccre_insulator  |      55 |           55 |             48 |                  0 |                  12 |                      13 |      1.16337     |     5.89784   |      0.8728  |                    0 |            0.00459907 |          0 |
| chromatin_accessibility | discovery_ccre_other      |     116 |          116 |             94 |                  0 |                  13 |                      15 |      1.14229     |     6.08775   |      0.9249  |                    0 |            0.00459907 |          0 |
| chromatin_accessibility | discovery_ccre_promoter   |      33 |           33 |             24 |                  0 |                  13 |                      13 |      2.29038     |     7.17996   |      0.9481  |                    0 |            0.00459907 |          0 |
| chromatin_accessibility | discovery_non_ccre_genome |     341 |          341 |            221 |                  0 |                   8 |                      10 |      0.410852    |     6.14471   |      0.9359  |                    0 |            0.00459907 |          0 |
| chromatin_accessibility | discovery_novel_non_ccre  |      71 |           71 |             48 |                  0 |                   2 |                       4 |      0.523625    |     5.36904   |      0.90865 |                    0 |            0.00459907 |          0 |
| chromatin_accessibility | discovery_splicing_exon   |     102 |          102 |             65 |                  0 |                   2 |                       2 |      0.432483    |     5.68393   |      0.9317  |                    0 |            0.00459907 |          0 |
| chromatin_accessibility | discovery_utr_polyA       |     156 |          156 |             80 |                  0 |                   5 |                       5 |      0.260291    |     5.24423   |      0.9493  |                    0 |            0.00459907 |          0 |
| chromatin_accessibility | negative_control          |    3631 |         3631 |           1814 |                  0 |                  14 |                      26 |      0.249318    |     3.86926   |      0.9456  |                    0 |            0.00459907 |          0 |
| gene_expression         | discovery_ccre_enhancer   |     550 |          550 |            289 |                  0 |                 107 |                     126 |      0.108901    |     6.56697   |      0.9462  |                    0 |            0.00459907 |          0 |
| gene_expression         | discovery_ccre_insulator  |      55 |           55 |             16 |                  0 |                   3 |                       3 |      0.0507286   |     2.18436   |      0.9546  |                    0 |            0.00459907 |          0 |
| gene_expression         | discovery_ccre_other      |     116 |          116 |             27 |                  0 |                   9 |                      11 |      0.0444851   |     1.54873   |      0.9657  |                    0 |            0.00459907 |          0 |
| gene_expression         | discovery_ccre_promoter   |      33 |           33 |             31 |                  0 |                  14 |                      16 |      1.45525     |     6.98725   |      0.8345  |                    0 |            0.00459907 |          0 |
| gene_expression         | discovery_non_ccre_genome |     341 |          341 |             39 |                  0 |                   8 |                      13 |      0.0180492   |     1.38092   |      0.971   |                    0 |            0.00459907 |          0 |
| gene_expression         | discovery_novel_non_ccre  |      71 |           71 |             32 |                  0 |                   6 |                       6 |      0.0667113   |     4.17505   |      0.95475 |                    0 |            0.00459907 |          0 |
| gene_expression         | discovery_splicing_exon   |     102 |          102 |             57 |                  0 |                  11 |                      11 |      0.125441    |     6.34815   |      0.902   |                    0 |            0.00459907 |          0 |
| gene_expression         | discovery_utr_polyA       |     156 |          156 |            105 |                  0 |                   3 |                      13 |      0.186666    |     3.32425   |      0.7698  |                    0 |            0.00459907 |          0 |
| gene_expression         | negative_control          |    3631 |         3631 |            415 |                  0 |                  17 |                      26 |      0.0165598   |     2.74926   |      0.9752  |                    0 |            0.00459907 |          0 |
| histone_marks           | discovery_ccre_enhancer   |     550 |          550 |            517 |                  0 |                 136 |                     169 |      1.66408     |     7.07169   |      0.8572  |                    0 |            0.00459907 |          0 |
| histone_marks           | discovery_ccre_insulator  |      55 |           55 |             51 |                  0 |                   2 |                       4 |      1.20999     |     4.77543   |      0.85425 |                    0 |            0.00459907 |          0 |
| histone_marks           | discovery_ccre_other      |     116 |          116 |            104 |                  0 |                  19 |                      23 |      1.56065     |     5.64251   |      0.894   |                    0 |            0.00459907 |          0 |
| histone_marks           | discovery_ccre_promoter   |      33 |           33 |             29 |                  0 |                  14 |                      15 |      2.36357     |     7.02666   |      0.8619  |                    0 |            0.00459907 |          0 |
| histone_marks           | discovery_non_ccre_genome |     341 |          341 |            226 |                  0 |                  18 |                      19 |      0.426817    |     7.03525   |      0.9198  |                    0 |            0.00459907 |          0 |
| histone_marks           | discovery_novel_non_ccre  |      71 |           71 |             44 |                  0 |                   5 |                       5 |      0.397334    |     4.9674    |      0.9056  |                    0 |            0.00459907 |          0 |
| histone_marks           | discovery_splicing_exon   |     102 |          102 |             68 |                  0 |                   3 |                       3 |      0.397703    |     5.98331   |      0.87335 |                    0 |            0.00459907 |          0 |
| histone_marks           | discovery_utr_polyA       |     156 |          156 |             88 |                  0 |                   6 |                       9 |      0.320017    |     5.16141   |      0.86165 |                    0 |            0.00459907 |          0 |
| histone_marks           | negative_control          |    3631 |         3631 |           1914 |                  0 |                  16 |                      26 |      0.270807    |     3.62112   |      0.9262  |                    0 |            0.00459907 |          0 |
| polyadenylation         | discovery_ccre_enhancer   |     550 |          550 |             73 |                  0 |                  24 |                      41 |      0.00495791  |     8.85742   |      0.9622  |                    0 |            0.00459907 |          0 |
| polyadenylation         | discovery_ccre_insulator  |      55 |           55 |              3 |                  0 |                   0 |                       1 |      0           |     1.85397   |      0.96215 |                    0 |            0.00459907 |          0 |
| polyadenylation         | discovery_ccre_other      |     116 |          116 |              6 |                  0 |                   5 |                       6 |      0           |     5.4791    |      0.9701  |                    0 |            0.00459907 |          0 |
| polyadenylation         | discovery_ccre_promoter   |      33 |           33 |              5 |                  0 |                   0 |                       0 |      0           |     1.03553   |      0.9714  |                    0 |            0.00459907 |          0 |
| polyadenylation         | discovery_non_ccre_genome |     341 |          341 |             16 |                  0 |                  15 |                      21 |      0           |     4.95315   |      0.96775 |                    0 |            0.00459907 |          0 |
| polyadenylation         | discovery_novel_non_ccre  |      71 |           71 |              3 |                  0 |                   2 |                       2 |      0.00520368  |     2.09375   |      0.9677  |                    0 |            0.00459907 |          0 |
| polyadenylation         | discovery_splicing_exon   |     102 |          102 |             13 |                  0 |                   3 |                       3 |      0.00829557  |     6.88298   |      0.9619  |                    0 |            0.00459907 |          0 |
| polyadenylation         | discovery_utr_polyA       |     156 |          156 |             87 |                  0 |                   1 |                      21 |      0.4179      |    11.8848    |      0.6061  |                    0 |            0.00459907 |          0 |
| polyadenylation         | negative_control          |    3631 |         3631 |             52 |                  0 |                   9 |                      24 |      0           |     5.62735   |      0.9709  |                    0 |            0.00459907 |          0 |
| splicing                | discovery_ccre_enhancer   |     550 |          550 |            289 |                  0 |                  12 |                      43 |      0.140686    |    11.1823    |      0.5436  |                    0 |            0.00459907 |          0 |
| splicing                | discovery_ccre_insulator  |      55 |           55 |             22 |                  0 |                   1 |                       3 |      0.0383809   |     8.02995   |      0.5173  |                    0 |            0.00459907 |          0 |
| splicing                | discovery_ccre_other      |     116 |          116 |             34 |                  0 |                   0 |                       4 |      0           |     3.78678   |      0.6568  |                    0 |            0.00459907 |          0 |
| splicing                | discovery_ccre_promoter   |      33 |           33 |             15 |                  0 |                   0 |                       6 |      0           |     9.7526    |      0.42225 |                    0 |            0.00459907 |          0 |
| splicing                | discovery_non_ccre_genome |     341 |          341 |            121 |                  0 |                   3 |                      15 |      0.0283407   |     6.78385   |      0.50435 |                    0 |            0.00459907 |          0 |
| splicing                | discovery_novel_non_ccre  |      71 |           71 |             32 |                  0 |                   2 |                       6 |      0.0716044   |     6.66146   |      0.396   |                    0 |            0.00459907 |          0 |
| splicing                | discovery_splicing_exon   |     102 |          102 |             78 |                  0 |                  22 |                      23 |      1.68275     |     9.16667   |      0.3927  |                    0 |            0.00459907 |          0 |
| splicing                | discovery_utr_polyA       |     156 |          156 |            140 |                  0 |                   1 |                      25 |      1.37939     |    10.6693    |      0.40175 |                    0 |            0.00459907 |          0 |
| splicing                | negative_control          |    3631 |         3631 |            627 |                  0 |                   2 |                      16 |      0.000543311 |     6.67188   |      0.9476  |                    0 |            0.00459907 |          0 |
| tf_binding              | discovery_ccre_enhancer   |     550 |          550 |            493 |                  0 |                  56 |                      73 |      1.19361     |     7.1188    |      0.9315  |                    0 |            0.00459907 |          0 |
| tf_binding              | discovery_ccre_insulator  |      55 |           55 |             52 |                  0 |                  10 |                      11 |      1.20485     |     7.01922   |      0.9026  |                    0 |            0.00459907 |          0 |
| tf_binding              | discovery_ccre_other      |     116 |          116 |             99 |                  0 |                  18 |                      21 |      1.20397     |     6.62141   |      0.9491  |                    0 |            0.00459907 |          0 |
| tf_binding              | discovery_ccre_promoter   |      33 |           33 |             28 |                  0 |                   6 |                       6 |      1.86823     |     6.37679   |      0.95545 |                    0 |            0.00459907 |          0 |
| tf_binding              | discovery_non_ccre_genome |     341 |          341 |            253 |                  0 |                   6 |                       6 |      0.544944    |     4.28781   |      0.962   |                    0 |            0.00459907 |          0 |
| tf_binding              | discovery_novel_non_ccre  |      71 |           71 |             49 |                  0 |                   1 |                       2 |      0.509424    |     4.41913   |      0.9572  |                    0 |            0.00459907 |          0 |
| tf_binding              | discovery_splicing_exon   |     102 |          102 |             73 |                  0 |                   3 |                       3 |      0.438258    |     5.88269   |      0.95975 |                    0 |            0.00459907 |          0 |
| tf_binding              | discovery_utr_polyA       |     156 |          156 |            114 |                  0 |                   3 |                       3 |      0.413407    |     4.75322   |      0.9595  |                    0 |            0.00459907 |          0 |
| tf_binding              | negative_control          |    3631 |         3631 |           2369 |                  0 |                  12 |                      26 |      0.374262    |     7.73368   |      0.9647  |                    0 |            0.00459907 |          0 |
| tss_promoter            | discovery_ccre_enhancer   |     550 |          550 |            428 |                  0 |                 118 |                     131 |      0.759503    |    11.296     |      0.9195  |                    0 |            0.00459907 |          0 |
| tss_promoter            | discovery_ccre_insulator  |      55 |           55 |             39 |                  0 |                   4 |                       5 |      0.458206    |     9.29227   |      0.9126  |                    0 |            0.00459907 |          0 |
| tss_promoter            | discovery_ccre_other      |     116 |          116 |             70 |                  0 |                  15 |                      15 |      0.369828    |     8.71072   |      0.9468  |                    0 |            0.00459907 |          0 |
| tss_promoter            | discovery_ccre_promoter   |      33 |           33 |             26 |                  0 |                  15 |                      16 |      2.57318     |     8.55746   |      0.831   |                    0 |            0.00459907 |          0 |
| tss_promoter            | discovery_non_ccre_genome |     341 |          341 |            155 |                  0 |                  11 |                      17 |      0.228176    |     5.58223   |      0.9614  |                    0 |            0.00459907 |          0 |
| tss_promoter            | discovery_novel_non_ccre  |      71 |           71 |             38 |                  0 |                   5 |                       7 |      0.2605      |     7.42204   |      0.9268  |                    0 |            0.00459907 |          0 |
| tss_promoter            | discovery_splicing_exon   |     102 |          102 |             73 |                  0 |                   9 |                       9 |      0.43918     |     8.06694   |      0.9025  |                    0 |            0.00459907 |          0 |
| tss_promoter            | discovery_utr_polyA       |     156 |          156 |            121 |                  0 |                  12 |                      12 |      0.583353    |     7.78439   |      0.71275 |                    0 |            0.00459907 |          0 |
| tss_promoter            | negative_control          |    3631 |         3631 |           1292 |                  0 |                  13 |                      26 |      0.154368    |     5.81475   |      0.9616  |                    0 |            0.00459907 |          0 |

### Tissue × Functionality Combinations Among Called Copies (empirical and tail screens)

| biosample_name                           | ontology_curie   | biosample_type                | functionality           |   n_candidate_tes |   mean_abs_raw |   max_abs_raw |   max_empirical_z |
|:-----------------------------------------|:-----------------|:------------------------------|:------------------------|------------------:|---------------:|--------------:|------------------:|
| HFFc6                                    | EFO:0009318      | cell_line                     | chromatin_3d            |                92 |       0.24402  |      0.671235 |           53.228  |
| Caco-2                                   | EFO:0001099      | cell_line                     | tss_promoter            |                91 |       4.80755  |      8.71072  |           69.6614 |
| H1-hESC                                  | EFO:0003042      | cell_line                     | chromatin_3d            |                81 |       0.277967 |      0.580557 |           45.7058 |
| K562                                     | EFO:0002067      | cell_line                     | tss_promoter            |                68 |       4.6223   |      8.45783  |           57.6719 |
| Calu3                                    | EFO:0002819      | cell_line                     | tss_promoter            |                65 |       4.27525  |      7.32152  |           52.9276 |
| IMR-90                                   | EFO:0001196      | cell_line                     | chromatin_3d            |                63 |       0.227004 |      0.56334  |           44.5964 |
| H9                                       | EFO:0003045      | cell_line                     | chromatin_3d            |                62 |       0.240338 |      0.466211 |           36.8261 |
| HeLa-S3                                  | EFO:0002791      | cell_line                     | chromatin_3d            |                59 |       0.268792 |      0.525898 |           41.6011 |
| HepG2                                    | EFO:0001187      | cell_line                     | chromatin_3d            |                59 |       0.256694 |      0.481235 |           38.028  |
| CyT49                                    | EFO:0007073      | cell_line                     | chromatin_3d            |                59 |       0.229559 |      0.444795 |           35.1128 |
| GM12878                                  | EFO:0002784      | cell_line                     | chromatin_3d            |                58 |       0.199929 |      0.444502 |           34.9282 |
| A673                                     | EFO:0002106      | cell_line                     | tss_promoter            |                57 |       4.14252  |      9.01031  |           71.0576 |
| choroid plexus epithelial cell           | CL:0000706       | primary_cell                  | chromatin_accessibility |                56 |       4.59285  |      7.42374  |           47.5348 |
| GM25256                                  | EFO:0009747      | in_vitro_differentiated_cells | chromatin_3d            |                56 |       0.242653 |      0.424863 |           33.5183 |
| GM23248                                  | EFO:0005723      | cell_line                     | chromatin_accessibility |                54 |       4.86538  |      7.85456  |           50.3614 |
| endothelial cell of umbilical vein       | CL:0002618       | primary_cell                  | tss_promoter            |                51 |       4.10045  |      8.51012  |           67.0561 |
| CD14-positive monocyte                   | CL:0001054       | primary_cell                  | histone_marks           |                51 |       3.65831  |      7.02666  |           55.202  |
| amniotic epithelial cell                 | CL:0002536       | primary_cell                  | chromatin_accessibility |                51 |       4.42708  |      7.27888  |           46.5845 |
| stromal cell of bone marrow              | CL:0010001       | primary_cell                  | chromatin_accessibility |                49 |       4.65388  |      8.32651  |           53.4577 |
| common myeloid progenitor, CD34-positive | CL:0001059       | primary_cell                  | chromatin_accessibility |                49 |       4.72058  |      7.49194  |           40.5476 |
| HCT116                                   | EFO:0002824      | cell_line                     | chromatin_3d            |                49 |       0.167681 |      0.346383 |           27.0787 |
| KBM-7                                    | EFO:0005903      | cell_line                     | chromatin_3d            |                49 |       0.175286 |      0.33563  |           26.3797 |
| MCF 10A                                  | EFO:0001200      | cell_line                     | tss_promoter            |                48 |       4.68925  |      9.34967  |           67.5856 |
| EH                                       | EFO:0007748      | cell_line                     | chromatin_accessibility |                48 |       5.04561  |      7.83501  |           49.8155 |
| fibroblast of pulmonary artery           | CL:0002557       | primary_cell                  | chromatin_accessibility |                48 |       4.65938  |      7.35458  |           47.0811 |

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

### `M3_tier2_other_cCRE_prom_207060` (`chr3:111484706-111484837:+:L1M7`)
- **Evidence**: exploratory tail-model candidate (tss_promoter,chromatin_accessibility,chromatin_3d,tf_binding,histone_marks,gene_expression) | empirical q = `0.0862` | tail-model q = `0.0158`
- **Top functionality**: `tss_promoter` | **Plotted biosample**: `A673` (`EFO:0002106`)
- **ISM readout**: `CAGE` track `hCAGE UBERON:0001905` (plotted biosample has no track for this output; strongest track across all biosamples used)
- **ISM peak 15-bp sequence** (centered at 1-based `111484833`): `CAACTAATTGCATCA`
- Track overlay: `dissect_M3_tier2_other_cCRE_prom_207060_tracks.png`
- ISM SeqLogo: `dissect_M3_tier2_other_cCRE_prom_207060_ism.png`

### `M3_tier2_other_cCRE_prom_552342` (`chr11:65306109-65306284:+:L1ME4b`)
- **Evidence**: exploratory tail-model candidate (histone_marks,chromatin_accessibility,tf_binding,gene_expression,polyadenylation,tss_promoter) | empirical q = `0.0862` | tail-model q = `0.0158`
- **Top functionality**: `histone_marks` | **Plotted biosample**: `HepG2` (`EFO:0001187`)
- **ISM readout**: `DNASE` track `EFO:0001187 DNase-seq` (plotted biosample)
- **ISM peak 15-bp sequence** (centered at 1-based `65306114`): `TAAATATTGACATTT`
- Track overlay: `dissect_M3_tier2_other_cCRE_prom_552342_tracks.png`
- ISM SeqLogo: `dissect_M3_tier2_other_cCRE_prom_552342_ism.png`

### `M3_tier2_other_cCRE_prom_43925` (`chr4:74682582-74683833:-:L1MA2`)
- **Evidence**: exploratory tail-model candidate (chromatin_accessibility,tss_promoter,gene_expression,histone_marks,tf_binding,chromatin_3d) | empirical q = `0.0862` | tail-model q = `0.0158`
- **Top functionality**: `chromatin_accessibility` | **Plotted biosample**: `Caki2` (`EFO:0002150`)
- **ISM readout**: `DNASE` track `EFO:0002150 DNase-seq` (plotted biosample)
- **ISM peak 15-bp sequence** (centered at 1-based `74682895`): `TGCTGAGTCATACCT`
- Track overlay: `dissect_M3_tier2_other_cCRE_prom_43925_tracks.png`
- ISM SeqLogo: `dissect_M3_tier2_other_cCRE_prom_43925_ism.png`

### `M2_tier3_CTCF_exon_UTR_37095` (`chr13:52569964-52570306:-:L1PA16`)
- **Evidence**: exploratory tail-model candidate (chromatin_3d,chromatin_accessibility,tf_binding,tss_promoter,histone_marks) | empirical q = `0.0862` | tail-model q = `0.0158`
- **Top functionality**: `chromatin_3d` | **Plotted biosample**: `H1-hESC` (`EFO:0003042`)
- **ISM readout**: `DNASE` track `EFO:0003042 DNase-seq` (plotted biosample)
- **ISM peak 15-bp sequence** (centered at 1-based `52570096`): `GCCAGTAGATGGCGG`
- Track overlay: `dissect_M2_tier3_CTCF_exon_UTR_37095_tracks.png`
- ISM SeqLogo: `dissect_M2_tier3_CTCF_exon_UTR_37095_ism.png`

### `M1_tier4_PLS_pELS_16847` (`chr11:27219703-27225730:+:L1PA2`)
- **Evidence**: exploratory tail-model candidate (tf_binding,tss_promoter,gene_expression,histone_marks,chromatin_accessibility) | empirical q = `0.0862` | tail-model q = `0.0158`
- **Top functionality**: `tf_binding` | **Plotted biosample**: `K562` (`EFO:0002067`)
- **ISM readout**: `DNASE` track `EFO:0002067 DNase-seq` (plotted biosample)
- **ISM peak 15-bp sequence** (centered at 1-based `27220059`): `TCGGAGGGTCCTACG`
- Track overlay: `dissect_M1_tier4_PLS_pELS_16847_tracks.png`
- ISM SeqLogo: `dissect_M1_tier4_PLS_pELS_16847_ism.png`

### `M3_tier2_other_cCRE_prom_503211` (`chr1:75375826-75377085:+:L1PA2`)
- **Evidence**: exploratory tail-model candidate (gene_expression,tss_promoter,tf_binding,histone_marks,polyadenylation) | empirical q = `0.0862` | tail-model q = `0.0158`
- **Top functionality**: `gene_expression` | **Plotted biosample**: `K562` (`EFO:0002067`)
- **ISM readout**: `DNASE` track `EFO:0002067 DNase-seq` (plotted biosample)
- **ISM peak 15-bp sequence** (centered at 1-based `75376305`): `AAAGCAGCCAGGAAG`
- Track overlay: `dissect_M3_tier2_other_cCRE_prom_503211_tracks.png`
- ISM SeqLogo: `dissect_M3_tier2_other_cCRE_prom_503211_ism.png`

### `M3_tier2_other_cCRE_prom_532127` (`chr5:116307940-116309002:-:L1ME2`)
- **Evidence**: exploratory tail-model candidate (polyadenylation,gene_expression) | empirical q = `0.0862` | tail-model q = `0.0158`
- **Top functionality**: `polyadenylation` | **Plotted biosample**: `HCT116` (`EFO:0002824`)
- **ISM readout**: `DNASE` track `EFO:0002824 DNase-seq` (plotted biosample)
- **ISM peak 15-bp sequence** (centered at 1-based `116308359`): `ATTTTTGCATTCGTT`
- Track overlay: `dissect_M3_tier2_other_cCRE_prom_532127_tracks.png`
- ISM SeqLogo: `dissect_M3_tier2_other_cCRE_prom_532127_ism.png`

### `M4_tier1_non_cCRE_281750` (`chr3:160536841-160537006:-:L1ME4a`)
- **Evidence**: exploratory tail-model candidate (splicing) | empirical q = `0.0862` | tail-model q = `0.0328`
- **Top functionality**: `splicing` | **Plotted biosample**: `omental fat pad` (`UBERON:0010414`)
- **ISM readout**: `SPLICE_SITES` track `acceptor` (plotted biosample has no track for this output; strongest track across all biosamples used)
- **ISM peak 15-bp sequence** (centered at 1-based `160536842`): `CATAGTCTACAAAAA`
- Track overlay: `dissect_M4_tier1_non_cCRE_281750_tracks.png`
- ISM SeqLogo: `dissect_M4_tier1_non_cCRE_281750_ism.png`

## 4b. AlphaGenome v2 follow-up

Returned scores for 40 of 40 selected copies. See `stage3_coverage.tsv` for evidence labels and missing results. The single-seed follow-up uses the leading v1 tissue where supported or a fallback from the same functionality. Feature counts vary by output, and there are no v2 controls. These maxima are exploratory. Full results are in `stage3_v2_followup.tsv`.

| pilot_label                     | repName   | evidence               | biosample_name   | condition_curie   | condition_is_top_v1_tissue   | v2_output_type     |   v2_best_raw_score |   v2_n_features_scored | v2_top_target   |
|:--------------------------------|:----------|:-----------------------|:-----------------|:------------------|:-----------------------------|:-------------------|--------------------:|-----------------------:|:----------------|
| M3_tier2_other_cCRE_prom_207060 | L1M7      | tail_model_exploratory | A673             | EFO:0002106       | True                         | METHYLATION        |          1.01543    |                     12 | CpG:111484681   |
| M3_tier2_other_cCRE_prom_207060 | L1M7      | tail_model_exploratory | A673             | EFO:0002106       | True                         | SC_ATAC            |         -2.22195    |                      5 |                 |
| M3_tier2_other_cCRE_prom_207060 | L1M7      | tail_model_exploratory | A673             | EFO:0002106       | True                         | SC_GENE_EXPRESSION |         -0.546606   |                    105 | ENSG00000239311 |
| M3_tier2_other_cCRE_prom_207060 | L1M7      | tail_model_exploratory | A673             | EFO:0002106       | True                         | RNA_SEQ            |         -0.162852   |                     75 | CD96            |
| M3_tier2_other_cCRE_prom_207060 | L1M7      | tail_model_exploratory | A673             | EFO:0002106       | True                         | CAGE               |         -0.17761    |                      4 |                 |
| M3_tier2_other_cCRE_prom_207060 | L1M7      | tail_model_exploratory | A673             | EFO:0002106       | True                         | ATAC               |         -2.42764    |                      2 |                 |
| M3_tier2_other_cCRE_prom_207060 | L1M7      | tail_model_exploratory | A673             | EFO:0002106       | True                         | DNASE              |         -3.52913    |                      2 |                 |
| M3_tier2_other_cCRE_prom_207060 | L1M7      | tail_model_exploratory | A673             | EFO:0002106       | True                         | CHIP_TF            |         -2.89625    |                    911 | POLR2G          |
| M3_tier2_other_cCRE_prom_207060 | L1M7      | tail_model_exploratory | A673             | EFO:0002106       | True                         | CHIP_HISTONE       |         -3.21305    |                     43 | H3K27ac         |
| M3_tier2_other_cCRE_prom_207060 | L1M7      | tail_model_exploratory | A673             | EFO:0002106       | True                         | SPLICE_SITES       |          0.00478709 |                      2 | CD96            |
| M3_tier2_other_cCRE_prom_43925  | L1MA2     | tail_model_exploratory | Caki2            | EFO:0002150       | True                         | METHYLATION        |         -0.426454   |                      8 | CpG:74682341    |
| M3_tier2_other_cCRE_prom_43925  | L1MA2     | tail_model_exploratory | Caki2            | EFO:0002150       | True                         | SC_ATAC            |         -4.45164    |                      5 |                 |
| M3_tier2_other_cCRE_prom_43925  | L1MA2     | tail_model_exploratory | Caki2            | EFO:0002150       | True                         | SC_GENE_EXPRESSION |         -0.292535   |                    112 | BTC             |
| M3_tier2_other_cCRE_prom_43925  | L1MA2     | tail_model_exploratory | Caki2            | EFO:0002150       | True                         | RNA_SEQ            |         -0.370136   |                     80 | BTC             |
| M3_tier2_other_cCRE_prom_43925  | L1MA2     | tail_model_exploratory | Caki2            | EFO:0002150       | True                         | CAGE               |         -0.371936   |                      4 |                 |
| M3_tier2_other_cCRE_prom_43925  | L1MA2     | tail_model_exploratory | Caki2            | EFO:0002150       | True                         | ATAC               |         -3.27811    |                      2 |                 |
| M3_tier2_other_cCRE_prom_43925  | L1MA2     | tail_model_exploratory | Caki2            | EFO:0002150       | True                         | DNASE              |         -5.19599    |                      2 |                 |
| M3_tier2_other_cCRE_prom_43925  | L1MA2     | tail_model_exploratory | Caki2            | EFO:0002150       | True                         | CHIP_TF            |         -3.00863    |                    911 | ZNF687          |
| M3_tier2_other_cCRE_prom_43925  | L1MA2     | tail_model_exploratory | Caki2            | EFO:0002150       | True                         | CHIP_HISTONE       |         -3.78004    |                     43 | H3K27ac         |
| M2_tier3_CTCF_exon_UTR_37095    | L1PA16    | tail_model_exploratory | H1-hESC          | EFO:0003042       | True                         | METHYLATION        |          1.13296    |                     16 | CpG:52570434    |
| M2_tier3_CTCF_exon_UTR_37095    | L1PA16    | tail_model_exploratory | H1-hESC          | EFO:0003042       | True                         | SC_ATAC            |         -1.67111    |                      5 |                 |
| M2_tier3_CTCF_exon_UTR_37095    | L1PA16    | tail_model_exploratory | H1-hESC          | EFO:0003042       | True                         | SC_GENE_EXPRESSION |         -2.25571    |                    217 | ENSG00000291255 |
| M2_tier3_CTCF_exon_UTR_37095    | L1PA16    | tail_model_exploratory | H1-hESC          | EFO:0003042       | True                         | RNA_SEQ            |         -1.44841    |                    160 | ENSG00000291255 |
| M2_tier3_CTCF_exon_UTR_37095    | L1PA16    | tail_model_exploratory | H1-hESC          | EFO:0003042       | True                         | CAGE               |         -0.0819542  |                      4 |                 |
| M2_tier3_CTCF_exon_UTR_37095    | L1PA16    | tail_model_exploratory | H1-hESC          | EFO:0003042       | True                         | ATAC               |         -1.34836    |                      2 |                 |
| M2_tier3_CTCF_exon_UTR_37095    | L1PA16    | tail_model_exploratory | H1-hESC          | EFO:0003042       | True                         | DNASE              |         -1.37475    |                      2 |                 |
| M2_tier3_CTCF_exon_UTR_37095    | L1PA16    | tail_model_exploratory | H1-hESC          | EFO:0003042       | True                         | CHIP_TF            |         -2.25146    |                    911 | RAD21           |
| M2_tier3_CTCF_exon_UTR_37095    | L1PA16    | tail_model_exploratory | H1-hESC          | EFO:0003042       | True                         | CHIP_HISTONE       |         -2.38569    |                     43 | H3K4me2         |
| M3_tier2_other_cCRE_prom_552342 | L1ME4b    | tail_model_exploratory | HepG2            | EFO:0001187       | True                         | METHYLATION        |          2.85295    |                     50 | CpG:65306060    |
| M3_tier2_other_cCRE_prom_552342 | L1ME4b    | tail_model_exploratory | HepG2            | EFO:0001187       | True                         | SC_ATAC            |         -3.82602    |                      5 |                 |
| M3_tier2_other_cCRE_prom_552342 | L1ME4b    | tail_model_exploratory | HepG2            | EFO:0001187       | True                         | SC_GENE_EXPRESSION |         -0.850519   |                    714 | ENSG00000287917 |
| M3_tier2_other_cCRE_prom_552342 | L1ME4b    | tail_model_exploratory | HepG2            | EFO:0001187       | True                         | RNA_SEQ            |         -1.2274     |                    515 | ENSG00000287917 |
| M3_tier2_other_cCRE_prom_552342 | L1ME4b    | tail_model_exploratory | HepG2            | EFO:0001187       | True                         | CAGE               |         -1.61279    |                      4 |                 |
| M3_tier2_other_cCRE_prom_552342 | L1ME4b    | tail_model_exploratory | HepG2            | EFO:0001187       | True                         | ATAC               |         -4.02927    |                      2 |                 |
| M3_tier2_other_cCRE_prom_552342 | L1ME4b    | tail_model_exploratory | HepG2            | EFO:0001187       | True                         | DNASE              |         -5.11843    |                      2 |                 |
| M3_tier2_other_cCRE_prom_552342 | L1ME4b    | tail_model_exploratory | HepG2            | EFO:0001187       | True                         | CHIP_TF            |         -5.95254    |                    911 | FOXA1           |
| M3_tier2_other_cCRE_prom_552342 | L1ME4b    | tail_model_exploratory | HepG2            | EFO:0001187       | True                         | CHIP_HISTONE       |         -5.17182    |                     43 | H3K4me2         |
| M3_tier2_other_cCRE_prom_552342 | L1ME4b    | tail_model_exploratory | HepG2            | EFO:0001187       | True                         | SPLICE_SITES       |          0.0709677  |                      2 | ENSG00000285816 |
| M1_tier4_PLS_pELS_16847         | L1PA2     | tail_model_exploratory | K562             | EFO:0002067       | True                         | METHYLATION        |         -1.65196    |                     14 | CpG:27219085    |
| M1_tier4_PLS_pELS_16847         | L1PA2     | tail_model_exploratory | K562             | EFO:0002067       | True                         | SC_ATAC            |         -2.64992    |                      5 |                 |
| M1_tier4_PLS_pELS_16847         | L1PA2     | tail_model_exploratory | K562             | EFO:0002067       | True                         | SC_GENE_EXPRESSION |         -3.9934     |                     98 | BBOX1-AS1       |
| M1_tier4_PLS_pELS_16847         | L1PA2     | tail_model_exploratory | K562             | EFO:0002067       | True                         | RNA_SEQ            |         -4.2916     |                     75 | BBOX1-AS1       |
| M1_tier4_PLS_pELS_16847         | L1PA2     | tail_model_exploratory | K562             | EFO:0002067       | True                         | CAGE               |         -0.986721   |                      4 |                 |
| M1_tier4_PLS_pELS_16847         | L1PA2     | tail_model_exploratory | K562             | EFO:0002067       | True                         | ATAC               |         -1.7745     |                      2 |                 |
| M1_tier4_PLS_pELS_16847         | L1PA2     | tail_model_exploratory | K562             | EFO:0002067       | True                         | DNASE              |         -0.58227    |                      2 |                 |
| M1_tier4_PLS_pELS_16847         | L1PA2     | tail_model_exploratory | K562             | EFO:0002067       | True                         | CHIP_TF            |         -5.25345    |                    911 | POLR2G          |
| M1_tier4_PLS_pELS_16847         | L1PA2     | tail_model_exploratory | K562             | EFO:0002067       | True                         | CHIP_HISTONE       |         -3.62057    |                     43 | H3K4me3         |
| M3_tier2_other_cCRE_prom_503211 | L1PA2     | tail_model_exploratory | K562             | EFO:0002067       | True                         | METHYLATION        |         -2.16996    |                     20 | CpG:75375447    |
| M3_tier2_other_cCRE_prom_503211 | L1PA2     | tail_model_exploratory | K562             | EFO:0002067       | True                         | SC_ATAC            |         -3.67093    |                      5 |                 |
| M3_tier2_other_cCRE_prom_503211 | L1PA2     | tail_model_exploratory | K562             | EFO:0002067       | True                         | SC_GENE_EXPRESSION |         -2.24873    |                    133 | SLC44A5         |
| M3_tier2_other_cCRE_prom_503211 | L1PA2     | tail_model_exploratory | K562             | EFO:0002067       | True                         | RNA_SEQ            |         -3.09346    |                     95 | SLC44A5         |
| M3_tier2_other_cCRE_prom_503211 | L1PA2     | tail_model_exploratory | K562             | EFO:0002067       | True                         | CAGE               |         -1.10285    |                      4 |                 |
| M3_tier2_other_cCRE_prom_503211 | L1PA2     | tail_model_exploratory | K562             | EFO:0002067       | True                         | ATAC               |         -2.6884     |                      2 |                 |
| M3_tier2_other_cCRE_prom_503211 | L1PA2     | tail_model_exploratory | K562             | EFO:0002067       | True                         | DNASE              |         -2.62688    |                      2 |                 |
| M3_tier2_other_cCRE_prom_503211 | L1PA2     | tail_model_exploratory | K562             | EFO:0002067       | True                         | CHIP_TF            |         -4.61463    |                    911 | RBFOX2          |
| M3_tier2_other_cCRE_prom_503211 | L1PA2     | tail_model_exploratory | K562             | EFO:0002067       | True                         | CHIP_HISTONE       |         -3.98292    |                     43 | H3K4me3         |
| M3_tier2_other_cCRE_prom_503211 | L1PA2     | tail_model_exploratory | K562             | EFO:0002067       | True                         | SPLICE_SITES       |          0.865288   |                      2 | SLC44A5         |
| M3_tier2_other_cCRE_prom_532127 | L1ME2     | tail_model_exploratory | HCT116           | EFO:0002824       | True                         | METHYLATION        |          0.050359   |                      8 | CpG:116307622   |
| M3_tier2_other_cCRE_prom_532127 | L1ME2     | tail_model_exploratory | HCT116           | EFO:0002824       | True                         | SC_ATAC            |         -0.0195222  |                      5 |                 |
| M3_tier2_other_cCRE_prom_532127 | L1ME2     | tail_model_exploratory | HCT116           | EFO:0002824       | True                         | SC_GENE_EXPRESSION |         -0.101384   |                    147 | ENSG00000250015 |
| M3_tier2_other_cCRE_prom_532127 | L1ME2     | tail_model_exploratory | HCT116           | EFO:0002824       | True                         | RNA_SEQ            |         -0.481018   |                    105 | ENSG00000250015 |
| M3_tier2_other_cCRE_prom_532127 | L1ME2     | tail_model_exploratory | HCT116           | EFO:0002824       | True                         | CAGE               |         -0.0491228  |                      4 |                 |
| M3_tier2_other_cCRE_prom_532127 | L1ME2     | tail_model_exploratory | HCT116           | EFO:0002824       | True                         | ATAC               |         -0.0989769  |                      2 |                 |
| M3_tier2_other_cCRE_prom_532127 | L1ME2     | tail_model_exploratory | HCT116           | EFO:0002824       | True                         | DNASE              |         -0.18858    |                      2 |                 |
| M3_tier2_other_cCRE_prom_532127 | L1ME2     | tail_model_exploratory | HCT116           | EFO:0002824       | True                         | CHIP_TF            |         -0.886415   |                    911 | SETDB1          |
| M3_tier2_other_cCRE_prom_532127 | L1ME2     | tail_model_exploratory | HCT116           | EFO:0002824       | True                         | CHIP_HISTONE       |         -1.38316    |                     43 | H3K9me3         |
| M3_tier2_other_cCRE_prom_532127 | L1ME2     | tail_model_exploratory | HCT116           | EFO:0002824       | True                         | SPLICE_SITES       |          0.056064   |                      2 | COMMD10         |
| M4_tier1_non_cCRE_281750        | L1ME4a    | tail_model_exploratory | omental fat pad  | UBERON:0010414    | True                         | METHYLATION        |          0.179918   |                     10 | CpG:160536823   |
| M4_tier1_non_cCRE_281750        | L1ME4a    | tail_model_exploratory | omental fat pad  | UBERON:0010414    | True                         | SC_ATAC            |         -0.0220337  |                      5 |                 |
| M4_tier1_non_cCRE_281750        | L1ME4a    | tail_model_exploratory | omental fat pad  | UBERON:0010414    | True                         | SC_GENE_EXPRESSION |          0.0291901  |                    140 | KPNA4           |
| M4_tier1_non_cCRE_281750        | L1ME4a    | tail_model_exploratory | omental fat pad  | UBERON:0010414    | True                         | RNA_SEQ            |         -0.0204878  |                    110 | KPNA4           |
| M4_tier1_non_cCRE_281750        | L1ME4a    | tail_model_exploratory | omental fat pad  | UBERON:0010414    | True                         | CAGE               |          0.277752   |                      4 |                 |
| M4_tier1_non_cCRE_281750        | L1ME4a    | tail_model_exploratory | omental fat pad  | UBERON:0010414    | True                         | ATAC               |         -0.0797441  |                      2 |                 |
| M4_tier1_non_cCRE_281750        | L1ME4a    | tail_model_exploratory | omental fat pad  | UBERON:0010414    | True                         | DNASE              |          0.0580578  |                      2 |                 |
| M4_tier1_non_cCRE_281750        | L1ME4a    | tail_model_exploratory | omental fat pad  | UBERON:0010414    | True                         | CHIP_TF            |          0.169539   |                    911 | POLR2AphosphoS5 |
| M4_tier1_non_cCRE_281750        | L1ME4a    | tail_model_exploratory | omental fat pad  | UBERON:0010414    | True                         | CHIP_HISTONE       |         -0.208648   |                     43 | H3K36me3        |
| M4_tier1_non_cCRE_281750        | L1ME4a    | tail_model_exploratory | omental fat pad  | UBERON:0010414    | True                         | SPLICE_SITES       |          0.979278   |                      2 | KPNA4           |
| M3_tier2_other_cCRE_prom_423384 | HAL1b     | tail_model_exploratory | A673             | EFO:0002106       | False                        | METHYLATION        |          0.477613   |                     22 | CpG:132782373   |
| M3_tier2_other_cCRE_prom_423384 | HAL1b     | tail_model_exploratory | A673             | EFO:0002106       | False                        | SC_ATAC            |         -0.417592   |                      5 |                 |
| M3_tier2_other_cCRE_prom_423384 | HAL1b     | tail_model_exploratory | A673             | EFO:0002106       | False                        | SC_GENE_EXPRESSION |         -0.0123208  |                    322 | SEPTIN8         |

## 5. Genome-Wide Scale-Up Projections

Linear extrapolation from this run's median API latencies, assuming 4 concurrent requests and ignoring client-side overhead and throttling (measured wall time was about 2-3x higher).

| Genome-Wide Tier | Approx. Copies | Stage 1 (Atlas AVI) Est. Wall Time | Stage 2 (K=3) Est. Wall Time (if run on top 10%) |
|---|---:|---:|---:|
| Focused Subfamily / Gene-Panel Screen | 1,000 | ~0.1 h | ~0.0 h |
| High-Priority cCRE + Exonized TE Screen | 25,000 | ~3.3 h | ~1.0 h |
| Broad cCRE-Overlapping Genome-Wide Pool | 100,000 | ~13.4 h | ~4.1 h |
