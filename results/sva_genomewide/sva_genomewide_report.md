# AlphaGenome Human Retrotransposon Regulatory Screen — SVA Genomewide Report

> **Research Use Only**: Generated with AlphaGenome (non-clinical research tool; terms at https://deepmind.google.com/science/alphagenome/). All findings reflect predicted molecular/regulatory effects.

## 1. Genome-Wide `hg38` Catalog Summary

- **Total canonical hg38 retrotransposon copies**: `4,021,033`
- **ENCODE cCRE-overlapping copies**: `1,269,530`
- **Young copies flagged for short-read mappability risk (divergence/subfamily proxy, not a mappability track)**: `44,520`
- **By TE class**: `{'LINE': 1516226, 'SINE': 1779233, 'Retroposon': 5397, 'LTR': 720177}`
- **By genomic compartment**: `{'intergenic_distal_500kb': 1006369, 'promoter_2kb': 433644, 'gene_desert': 350763, 'intergenic_proximal_50kb': 643103, 'exon_overlap': 98374, 'intronic': 1443348, 'utr_overlap': 45432}`

## 2. Cohort & Calibration Across All 8 Functionalities

- **Copies analysed**: `1381` (`504` discovery, `877` matched negative controls), all with exactly `K=3` shuffle seeds
- **Reference coverage** — 0 / 504 discoveries and 0 / 877 controls. The BH family contains 0 copy × functionality comparisons.

**Untestable.** No reference stratum meets the support and length requirements. Only descriptive effects are available.

**Interpretation.** These are model screens. Discovery selection can use the same model and cCRE enrichment. The controls lack cCRE overlap. Neither BH column establishes discovery FDR for selected loci, and the results do not estimate genome-wide prevalence. Unsupported copies have no empirical comparison.

### Methods

Each statistic is the largest eligible absolute mean over tracks. A retained track must replicate with consistent sign. Missing seed rows count as zero. Promoter, accessibility, TF and histone effects require a negative shuffled-minus-reference score. Splicing, 3D and polyadenylation use unsigned magnitudes.

Reference strata use repeat family, catalog compartment and perturbed length. At least 80 controls and a median length ratio within a factor of 1.25 are required. The magnitude filter assigns p = 1 before BH while the raw empirical ranks remain available. Exploratory extrapolation uses a pooled-shape Pareto tail beyond the largest control where supported, bounded below by 1/(20n).

Tissue counts use sign-consistent retained scores, including top-25 rows below the storage threshold. The run-wide biosample panel is a descriptive denominator. A missing cached score cannot establish absence of activity.

### Selection sensitivity

0 of 137 non-cCRE discoveries with Atlas data have at least 80 comparable controls on other chromosomes.
The separate `atlas_sensitivity.tsv` compares non-cCRE copies within family and compartment, length within a factor of 1.25 and maximum AVI within two Phred units. It excludes the focal chromosome. This diagnostic cannot reproduce selection on individual functionality maxima.

### Group contrasts

Two-sided stratified rank comparisons describe selection-associated shifts. The win probability counts ties as half. The chromosome range omits each chromosome in turn and is a sensitivity diagnostic. Strict maximum expectations use within-stratum label permutations with ties.

_No subset has 10 testable discoveries._

### Ranked testable copies
No testable discovery copies to rank.

### Functionality Breakdown by Cohort Group (`negative_control` rows: controls called when tested against the other controls; `tau` is descriptive only)

| functionality           | pilot_group               |   n_tes |   n_testable |   n_passes_mag |   n_empirical_hits |   n_tail_model_hits |   n_exceed_all_controls |   median_abs_raw |   max_abs_raw |   median_tau |   empirical_p_cutoff |   tail_model_p_cutoff |   hit_rate |
|:------------------------|:--------------------------|--------:|-------------:|---------------:|-------------------:|--------------------:|------------------------:|-----------------:|--------------:|-------------:|---------------------:|----------------------:|-----------:|
| chromatin_3d            | discovery_ccre_enhancer   |     188 |            0 |             70 |                  0 |                   0 |                       0 |        0.0214981 |     0.0938046 |      0.4285  |                    0 |                     0 |        nan |
| chromatin_3d            | discovery_ccre_insulator  |       6 |            0 |              4 |                  0 |                   0 |                       0 |        0.0362069 |     0.13815   |      0.40445 |                    0 |                     0 |        nan |
| chromatin_3d            | discovery_ccre_other      |     146 |            0 |             64 |                  0 |                   0 |                       0 |        0.0228526 |     0.107648  |      0.4245  |                    0 |                     0 |        nan |
| chromatin_3d            | discovery_ccre_promoter   |       3 |            0 |              0 |                  0 |                   0 |                       0 |        0.0189066 |     0.0203033 |      0.4794  |                    0 |                     0 |        nan |
| chromatin_3d            | discovery_non_ccre_genome |      81 |            0 |             38 |                  0 |                   0 |                       0 |        0.0245142 |     0.152715  |      0.3817  |                    0 |                     0 |        nan |
| chromatin_3d            | discovery_novel_non_ccre  |      27 |            0 |              7 |                  0 |                   0 |                       0 |        0.012848  |     0.0860108 |      0.3785  |                    0 |                     0 |        nan |
| chromatin_3d            | discovery_splicing_exon   |      30 |            0 |             19 |                  0 |                   0 |                       0 |        0.031222  |     0.0759053 |      0.44935 |                    0 |                     0 |        nan |
| chromatin_3d            | discovery_utr_polyA       |      23 |            0 |             10 |                  0 |                   0 |                       0 |        0.0219878 |     0.0705912 |      0.4404  |                    0 |                     0 |        nan |
| chromatin_3d            | negative_control          |     877 |            0 |            224 |                  0 |                   0 |                       0 |        0.0104353 |     0.13619   |      0.3884  |                    0 |                     0 |        nan |
| chromatin_accessibility | discovery_ccre_enhancer   |     188 |            0 |            110 |                  0 |                   0 |                       0 |        0.48395   |     5.16666   |      0.9925  |                    0 |                     0 |        nan |
| chromatin_accessibility | discovery_ccre_insulator  |       6 |            0 |              3 |                  0 |                   0 |                       0 |        0.232065  |     4.35999   |      0.9578  |                    0 |                     0 |        nan |
| chromatin_accessibility | discovery_ccre_other      |     146 |            0 |             44 |                  0 |                   0 |                       0 |        0         |     4.78785   |      0.9963  |                    0 |                     0 |        nan |
| chromatin_accessibility | discovery_ccre_promoter   |       3 |            0 |              1 |                  0 |                   0 |                       0 |        0         |     3.87708   |      0.9698  |                    0 |                     0 |        nan |
| chromatin_accessibility | discovery_non_ccre_genome |      81 |            0 |             26 |                  0 |                   0 |                       0 |        0         |     2.64661   |      0.9978  |                    0 |                     0 |        nan |
| chromatin_accessibility | discovery_novel_non_ccre  |      27 |            0 |             11 |                  0 |                   0 |                       0 |        0         |     2.28202   |      0.97935 |                    0 |                     0 |        nan |
| chromatin_accessibility | discovery_splicing_exon   |      30 |            0 |              6 |                  0 |                   0 |                       0 |        0         |     2.12628   |      0.9924  |                    0 |                     0 |        nan |
| chromatin_accessibility | discovery_utr_polyA       |      23 |            0 |              5 |                  0 |                   0 |                       0 |        0         |     1.01996   |      0.9608  |                    0 |                     0 |        nan |
| chromatin_accessibility | negative_control          |     877 |            0 |            246 |                  0 |                   0 |                       0 |        0         |     3.28338   |      0.9856  |                    0 |                     0 |        nan |
| gene_expression         | discovery_ccre_enhancer   |     188 |            0 |            120 |                  0 |                   0 |                       0 |        0.154381  |     1.96735   |      0.8694  |                    0 |                     0 |        nan |
| gene_expression         | discovery_ccre_insulator  |       6 |            0 |              4 |                  0 |                   0 |                       0 |        0.340956  |     1.13073   |      0.8841  |                    0 |                     0 |        nan |
| gene_expression         | discovery_ccre_other      |     146 |            0 |             92 |                  0 |                   0 |                       0 |        0.147556  |     1.98238   |      0.9038  |                    0 |                     0 |        nan |
| gene_expression         | discovery_ccre_promoter   |       3 |            0 |              3 |                  0 |                   0 |                       0 |        1.01951   |     1.56394   |      0.9074  |                    0 |                     0 |        nan |
| gene_expression         | discovery_non_ccre_genome |      81 |            0 |             40 |                  0 |                   0 |                       0 |        0.0997761 |     2.61893   |      0.9326  |                    0 |                     0 |        nan |
| gene_expression         | discovery_novel_non_ccre  |      27 |            0 |             17 |                  0 |                   0 |                       0 |        0.176403  |     1.30572   |      0.9301  |                    0 |                     0 |        nan |
| gene_expression         | discovery_splicing_exon   |      30 |            0 |             27 |                  0 |                   0 |                       0 |        1.00123   |     2.29865   |      0.74385 |                    0 |                     0 |        nan |
| gene_expression         | discovery_utr_polyA       |      23 |            0 |             17 |                  0 |                   0 |                       0 |        0.359948  |     1.39986   |      0.7223  |                    0 |                     0 |        nan |
| gene_expression         | negative_control          |     877 |            0 |            298 |                  0 |                   0 |                       0 |        0.0499748 |     2.85328   |      0.9617  |                    0 |                     0 |        nan |
| histone_marks           | discovery_ccre_enhancer   |     188 |            0 |            179 |                  0 |                   0 |                       0 |        1.36037   |     3.37402   |      0.94655 |                    0 |                     0 |        nan |
| histone_marks           | discovery_ccre_insulator  |       6 |            0 |              6 |                  0 |                   0 |                       0 |        1.4631    |     2.46199   |      0.9477  |                    0 |                     0 |        nan |
| histone_marks           | discovery_ccre_other      |     146 |            0 |            133 |                  0 |                   0 |                       0 |        1.08372   |     3.3602    |      0.9661  |                    0 |                     0 |        nan |
| histone_marks           | discovery_ccre_promoter   |       3 |            0 |              3 |                  0 |                   0 |                       0 |        1.74398   |     2.19531   |      0.9597  |                    0 |                     0 |        nan |
| histone_marks           | discovery_non_ccre_genome |      81 |            0 |             65 |                  0 |                   0 |                       0 |        0.872933  |     3.32525   |      0.96935 |                    0 |                     0 |        nan |
| histone_marks           | discovery_novel_non_ccre  |      27 |            0 |             23 |                  0 |                   0 |                       0 |        0.936537  |     2.5214    |      0.9746  |                    0 |                     0 |        nan |
| histone_marks           | discovery_splicing_exon   |      30 |            0 |             23 |                  0 |                   0 |                       0 |        0.571609  |     2.65659   |      0.9651  |                    0 |                     0 |        nan |
| histone_marks           | discovery_utr_polyA       |      23 |            0 |             16 |                  0 |                   0 |                       0 |        0.893022  |     2.50117   |      0.9666  |                    0 |                     0 |        nan |
| histone_marks           | negative_control          |     877 |            0 |            457 |                  0 |                   0 |                       0 |        0.274164  |     3.824     |      0.9742  |                    0 |                     0 |        nan |
| polyadenylation         | discovery_ccre_enhancer   |     188 |            0 |             28 |                  0 |                   0 |                       0 |        0         |     4.07486   |      0.95815 |                    0 |                     0 |        nan |
| polyadenylation         | discovery_ccre_insulator  |       6 |            0 |              1 |                  0 |                   0 |                       0 |        0         |     0.139467  |      0.79435 |                    0 |                     0 |        nan |
| polyadenylation         | discovery_ccre_other      |     146 |            0 |             16 |                  0 |                   0 |                       0 |        0         |     2.2797    |      0.9607  |                    0 |                     0 |        nan |
| polyadenylation         | discovery_ccre_promoter   |       3 |            0 |              0 |                  0 |                   0 |                       0 |        0         |     0         |    nan       |                    0 |                     0 |        nan |
| polyadenylation         | discovery_non_ccre_genome |      81 |            0 |              5 |                  0 |                   0 |                       0 |        0         |     0.782349  |      0.96435 |                    0 |                     0 |        nan |
| polyadenylation         | discovery_novel_non_ccre  |      27 |            0 |              1 |                  0 |                   0 |                       0 |        0         |     5.05784   |      0.97205 |                    0 |                     0 |        nan |
| polyadenylation         | discovery_splicing_exon   |      30 |            0 |              3 |                  0 |                   0 |                       0 |        0         |     0.695251  |      0.9599  |                    0 |                     0 |        nan |
| polyadenylation         | discovery_utr_polyA       |      23 |            0 |             10 |                  0 |                   0 |                       0 |        0.0589965 |     5.18199   |      0.9197  |                    0 |                     0 |        nan |
| polyadenylation         | negative_control          |     877 |            0 |             13 |                  0 |                   0 |                       0 |        0         |     0.310655  |      0.96955 |                    0 |                     0 |        nan |
| splicing                | discovery_ccre_enhancer   |     188 |            0 |             89 |                  0 |                   0 |                       0 |        0.0736135 |     5.73177   |      0.5372  |                    0 |                     0 |        nan |
| splicing                | discovery_ccre_insulator  |       6 |            0 |              3 |                  0 |                   0 |                       0 |        0.185546  |     4.02669   |      0.3456  |                    0 |                     0 |        nan |
| splicing                | discovery_ccre_other      |     146 |            0 |             74 |                  0 |                   0 |                       0 |        0.106608  |     4.54427   |      0.50225 |                    0 |                     0 |        nan |
| splicing                | discovery_ccre_promoter   |       3 |            0 |              1 |                  0 |                   0 |                       0 |        0         |     2.29915   |      0.4745  |                    0 |                     0 |        nan |
| splicing                | discovery_non_ccre_genome |      81 |            0 |             33 |                  0 |                   0 |                       0 |        0         |     4.01693   |      0.5302  |                    0 |                     0 |        nan |
| splicing                | discovery_novel_non_ccre  |      27 |            0 |             15 |                  0 |                   0 |                       0 |        0.133299  |     4.7487    |      0.4305  |                    0 |                     0 |        nan |
| splicing                | discovery_splicing_exon   |      30 |            0 |             14 |                  0 |                   0 |                       0 |        0.0453084 |     3.95247   |      0.4016  |                    0 |                     0 |        nan |
| splicing                | discovery_utr_polyA       |      23 |            0 |             22 |                  0 |                   0 |                       0 |        1.45996   |     5.17969   |      0.3762  |                    0 |                     0 |        nan |
| splicing                | negative_control          |     877 |            0 |            223 |                  0 |                   0 |                       0 |        0         |     2.99479   |      0.80295 |                    0 |                     0 |        nan |
| tf_binding              | discovery_ccre_enhancer   |     188 |            0 |            175 |                  0 |                   0 |                       0 |        1.21685   |     4.4488    |      0.9875  |                    0 |                     0 |        nan |
| tf_binding              | discovery_ccre_insulator  |       6 |            0 |              6 |                  0 |                   0 |                       0 |        1.14308   |     6.18643   |      0.98565 |                    0 |                     0 |        nan |
| tf_binding              | discovery_ccre_other      |     146 |            0 |            124 |                  0 |                   0 |                       0 |        1.00957   |     6.09541   |      0.991   |                    0 |                     0 |        nan |
| tf_binding              | discovery_ccre_promoter   |       3 |            0 |              3 |                  0 |                   0 |                       0 |        1.01541   |     3.39087   |      0.9838  |                    0 |                     0 |        nan |
| tf_binding              | discovery_non_ccre_genome |      81 |            0 |             51 |                  0 |                   0 |                       0 |        0.651766  |     6.06205   |      0.9877  |                    0 |                     0 |        nan |
| tf_binding              | discovery_novel_non_ccre  |      27 |            0 |             17 |                  0 |                   0 |                       0 |        0.611777  |     2.68423   |      0.989   |                    0 |                     0 |        nan |
| tf_binding              | discovery_splicing_exon   |      30 |            0 |             15 |                  0 |                   0 |                       0 |        0.325546  |     3.80267   |      0.9922  |                    0 |                     0 |        nan |
| tf_binding              | discovery_utr_polyA       |      23 |            0 |             15 |                  0 |                   0 |                       0 |        0.884626  |     2.32588   |      0.9877  |                    0 |                     0 |        nan |
| tf_binding              | negative_control          |     877 |            0 |            599 |                  0 |                   0 |                       0 |        0.48931   |     4.32655   |      0.9832  |                    0 |                     0 |        nan |
| tss_promoter            | discovery_ccre_enhancer   |     188 |            0 |             85 |                  0 |                   0 |                       0 |        0.107116  |     4.44301   |      0.9931  |                    0 |                     0 |        nan |
| tss_promoter            | discovery_ccre_insulator  |       6 |            0 |              3 |                  0 |                   0 |                       0 |        0.323238  |     1.04145   |      0.98405 |                    0 |                     0 |        nan |
| tss_promoter            | discovery_ccre_other      |     146 |            0 |             48 |                  0 |                   0 |                       0 |        0         |     4.7783    |      0.99225 |                    0 |                     0 |        nan |
| tss_promoter            | discovery_ccre_promoter   |       3 |            0 |              2 |                  0 |                   0 |                       0 |        0.266424  |     1.22116   |      0.97715 |                    0 |                     0 |        nan |
| tss_promoter            | discovery_non_ccre_genome |      81 |            0 |             19 |                  0 |                   0 |                       0 |        0         |     4.17372   |      0.9953  |                    0 |                     0 |        nan |
| tss_promoter            | discovery_novel_non_ccre  |      27 |            0 |              7 |                  0 |                   0 |                       0 |        0         |     1.96477   |      0.9877  |                    0 |                     0 |        nan |
| tss_promoter            | discovery_splicing_exon   |      30 |            0 |              7 |                  0 |                   0 |                       0 |        0         |     0.907547  |      0.9841  |                    0 |                     0 |        nan |
| tss_promoter            | discovery_utr_polyA       |      23 |            0 |              5 |                  0 |                   0 |                       0 |        0.0801104 |     1.65199   |      0.9966  |                    0 |                     0 |        nan |
| tss_promoter            | negative_control          |     877 |            0 |            137 |                  0 |                   0 |                       0 |        0         |     2.05788   |      0.9947  |                    0 |                     0 |        nan |

### Tissue × Functionality Combinations Among Called Copies (empirical and tail screens)

_No active tissue rows._

### Retrotransposon Subfamily Enrichment (exact test stratified by cCRE class x null stratum, BH FDR over all tested subfamilies)

_No eligible subfamily tests._

## 3. Visualizations

- Calibration across functionalities: `pilot_calibration_by_functionality.png`
- TE × Tissue heatmap (`gene_expression`): `te_x_tissue_gene_expression.png`
- TE × Tissue heatmap (`chromatin_accessibility`): `te_x_tissue_chromatin_accessibility.png`
- TE × Tissue heatmap (`tss_promoter`): `te_x_tissue_tss_promoter.png`
- TE × Tissue heatmap (`tf_binding`): `te_x_tissue_tf_binding.png`
- TE × Tissue heatmap (`splicing`): `te_x_tissue_splicing.png`

This offline rerun covers Stage 1 and Stage 2 statistics. No fresh Stage 3 follow-up was performed.

## 5. Genome-Wide Scale-Up Projections

Linear extrapolation from this run's median API latencies, assuming 4 concurrent requests and ignoring client-side overhead and throttling (measured wall time was about 2-3x higher).

| Genome-Wide Tier | Approx. Copies | Stage 1 (Atlas AVI) Est. Wall Time | Stage 2 (K=3) Est. Wall Time (if run on top 10%) |
|---|---:|---:|---:|
| Focused Subfamily / Gene-Panel Screen | 1,000 | ~0.2 h | ~0.0 h |
| High-Priority cCRE + Exonized TE Screen | 25,000 | ~5.6 h | ~1.0 h |
| Broad cCRE-Overlapping Genome-Wide Pool | 100,000 | ~22.3 h | ~4.0 h |
