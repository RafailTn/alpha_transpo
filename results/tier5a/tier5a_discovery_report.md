# AlphaGenome Human Retrotransposon Regulatory Screen — Pilot Report

> **Research Use Only**: Generated with AlphaGenome (non-clinical research tool; terms at https://deepmind.google.com/science/alphagenome/). All findings reflect predicted molecular/regulatory effects.

## 1. Genome-Wide `hg38` Catalog Summary

- **Total canonical hg38 retrotransposon copies**: `4,021,033`
- **ENCODE cCRE-overlapping copies**: `1,269,530`
- **Low-mappability young copies flagged (`milliDiv < 50`)**: `43,168`
- **By TE class**: `{'LINE': 1516226, 'SINE': 1779233, 'LTR': 720177, 'Retroposon': 5397}`
- **By genomic compartment**: `{'promoter_2kb': 433100, 'intergenic_distal_500kb': 987438, 'intergenic_proximal_50kb': 663387, 'exon_overlap': 98980, 'intronic': 1443303, 'utr_overlap': 45478, 'gene_desert': 349347}`

## 2. Pilot Cohort & Calibration Across All 8 Functionalities

- **Pilot copies scored**: `478`
- **Stage 1 (Atlas AVI) median latency per copy**: `2.09 s`
- **Stage 2 (1 Mb K=3 dinucleotide shuffle, all 12 scorers × all biosamples) median latency per copy**: `2.13 s`

### Top Ranked Retrotransposon Candidates (Overall)

| Rank | Label | Group | TE Subfamily | Class | Compartment | Top Functionality | Top Signed Δ | Emp Z | Top Tissue | Top Target / Gene | Stage 1 AVI Phred | Atlas Link |
|---:|---|---|---|---|---|---|---:|---:|---|---|---:|---|
| 1 | `ccre_PLS_promoter_153` | discovery_ccre_promoter | `LTR2` | LTR | exon_overlap | `gene_expression` | `-7.583` | `151.15` | K562 | `ENSG00000287719` | 25.0 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr18:8913784:A%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:K562) |
| 2 | `ccre_PLS_promoter_77` | discovery_ccre_promoter | `LTR66` | LTR | exon_overlap | `gene_expression` | `-7.229` | `144.06` | kidney | `ENSG00000287627` | 25.4 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr1:226542637:A%3EC&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:kidney) |
| 3 | `ccre_PLS_promoter_242` | discovery_ccre_promoter | `LTR35` | LTR | exon_overlap | `gene_expression` | `-6.501` | `129.50` | placenta | `LCMT1-AS2` | 25.8 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr16:25149093:C%3EA&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:cortex%20of%20kidney) |
| 4 | `ccre_PLS_promoter_2` | discovery_ccre_promoter | `MER61A` | LTR | exon_overlap | `gene_expression` | `-6.173` | `122.94` | H4 | `ENSG00000289575` | 26.5 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chrX:87728687:A%3ET&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:H4) |
| 5 | `ccre_PLS_promoter_323` | discovery_ccre_promoter | `LTR42` | LTR | utr_overlap | `gene_expression` | `+6.023` | `119.95` | Purkinje cell | `LTB4R2` | 24.0 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr14:24309107:T%3EC&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:Purkinje%20cell) |
| 6 | `gencode_utr_overlap_790` | discovery_utr_polyA | `LTR5A` | LTR | utr_overlap | `gene_expression` | `+5.658` | `112.66` | Purkinje cell | `CCDC127` | 22.5 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr5:197198:C%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 7 | `gencode_utr_overlap_953` | discovery_utr_polyA | `L1MA1` | LINE | utr_overlap | `gene_expression` | `+5.459` | `108.66` | Purkinje cell | `POLR1G` | 23.3 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr19:45410719:A%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 8 | `ccre_PLS_promoter_16` | discovery_ccre_promoter | `LTR1A2` | LTR | exon_overlap | `gene_expression` | `-5.230` | `104.08` | placenta | `LINC03020` | 25.9 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr8:70471025:T%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:placenta) |
| 9 | `ccre_PLS_promoter_232` | discovery_ccre_promoter | `LTR66` | LTR | exon_overlap | `gene_expression` | `-5.199` | `103.47` | colonic mucosa | `ENSG00000259342` | 29.5 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr15:45441978:T%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:CD14-positive%20monocyte) |
| 10 | `ccre_PLS_promoter_158` | discovery_ccre_promoter | `L2a` | LINE | exon_overlap | `gene_expression` | `-4.504` | `89.57` | heart | `ENSG00000286071` | 24.6 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr1:231847857:T%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:left%20ventricle%20myocardium%20inferior) |
| 11 | `ccre_PLS_promoter_52` | discovery_ccre_promoter | `LTR16E1` | LTR | exon_overlap | `gene_expression` | `-4.457` | `88.63` | IgD-negative memory B cell | `LINC01754` | 23.7 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr20:47412068:A%3EC&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:IgD-negative%20memory%20B%20cell) |
| 12 | `ccre_PLS_promoter_67` | discovery_ccre_promoter | `MLT1K` | LTR | exon_overlap | `gene_expression` | `-4.350` | `86.49` | K562 | `LINC01234` | 24.8 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr12:113773612:T%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:K562) |
| 13 | `ccre_PLS_promoter_301` | discovery_ccre_promoter | `L2b` | LINE | utr_overlap | `gene_expression` | `-4.217` | `83.82` | CD14-positive monocyte | `SPATC1` | 24.8 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr8:144012148:G%3ET&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:CD14-positive%20monocyte) |
| 14 | `ccre_PLS_promoter_11` | discovery_ccre_promoter | `L2c` | LINE | exon_overlap | `gene_expression` | `-4.182` | `83.13` | IgD-negative memory B cell | `ENSG00000228427` | 32.5 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chrX:71198264:T%3EC&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:IgD-negative%20memory%20B%20cell) |
| 15 | `ccre_PLS_promoter_248` | discovery_ccre_promoter | `MIRb` | SINE | exon_overlap | `gene_expression` | `-4.142` | `82.33` | heart | `ENSG00000288951` | 24.0 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr4:13840929:T%3EC&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:Right%20ventricle%20myocardium%20superior) |
| 16 | `ccre_PLS_promoter_238` | discovery_ccre_promoter | `L1PBa` | LINE | exon_overlap | `gene_expression` | `-3.984` | `79.17` | PC-9 | `ENSG00000286133` | 24.2 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr4:157823801:C%3EA&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:PC-9) |
| 17 | `gencode_exon_overlap_631` | discovery_splicing_exon | `L1MB3` | LINE | exon_overlap | `gene_expression` | `-3.345` | `66.40` | kidney | `ENSG00000272293` | 16.8 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr8:450742:T%3EC&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF) |
| 18 | `ccre_PLS_promoter_229` | discovery_ccre_promoter | `HERVH-int` | LTR | exon_overlap | `gene_expression` | `-3.342` | `66.33` | mesendoderm | `ENSG00000234273` | 18.4 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr7:109597039:A%3EC&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:HUES64) |
| 19 | `ccre_PLS_promoter_50` | discovery_ccre_promoter | `MIRc` | SINE | exon_overlap | `gene_expression` | `-3.284` | `65.16` | H7 | `LINC01162` | 25.6 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr7:20835507:A%3EC&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:H7) |
| 20 | `ccre_PLS_promoter_395` | discovery_ccre_promoter | `HERVH-int` | LTR | exon_overlap | `gene_expression` | `-3.162` | `62.73` | HCT116 | `ENSG00000250920` | 22.5 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr4:103558894:C%3EA&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:HCT116) |

### Functionality Breakdown (Positive vs. Negative vs. Discovery vs. Young Low-Mappability)

| functionality           | pilot_group              |   n_tes |   n_passes_mag |   n_empirical_hits |   median_abs_raw |   max_abs_raw |   median_tau |   null_mean |   null_sd |
|:------------------------|:-------------------------|--------:|---------------:|-------------------:|-----------------:|--------------:|-------------:|------------:|----------:|
| chromatin_3d            | discovery_ccre_enhancer  |     109 |             17 |                 16 |       0.00914939 |     0.391365  |      0.3958  |   0.0067294 |  0.01     |
| chromatin_3d            | discovery_ccre_insulator |      41 |              9 |                  8 |       0.011481   |     0.30216   |      0.426   |   0.0067294 |  0.01     |
| chromatin_3d            | discovery_ccre_promoter  |      93 |             15 |                 14 |       0.0101682  |     0.290211  |      0.4176  |   0.0067294 |  0.01     |
| chromatin_3d            | discovery_novel_non_ccre |      38 |              1 |                  1 |       0.0058531  |     0.0387738 |      0.3901  |   0.0067294 |  0.01     |
| chromatin_3d            | discovery_splicing_exon  |      42 |              1 |                  1 |       0.00647714 |     0.0563407 |      0.3546  |   0.0067294 |  0.01     |
| chromatin_3d            | discovery_utr_polyA      |      59 |              1 |                  1 |       0.00618184 |     0.0330558 |      0.3605  |   0.0067294 |  0.01     |
| chromatin_3d            | negative_control         |      68 |              1 |                  0 |       0.00604915 |     0.0258144 |      0.36675 |   0.0067294 |  0.01     |
| chromatin_3d            | young_mappability_probe  |      28 |              8 |                  7 |       0.0167198  |     0.0529971 |      0.37795 |   0.0067294 |  0.01     |
| chromatin_accessibility | discovery_ccre_enhancer  |     109 |            103 |                 67 |       1.94591    |     8.70133   |      0.7568  |   0.428371  |  0.581418 |
| chromatin_accessibility | discovery_ccre_insulator |      41 |             38 |                 23 |       1.82025    |     4.90634   |      0.7732  |   0.428371  |  0.581418 |
| chromatin_accessibility | discovery_ccre_promoter  |      93 |             84 |                 54 |       1.88854    |     7.8876    |      0.739   |   0.428371  |  0.581418 |
| chromatin_accessibility | discovery_novel_non_ccre |      38 |             25 |                  3 |       0.338823   |     1.8079    |      0.6209  |   0.428371  |  0.581418 |
| chromatin_accessibility | discovery_splicing_exon  |      42 |             34 |                  9 |       0.53013    |     4.95054   |      0.68335 |   0.428371  |  0.581418 |
| chromatin_accessibility | discovery_utr_polyA      |      59 |             49 |                  8 |       0.629296   |     4.60827   |      0.7035  |   0.428371  |  0.581418 |
| chromatin_accessibility | negative_control         |      68 |             34 |                  4 |       0.252222   |     2.93675   |      0.62485 |   0.428371  |  0.581418 |
| chromatin_accessibility | young_mappability_probe  |      28 |             14 |                  6 |       0.300035   |     4.2976    |      0.54895 |   0.428371  |  0.581418 |
| gene_expression         | discovery_ccre_enhancer  |     109 |             50 |                 44 |       0.0695214  |     3.14707   |      0.439   |   0.0256997 |  0.05     |
| gene_expression         | discovery_ccre_insulator |      41 |              1 |                  1 |       0.0268887  |     0.211165  |      0.3045  |   0.0256997 |  0.05     |
| gene_expression         | discovery_ccre_promoter  |      93 |             89 |                 87 |       0.775731   |     7.58342   |      0.7467  |   0.0256997 |  0.05     |
| gene_expression         | discovery_novel_non_ccre |      38 |              9 |                  5 |       0.0255629  |     2.48508   |      0.268   |   0.0256997 |  0.05     |
| gene_expression         | discovery_splicing_exon  |      42 |             18 |                 18 |       0.0742689  |     3.34546   |      0.39535 |   0.0256997 |  0.05     |
| gene_expression         | discovery_utr_polyA      |      59 |             43 |                 41 |       0.176682   |     5.65847   |      0.488   |   0.0256997 |  0.05     |
| gene_expression         | negative_control         |      68 |              1 |                  1 |       0.0150514  |     0.336841  |      0.32345 |   0.0256997 |  0.05     |
| gene_expression         | young_mappability_probe  |      28 |             15 |                 13 |       0.107355   |     1.69487   |      0.50025 |   0.0256997 |  0.05     |
| histone_marks           | discovery_ccre_enhancer  |     109 |            104 |                 51 |       1.24224    |     5.93693   |      0.7687  |   0.429631  |  0.448852 |
| histone_marks           | discovery_ccre_insulator |      41 |             41 |                 12 |       0.985982   |     3.71753   |      0.7929  |   0.429631  |  0.448852 |
| histone_marks           | discovery_ccre_promoter  |      93 |             86 |                 54 |       1.76093    |     6.34447   |      0.7633  |   0.429631  |  0.448852 |
| histone_marks           | discovery_novel_non_ccre |      38 |             25 |                  1 |       0.445005   |     1.52424   |      0.66785 |   0.429631  |  0.448852 |
| histone_marks           | discovery_splicing_exon  |      42 |             33 |                 11 |       0.660494   |     4.88394   |      0.7193  |   0.429631  |  0.448852 |
| histone_marks           | discovery_utr_polyA      |      59 |             40 |                  8 |       0.354823   |     3.18831   |      0.665   |   0.429631  |  0.448852 |
| histone_marks           | negative_control         |      68 |             40 |                  4 |       0.283466   |     2.84986   |      0.6163  |   0.429631  |  0.448852 |
| histone_marks           | young_mappability_probe  |      28 |             24 |                 11 |       0.938213   |     6.74441   |      0.66765 |   0.429631  |  0.448852 |
| polyadenylation         | discovery_ccre_enhancer  |     109 |              0 |                  0 |       0          |     0         |      0       |   0         |  0.05     |
| polyadenylation         | discovery_ccre_insulator |      41 |              0 |                  0 |       0          |     0         |      0       |   0         |  0.05     |
| polyadenylation         | discovery_ccre_promoter  |      93 |              0 |                  0 |       0          |     0         |      0       |   0         |  0.05     |
| polyadenylation         | discovery_novel_non_ccre |      38 |              0 |                  0 |       0          |     0         |      0       |   0         |  0.05     |
| polyadenylation         | discovery_splicing_exon  |      42 |              0 |                  0 |       0          |     0         |      0       |   0         |  0.05     |
| polyadenylation         | discovery_utr_polyA      |      59 |              0 |                  0 |       0          |     0         |      0       |   0         |  0.05     |
| polyadenylation         | negative_control         |      68 |              0 |                  0 |       0          |     0         |      0       |   0         |  0.05     |
| polyadenylation         | young_mappability_probe  |      28 |              0 |                  0 |       0          |     0         |      0       |   0         |  0.05     |
| splicing                | discovery_ccre_enhancer  |     109 |             40 |                 21 |       0          |     6.51302   |      0       |   0.232808  |  0.643239 |
| splicing                | discovery_ccre_insulator |      41 |              8 |                  5 |       0          |     2.49609   |      0       |   0.232808  |  0.643239 |
| splicing                | discovery_ccre_promoter  |      93 |             45 |                 29 |       0.0537109  |     8.79948   |      0.1573  |   0.232808  |  0.643239 |
| splicing                | discovery_novel_non_ccre |      38 |             27 |                 12 |       0.500244   |     3.03906   |      0.4318  |   0.232808  |  0.643239 |
| splicing                | discovery_splicing_exon  |      42 |             40 |                 25 |       1.90332    |     7.02474   |      0.3288  |   0.232808  |  0.643239 |
| splicing                | discovery_utr_polyA      |      59 |             51 |                 31 |       1.67773    |     7.85286   |      0.368   |   0.232808  |  0.643239 |
| splicing                | negative_control         |      68 |             18 |                  2 |       0          |     4.55208   |      0       |   0.232808  |  0.643239 |
| splicing                | young_mappability_probe  |      28 |             16 |                  7 |       0.418701   |     7.71745   |      0.23995 |   0.232808  |  0.643239 |
| tf_binding              | discovery_ccre_enhancer  |     109 |            105 |                 41 |       1.1375     |     6.32861   |      0.7789  |   0.705632  |  0.51526  |
| tf_binding              | discovery_ccre_insulator |      41 |             39 |                 15 |       1.03056    |     6.11458   |      0.7453  |   0.705632  |  0.51526  |
| tf_binding              | discovery_ccre_promoter  |      93 |             90 |                 34 |       1.21878    |     5.85525   |      0.7961  |   0.705632  |  0.51526  |
| tf_binding              | discovery_novel_non_ccre |      38 |             31 |                  0 |       0.470793   |     1.66681   |      0.71375 |   0.705632  |  0.51526  |
| tf_binding              | discovery_splicing_exon  |      42 |             32 |                  4 |       0.52408    |     4.64774   |      0.7164  |   0.705632  |  0.51526  |
| tf_binding              | discovery_utr_polyA      |      59 |             48 |                  5 |       0.619824   |     3.15579   |      0.7324  |   0.705632  |  0.51526  |
| tf_binding              | negative_control         |      68 |             53 |                  4 |       0.58022    |     2.40621   |      0.7043  |   0.705632  |  0.51526  |
| tf_binding              | young_mappability_probe  |      28 |             20 |                  3 |       0.743041   |     5.49347   |      0.68545 |   0.705632  |  0.51526  |
| tss_promoter            | discovery_ccre_enhancer  |     109 |             89 |                 53 |       0.890924   |     6.94423   |      0.7607  |   0.19837   |  0.358261 |
| tss_promoter            | discovery_ccre_insulator |      41 |             28 |                  6 |       0.385435   |     3.92847   |      0.7093  |   0.19837   |  0.358261 |
| tss_promoter            | discovery_ccre_promoter  |      93 |             82 |                 66 |       2.4298     |     9.17494   |      0.6805  |   0.19837   |  0.358261 |
| tss_promoter            | discovery_novel_non_ccre |      38 |             17 |                  2 |       0.142997   |     1.59601   |      0.6294  |   0.19837   |  0.358261 |
| tss_promoter            | discovery_splicing_exon  |      42 |             29 |                 12 |       0.470867   |     6.56779   |      0.5932  |   0.19837   |  0.358261 |
| tss_promoter            | discovery_utr_polyA      |      59 |             39 |                 10 |       0.3932     |     4.04541   |      0.5504  |   0.19837   |  0.358261 |
| tss_promoter            | negative_control         |      68 |             13 |                  4 |       0.0214345  |     1.45713   |      0.61225 |   0.19837   |  0.358261 |
| tss_promoter            | young_mappability_probe  |      28 |             11 |                  8 |       0          |     8.45168   |      0.6013  |   0.19837   |  0.358261 |

### Top Active Tissue × Functionality Combinations

| biosample_name                 | ontology_curie   | biosample_type                | functionality   |   n_active_tes |   n_empirical_hit_tes |   mean_abs_raw |   max_abs_raw |   max_empirical_z |
|:-------------------------------|:-----------------|:------------------------------|:----------------|---------------:|----------------------:|---------------:|--------------:|------------------:|
| testis                         | UBERON:0000473   | tissue                        | gene_expression |            122 |                   122 |       0.526833 |       2.56539 |          50.7938  |
| prostate gland                 | UBERON:0002367   | tissue                        | gene_expression |            119 |                   119 |       0.52935  |       3.1837  |          63.1599  |
| sigmoid colon                  | UBERON:0001159   | tissue                        | gene_expression |            117 |                   117 |       0.580798 |       4.42116 |          87.9093  |
| ovary                          | UBERON:0000992   | tissue                        | gene_expression |            115 |                   115 |       0.510719 |       3.32687 |          66.0235  |
| Peyer's patch                  | UBERON:0001211   | tissue                        | gene_expression |            114 |                   114 |       0.542253 |       4.40072 |          87.5005  |
| urinary bladder                | UBERON:0001255   | tissue                        | gene_expression |            114 |                   114 |       0.539428 |       3.57069 |          70.8998  |
| dorsolateral prefrontal cortex | UBERON:0009834   | tissue                        | splicing        |            114 |                   114 |       3.02959  |       7.85286 |          11.8464  |
| SK-MEL-5                       | EFO:0005720      | cell_line                     | gene_expression |            112 |                   112 |       0.596999 |       5.39755 |         107.437   |
| left lung                      | UBERON:0002168   | tissue                        | gene_expression |            112 |                   112 |       0.494061 |       3.47858 |          69.0577  |
| stomach                        | UBERON:0000945   | tissue                        | gene_expression |            111 |                   111 |       0.617867 |       4.3933  |          87.3521  |
| transverse colon               | UBERON:0001157   | tissue                        | gene_expression |            111 |                   111 |       0.52812  |       4.27535 |          84.993   |
| spleen                         | UBERON:0002106   | tissue                        | gene_expression |            111 |                   111 |       0.610662 |       3.70369 |          73.5598  |
| motor neuron                   | CL:0000100       | in_vitro_differentiated_cells | splicing        |            110 |                   110 |       2.9395   |       7.4362  |          11.1986  |
| chorionic villus               | UBERON:0007106   | tissue                        | splicing        |            109 |                   109 |       2.95325  |       6.51823 |           9.77152 |
| K562                           | EFO:0002067      | cell_line                     | gene_expression |            108 |                   108 |       0.636751 |       7.58342 |         151.154   |
| cerebellum                     | UBERON:0002037   | tissue                        | gene_expression |            108 |                   108 |       0.469118 |       4.19355 |          83.357   |
| uterus                         | UBERON:0000995   | tissue                        | gene_expression |            108 |                   108 |       0.467011 |       3.22169 |          63.9199  |
| kidney                         | UBERON:0002113   | tissue                        | gene_expression |            107 |                   107 |       0.724714 |       7.22893 |         144.065   |
| NCI-H460                       | EFO:0003044      | cell_line                     | gene_expression |            107 |                   107 |       0.514988 |       3.6222  |          71.9301  |
| upper lobe of left lung        | UBERON:0008952   | tissue                        | gene_expression |            107 |                   107 |       0.526923 |       3.51634 |          69.8128  |
| HCT116                         | EFO:0002824      | cell_line                     | gene_expression |            107 |                   107 |       0.519647 |       3.16232 |          62.7323  |
| urinary bladder                | UBERON:0001255   | tissue                        | splicing        |            107 |                   107 |       3.00566  |       7.90365 |          11.9253  |
| cortex of kidney               | UBERON:0001225   | tissue                        | gene_expression |            106 |                   106 |       0.567321 |       6.49796 |         129.445   |
| outer medulla of kidney        | UBERON:0001293   | tissue                        | gene_expression |            106 |                   106 |       0.573686 |       6.47027 |         128.891   |
| placental basal plate          | NTR:0003013      | tissue                        | gene_expression |            106 |                   106 |       0.620458 |       5.83038 |         116.094   |

### Retrotransposon Subfamily Enrichment (Fisher's Exact + BH FDR)

| functionality           | repName   | repClass   | repFamily   |   n_tested |   n_empirical_hits |   hit_rate |   baseline_hit_rate |   enrichment_ratio |   fisher_p |   max_empirical_z | top_biosample             | top_target_feature   |    fdr_q |
|:------------------------|:----------|:-----------|:------------|-----------:|-------------------:|-----------:|--------------------:|-------------------:|-----------:|------------------:|:--------------------------|:---------------------|---------:|
| chromatin_3d            | LTR41B    | LTR        | ERVL        |          3 |                  3 |     1      |              0.1171 |               8.54 | 0.0015168  |          38.4635  | HFFc6                     |                      | 0.312462 |
| gene_expression         | MIRc      | SINE       | MIR         |          7 |                  7 |     1      |              0.5098 |               1.96 | 0.00850752 |          65.1626  | H7                        | LINC01162            | 0.699025 |
| tf_binding              | LTR41B    | LTR        | ERVL        |          3 |                  3 |     1      |              0.2488 |               4.02 | 0.0150575  |          10.9129  | bronchial epithelial cell | CTCF                 | 0.699025 |
| histone_marks           | LTR5_Hs   | LTR        | ERVK        |          4 |                  4 |     1      |              0.361  |               2.77 | 0.0165401  |           6.67691 | HUES48                    | H3K27ac              | 0.699025 |
| tss_promoter            | LTR5_Hs   | LTR        | ERVK        |          4 |                  4 |     1      |              0.3829 |               2.61 | 0.020995   |           5.72201 | Caco-2                    |                      | 0.699025 |
| chromatin_accessibility | LTR5_Hs   | LTR        | ERVK        |          4 |                  4 |     1      |              0.4146 |               2.41 | 0.0289467  |           3.08784 | WERI-Rb-1                 |                      | 0.699025 |
| splicing                | AluSx     | SINE       | Alu         |          3 |                  3 |     1      |              0.3171 |               3.15 | 0.0313744  |           6.86266 | adrenal gland             | C8orf44-SGK3         | 0.699025 |
| splicing                | L2a       | LINE       | L2          |          9 |                  6 |     0.6667 |              0.3171 |               2.1  | 0.0317109  |           7.44299 | Ammon's horn              | PSMG2                | 0.699025 |
| gene_expression         | AluY      | SINE       | Alu         |          5 |                  5 |     1      |              0.5098 |               1.96 | 0.0336135  |          58.538   | K562                      | LINC02505            | 0.699025 |
| splicing                | MIR3      | SINE       | MIR         |          7 |                  5 |     0.7143 |              0.3171 |               2.25 | 0.0353004  |          13.318   | left ventricle myocardium | ANKRD9               | 0.699025 |
| chromatin_3d            | L1PA2     | LINE       | L1          |          3 |                  2 |     0.6667 |              0.1171 |               5.69 | 0.0373266  |           4.62677 | HFFc6                     |                      | 0.699025 |
| histone_marks           | LTR41B    | LTR        | ERVL        |          3 |                  3 |     1      |              0.361  |               2.77 | 0.0464264  |           6.76446 | CD14-positive monocyte    | H3K4me1              | 0.7803   |
| tf_binding              | MamRTE1   | LINE       | RTE-BovB    |          4 |                  3 |     0.75   |              0.2488 |               3.01 | 0.0492422  |           3.3396  | HepG2                     | MAFF                 | 0.7803   |
| tss_promoter            | LTR41B    | LTR        | ERVL        |          3 |                  3 |     1      |              0.3829 |               2.61 | 0.0554867  |          11.7486  | K562                      |                      | 0.816447 |
| chromatin_accessibility | L1MC5a    | LINE       | L1          |          3 |                  3 |     1      |              0.4146 |               2.41 | 0.0705468  |           4.30267 | PC-3                      |                      | 0.908291 |
| chromatin_accessibility | LTR41B    | LTR        | ERVL        |          3 |                  3 |     1      |              0.4146 |               2.41 | 0.0705468  |          10.1836  | memory B cell             |                      | 0.908291 |
| tss_promoter            | MLT1K     | LTR        | ERVL-MaLR   |          7 |                  5 |     0.7143 |              0.3829 |               1.87 | 0.0788684  |          22.8159  | K562                      |                      | 0.9557   |
| gene_expression         | L2a       | LINE       | L2          |          9 |                  7 |     0.7778 |              0.5098 |               1.53 | 0.0973193  |          89.5675  | heart                     | ENSG00000286071      | 0.963305 |
| tf_binding              | MIR       | SINE       | MIR         |          5 |                  3 |     0.6    |              0.2488 |               2.41 | 0.10094    |          10.0196  | bronchial epithelial cell | CTCF                 | 0.963305 |
| gene_expression         | AluSc     | SINE       | Alu         |          3 |                  3 |     1      |              0.5098 |               1.96 | 0.131526   |          32.4272  | BE2C                      | F11R                 | 0.963305 |
| splicing                | AluSq2    | SINE       | Alu         |          7 |                  4 |     0.5714 |              0.3171 |               1.8  | 0.147321   |           5.36116 | Ammon's horn              | FN3K                 | 0.963305 |
| gene_expression         | HAL1      | LINE       | L1          |          5 |                  4 |     0.8    |              0.5098 |               1.57 | 0.198401   |          53.0307  | adrenal gland             | ENSG00000238901      | 0.963305 |
| gene_expression         | MIRb      | SINE       | MIR         |         12 |                  8 |     0.6667 |              0.5098 |               1.31 | 0.209728   |          82.3348  | heart                     | ENSG00000288951      | 0.963305 |
| splicing                | L2c       | LINE       | L2          |         16 |                  7 |     0.4375 |              0.3171 |               1.38 | 0.213813   |           8.45373 | breast epithelium         | RBAK-RBAKDN          | 0.963305 |
| tss_promoter            | L2a       | LINE       | L2          |          9 |                  5 |     0.5556 |              0.3829 |               1.45 | 0.229662   |          21.0624  | heart                     |                      | 0.963305 |

## 3. Visualizations

- Calibration across functionalities: `pilot_calibration_by_functionality.png`
- TE × Functionality heatmap: `te_x_functionality_heatmap.png`
- Stage 1 Atlas AVI vs. Stage 2 Perturbation: `stage1_atlas_vs_stage2_perturb.png`
- TE × Tissue heatmap (`gene_expression`): `te_x_tissue_gene_expression.png`
- TE × Tissue heatmap (`chromatin_accessibility`): `te_x_tissue_chromatin_accessibility.png`
- TE × Tissue heatmap (`tss_promoter`): `te_x_tissue_tss_promoter.png`
- TE × Tissue heatmap (`tf_binding`): `te_x_tissue_tf_binding.png`
- TE × Tissue heatmap (`splicing`): `te_x_tissue_splicing.png`

## 4. Deep Mechanistic Dissections (Top Hits)

### `ccre_PLS_promoter_153` (`chr18:8913646-8914109:+:LTR2`)
- **Top functionality**: `gene_expression` | **Plotted biosample**: `K562` (`EFO:0002067`)
- **ISM peak 15-bp sequence** (centered at 1-based `8913801`): `GACCTAATCGGTTAT`
- Track overlay: `dissect_ccre_PLS_promoter_153_tracks.png`
- ISM SeqLogo: `dissect_ccre_PLS_promoter_153_ism.png`

### `ccre_dELS_distal_enhancer_5339` (`chr12:26884702-26885241:-:LTR41B`)
- **Top functionality**: `chromatin_3d` | **Plotted biosample**: `HFFc6` (`EFO:0009318`)
- **ISM peak 15-bp sequence** (centered at 1-based `26885138`): `TCGCCCTCTGCTGGC`
- Track overlay: `dissect_ccre_dELS_distal_enhancer_5339_tracks.png`
- ISM SeqLogo: `dissect_ccre_dELS_distal_enhancer_5339_ism.png`

### `ccre_PLS_promoter_205` (`chr11:58939456-58939812:+:LOR1-int`)
- **Top functionality**: `tss_promoter` | **Plotted biosample**: `liver` (`UBERON:0002107`)
- **ISM peak 15-bp sequence** (centered at 1-based `58939648`): `ATCCAGATAGGTGAC`
- Track overlay: `dissect_ccre_PLS_promoter_205_tracks.png`
- ISM SeqLogo: `dissect_ccre_PLS_promoter_205_ism.png`

### `gencode_utr_overlap_1477` (`chr15:56889932-56890090:-:MLT1K`)
- **Top functionality**: `splicing` | **Plotted biosample**: `dorsolateral prefrontal cortex` (`UBERON:0009834`)
- **ISM peak 15-bp sequence** (centered at 1-based `56890013`): `TCACATACCTGAAAA`
- Track overlay: `dissect_gencode_utr_overlap_1477_tracks.png`
- ISM SeqLogo: `dissect_gencode_utr_overlap_1477_ism.png`

### `ccre_CTCF_insulator_1972` (`chr12:39807174-39807532:+:L1MD2`)
- **Top functionality**: `tf_binding` | **Plotted biosample**: `HEK293` (`EFO:0001182`)
- **ISM peak 15-bp sequence** (centered at 1-based `39807255`): `AGGGATCCCTGTGGT`
- Track overlay: `dissect_ccre_CTCF_insulator_1972_tracks.png`
- ISM SeqLogo: `dissect_ccre_CTCF_insulator_1972_ism.png`

### `ccre_dELS_distal_enhancer_2934` (`chr7:980456-980599:+:L1ME4b`)
- **Top functionality**: `histone_marks` | **Plotted biosample**: `DOHH2` (`EFO:0002167`)
- **ISM peak 15-bp sequence** (centered at 1-based `980591`): `TGTAAATATGCAAAT`
- Track overlay: `dissect_ccre_dELS_distal_enhancer_2934_tracks.png`
- ISM SeqLogo: `dissect_ccre_dELS_distal_enhancer_2934_ism.png`

### `ccre_dELS_distal_enhancer_3906` (`chr19:39563417-39564105:-:L1M1`)
- **Top functionality**: `chromatin_accessibility` | **Plotted biosample**: `retinal pigment epithelial cell` (`CL:0002586`)
- **ISM peak 15-bp sequence** (centered at 1-based `39563620`): `CCTTATGGCCTAGAC`
- Track overlay: `dissect_ccre_dELS_distal_enhancer_3906_tracks.png`
- ISM SeqLogo: `dissect_ccre_dELS_distal_enhancer_3906_ism.png`

### `novel_intronic_non_ccre_732` (`chrX:105917730-105917852:-:L2c`)
- **Top functionality**: `polyadenylation` | **Plotted biosample**: `SK-MEL-5` (`EFO:0005720`)
- **ISM peak 15-bp sequence** (centered at 1-based `105917776`): `TGAATCAAAAGTGTC`
- Track overlay: `dissect_novel_intronic_non_ccre_732_tracks.png`
- ISM SeqLogo: `dissect_novel_intronic_non_ccre_732_ism.png`

## 4b. AlphaGenome v2 Hybrid Follow-Up (Top 35 Hits — CpG Methylation, Single-Cell ATAC & Single-Cell RNA)

Each top `v1`-discovered hit was re-evaluated on **AlphaGenome v2** conditioned on its top discovered tissue (`condition_curie`), adding per-CpG `METHYLATION`, `SC_ATAC`, and `SC_GENE_EXPRESSION` alongside `v2` bulk validation (full table in `stage3_v2_followup.tsv`):

| pilot_label                    | repName   | biosample_name                 | condition_curie   | v2_output_type     |   v2_best_raw_score | v2_top_target   |
|:-------------------------------|:----------|:-------------------------------|:------------------|:-------------------|--------------------:|:----------------|
| gencode_utr_overlap_1477       | MLT1K     | dorsolateral prefrontal cortex | UBERON:0009834    | METHYLATION        |          0.0284858  | CpG:56889711    |
| gencode_utr_overlap_1477       | MLT1K     | dorsolateral prefrontal cortex | UBERON:0009834    | SC_ATAC            |          0.0264482  |                 |
| gencode_utr_overlap_1477       | MLT1K     | dorsolateral prefrontal cortex | UBERON:0009834    | SC_GENE_EXPRESSION |          0.278319   | ENSG00000275343 |
| gencode_utr_overlap_1477       | MLT1K     | dorsolateral prefrontal cortex | UBERON:0009834    | RNA_SEQ            |          0.327808   | ENSG00000275343 |
| gencode_utr_overlap_1477       | MLT1K     | dorsolateral prefrontal cortex | UBERON:0009834    | CAGE               |         -0.378857   |                 |
| gencode_utr_overlap_1477       | MLT1K     | dorsolateral prefrontal cortex | UBERON:0009834    | ATAC               |          0.0209486  |                 |
| gencode_utr_overlap_1477       | MLT1K     | dorsolateral prefrontal cortex | UBERON:0009834    | DNASE              |         -0.062336   |                 |
| gencode_utr_overlap_1477       | MLT1K     | dorsolateral prefrontal cortex | UBERON:0009834    | CHIP_TF            |         -0.38308    | EZH2phosphoT487 |
| gencode_utr_overlap_1477       | MLT1K     | dorsolateral prefrontal cortex | UBERON:0009834    | CHIP_HISTONE       |         -0.442145   | H3K36me3        |
| gencode_utr_overlap_1477       | MLT1K     | dorsolateral prefrontal cortex | UBERON:0009834    | SPLICE_SITES       |          0.893881   | ENSG00000285253 |
| ccre_PLS_promoter_153          | LTR2      | K562                           | EFO:0002067       | METHYLATION        |          1.74524    | CpG:8914242     |
| ccre_PLS_promoter_153          | LTR2      | K562                           | EFO:0002067       | SC_ATAC            |         -4.18358    |                 |
| ccre_PLS_promoter_153          | LTR2      | K562                           | EFO:0002067       | SC_GENE_EXPRESSION |         -9.34579    | ENSG00000287719 |
| ccre_PLS_promoter_153          | LTR2      | K562                           | EFO:0002067       | RNA_SEQ            |         -8.7204     | ENSG00000287719 |
| ccre_PLS_promoter_153          | LTR2      | K562                           | EFO:0002067       | CAGE               |         -2.22382    |                 |
| ccre_PLS_promoter_153          | LTR2      | K562                           | EFO:0002067       | ATAC               |         -3.27444    |                 |
| ccre_PLS_promoter_153          | LTR2      | K562                           | EFO:0002067       | DNASE              |         -4.2109     |                 |
| ccre_PLS_promoter_153          | LTR2      | K562                           | EFO:0002067       | CHIP_TF            |         -4.45794    | CBFA2T3         |
| ccre_PLS_promoter_153          | LTR2      | K562                           | EFO:0002067       | CHIP_HISTONE       |         -4.85251    | H3K4me3         |
| ccre_dELS_distal_enhancer_5339 | LTR41B    | HFFc6                          | EFO:0009318       | METHYLATION        |          2.78087    | CpG:26885277    |
| ccre_dELS_distal_enhancer_5339 | LTR41B    | HFFc6                          | EFO:0009318       | SC_ATAC            |         -2.19509    |                 |
| ccre_dELS_distal_enhancer_5339 | LTR41B    | HFFc6                          | EFO:0009318       | SC_GENE_EXPRESSION |         -0.0425994  | INTS13          |
| ccre_dELS_distal_enhancer_5339 | LTR41B    | HFFc6                          | EFO:0009318       | RNA_SEQ            |         -0.0648589  | INTS13          |
| ccre_dELS_distal_enhancer_5339 | LTR41B    | HFFc6                          | EFO:0009318       | CAGE               |         -0.0100869  |                 |
| ccre_dELS_distal_enhancer_5339 | LTR41B    | HFFc6                          | EFO:0009318       | ATAC               |         -1.46327    |                 |
| ccre_dELS_distal_enhancer_5339 | LTR41B    | HFFc6                          | EFO:0009318       | DNASE              |         -0.354132   |                 |
| ccre_dELS_distal_enhancer_5339 | LTR41B    | HFFc6                          | EFO:0009318       | CHIP_TF            |         -1.9693     | CTCF            |
| ccre_dELS_distal_enhancer_5339 | LTR41B    | HFFc6                          | EFO:0009318       | CHIP_HISTONE       |         -1.7442     | H3K4me2         |
| ccre_PLS_promoter_205          | LOR1-int  | liver                          | UBERON:0002107    | METHYLATION        |          0.787855   | CpG:58939329    |
| ccre_PLS_promoter_205          | LOR1-int  | liver                          | UBERON:0002107    | SC_ATAC            |         -0.818917   |                 |
| ccre_PLS_promoter_205          | LOR1-int  | liver                          | UBERON:0002107    | SC_GENE_EXPRESSION |         -0.311962   | GLYATL1         |
| ccre_PLS_promoter_205          | LOR1-int  | liver                          | UBERON:0002107    | RNA_SEQ            |          0.36923    | ENSG00000255523 |
| ccre_PLS_promoter_205          | LOR1-int  | liver                          | UBERON:0002107    | CAGE               |         -3.76611    |                 |
| ccre_PLS_promoter_205          | LOR1-int  | liver                          | UBERON:0002107    | ATAC               |         -1.10353    |                 |
| ccre_PLS_promoter_205          | LOR1-int  | liver                          | UBERON:0002107    | DNASE              |         -0.978837   |                 |
| ccre_PLS_promoter_205          | LOR1-int  | liver                          | UBERON:0002107    | CHIP_TF            |         -1.90968    | POLR2AphosphoS5 |
| ccre_PLS_promoter_205          | LOR1-int  | liver                          | UBERON:0002107    | CHIP_HISTONE       |         -1.6685     | H3K4me3         |
| ccre_PLS_promoter_205          | LOR1-int  | liver                          | UBERON:0002107    | SPLICE_SITES       |          0.916959   | GLYATL1         |
| ccre_dELS_distal_enhancer_2934 | L1ME4b    | DOHH2                          | EFO:0002167       | METHYLATION        |          2.78857    | CpG:980607      |
| ccre_dELS_distal_enhancer_2934 | L1ME4b    | DOHH2                          | EFO:0002167       | SC_ATAC            |         -3.57902    |                 |
| ccre_dELS_distal_enhancer_2934 | L1ME4b    | DOHH2                          | EFO:0002167       | SC_GENE_EXPRESSION |         -1.91814    | CYP2W1          |
| ccre_dELS_distal_enhancer_2934 | L1ME4b    | DOHH2                          | EFO:0002167       | RNA_SEQ            |         -1.45103    | CYP2W1          |
| ccre_dELS_distal_enhancer_2934 | L1ME4b    | DOHH2                          | EFO:0002167       | CAGE               |         -1.02844    |                 |
| ccre_dELS_distal_enhancer_2934 | L1ME4b    | DOHH2                          | EFO:0002167       | ATAC               |         -3.64789    |                 |
| ccre_dELS_distal_enhancer_2934 | L1ME4b    | DOHH2                          | EFO:0002167       | DNASE              |         -4.52206    |                 |
| ccre_dELS_distal_enhancer_2934 | L1ME4b    | DOHH2                          | EFO:0002167       | CHIP_TF            |         -3.21442    | RBFOX2          |
| ccre_dELS_distal_enhancer_2934 | L1ME4b    | DOHH2                          | EFO:0002167       | CHIP_HISTONE       |         -5.48427    | H3K27ac         |
| novel_intronic_non_ccre_732    | L2c       | SK-MEL-5                       | EFO:0005720       | METHYLATION        |         -0.189723   | CpG:105917639   |
| novel_intronic_non_ccre_732    | L2c       | SK-MEL-5                       | EFO:0005720       | SC_ATAC            |          0.191311   |                 |
| novel_intronic_non_ccre_732    | L2c       | SK-MEL-5                       | EFO:0005720       | SC_GENE_EXPRESSION |          0.0132289  | NRK             |
| novel_intronic_non_ccre_732    | L2c       | SK-MEL-5                       | EFO:0005720       | RNA_SEQ            |          0.0396719  | NRK             |
| novel_intronic_non_ccre_732    | L2c       | SK-MEL-5                       | EFO:0005720       | CAGE               |          0.0100297  |                 |
| novel_intronic_non_ccre_732    | L2c       | SK-MEL-5                       | EFO:0005720       | ATAC               |          0.25738    |                 |
| novel_intronic_non_ccre_732    | L2c       | SK-MEL-5                       | EFO:0005720       | DNASE              |          0.66574    |                 |
| novel_intronic_non_ccre_732    | L2c       | SK-MEL-5                       | EFO:0005720       | CHIP_TF            |          0.273033   | POLR2AphosphoS5 |
| novel_intronic_non_ccre_732    | L2c       | SK-MEL-5                       | EFO:0005720       | CHIP_HISTONE       |          0.20361    | H3K4me2         |
| novel_intronic_non_ccre_732    | L2c       | SK-MEL-5                       | EFO:0005720       | SPLICE_SITES       |          0.00388416 | NRK             |
| ccre_CTCF_insulator_1972       | L1MD2     | HEK293                         | EFO:0001182       | METHYLATION        |         -0.460397   | CpG:39807016    |
| ccre_CTCF_insulator_1972       | L1MD2     | HEK293                         | EFO:0001182       | SC_ATAC            |         -1.6133     |                 |
| ccre_CTCF_insulator_1972       | L1MD2     | HEK293                         | EFO:0001182       | SC_GENE_EXPRESSION |          0.0235162  | ENSG00000199571 |
| ccre_CTCF_insulator_1972       | L1MD2     | HEK293                         | EFO:0001182       | RNA_SEQ            |          0.0053153  | ENSG00000199571 |
| ccre_CTCF_insulator_1972       | L1MD2     | HEK293                         | EFO:0001182       | CAGE               |         -0.135332   |                 |
| ccre_CTCF_insulator_1972       | L1MD2     | HEK293                         | EFO:0001182       | ATAC               |         -2.48107    |                 |
| ccre_CTCF_insulator_1972       | L1MD2     | HEK293                         | EFO:0001182       | DNASE              |         -2.3787     |                 |
| ccre_CTCF_insulator_1972       | L1MD2     | HEK293                         | EFO:0001182       | CHIP_TF            |         -5.83367    | CTCF            |
| ccre_CTCF_insulator_1972       | L1MD2     | HEK293                         | EFO:0001182       | CHIP_HISTONE       |         -0.472446   | H4K8ac          |
| ccre_CTCF_insulator_1972       | L1MD2     | HEK293                         | EFO:0001182       | SPLICE_SITES       |          0.00920549 | SLC2A13         |
| ccre_dELS_distal_enhancer_3906 | L1M1      | MG63                           | EFO:0002234       | METHYLATION        |         -0.893355   | CpG:39563125    |
| ccre_dELS_distal_enhancer_3906 | L1M1      | MG63                           | EFO:0002234       | SC_ATAC            |         -3.61566    |                 |
| ccre_dELS_distal_enhancer_3906 | L1M1      | MG63                           | EFO:0002234       | SC_GENE_EXPRESSION |          0.033143   | ENSG00000269588 |
| ccre_dELS_distal_enhancer_3906 | L1M1      | MG63                           | EFO:0002234       | RNA_SEQ            |          0.00857496 | NCCRP1          |
| ccre_dELS_distal_enhancer_3906 | L1M1      | MG63                           | EFO:0002234       | CAGE               |         -0.0692326  |                 |
| ccre_dELS_distal_enhancer_3906 | L1M1      | MG63                           | EFO:0002234       | ATAC               |         -3.84251    |                 |
| ccre_dELS_distal_enhancer_3906 | L1M1      | MG63                           | EFO:0002234       | DNASE              |         -6.8239     |                 |
| ccre_dELS_distal_enhancer_3906 | L1M1      | MG63                           | EFO:0002234       | CHIP_TF            |         -2.54118    | FOSL2           |
| ccre_dELS_distal_enhancer_3906 | L1M1      | MG63                           | EFO:0002234       | CHIP_HISTONE       |         -1.57302    | H3K4me1         |
| ccre_PLS_promoter_2            | MER61A    | H4                             | EFO:0002184       | METHYLATION        |          1.09818    | CpG:87728413    |
| ccre_PLS_promoter_2            | MER61A    | H4                             | EFO:0002184       | SC_ATAC            |         -2.37911    |                 |
| ccre_PLS_promoter_2            | MER61A    | H4                             | EFO:0002184       | SC_GENE_EXPRESSION |         -5.95333    | ENSG00000289575 |
| ccre_PLS_promoter_2            | MER61A    | H4                             | EFO:0002184       | RNA_SEQ            |         -6.16001    | ENSG00000289575 |

## 5. Genome-Wide Scale-Up Projections

| Genome-Wide Tier | Approx. Copies | Stage 1 (Atlas AVI) Est. Wall Time (4 workers) | Stage 2 (1 Mb K=3) Est. Wall Time (if run on top 10%) |
|---|---:|---:|---:|
| Focused Subfamily / Gene-Panel Screen | 1,000 | ~0.1 h | ~0.1 h |
| High-Priority cCRE + Exonized TE Screen | 25,000 | ~3.6 h | ~1.7 h |
| Broad cCRE-Overlapping Genome-Wide Pool | 100,000 | ~14.5 h | ~6.9 h |
