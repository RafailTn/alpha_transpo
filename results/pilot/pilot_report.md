# AlphaGenome Human Retrotransposon Regulatory Screen — Pilot Report

> **Research Use Only**: Generated with AlphaGenome (non-clinical research tool; terms at https://deepmind.google.com/science/alphagenome/). All findings reflect predicted molecular/regulatory effects.

## 1. Genome-Wide `hg38` Catalog Summary

- **Total canonical hg38 retrotransposon copies**: `4,021,033`
- **ENCODE cCRE-overlapping copies**: `1,269,530`
- **Low-mappability young copies flagged (`milliDiv < 50`)**: `43,168`
- **By TE class**: `{'LINE': 1516226, 'SINE': 1779233, 'LTR': 720177, 'Retroposon': 5397}`
- **By genomic compartment**: `{'promoter_2kb': 433100, 'intergenic_distal_500kb': 987438, 'intergenic_proximal_50kb': 663387, 'exon_overlap': 98980, 'intronic': 1443303, 'utr_overlap': 45478, 'gene_desert': 349347}`

## 2. Pilot Cohort & Calibration Across All 8 Functionalities

- **Pilot copies scored**: `36`
- **Stage 1 (Atlas AVI) median latency per copy**: `0.99 s`
- **Stage 2 (1 Mb K=3 dinucleotide shuffle, all 12 scorers × all biosamples) median latency per copy**: `4.53 s`

### Top Ranked Retrotransposon Candidates (Overall)

| Rank | Label | Group | TE Subfamily | Class | Compartment | Top Functionality | Top Signed Δ | Emp Z | Top Tissue | Top Target / Gene | Stage 1 AVI Phred | Atlas Link |
|---:|---|---|---|---|---|---|---:|---:|---|---|---:|---|
| 1 | `pos_LTR7_PLS_promoter` | positive_control | `LTR79` | LTR | utr_overlap | `gene_expression` | `-2.742` | `54.25` | testis | `COX7B2` | 31.9 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr4:46909159:C%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:testis) |
| 2 | `pos_MER41_AIM2` | positive_control | `MER41E` | LTR | promoter_2kb | `gene_expression` | `-1.096` | `21.33` | CD8-positive, alpha-beta memory T cell | `AIM2` | 23.6 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr1:159077332:A%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:K562) |
| 3 | `pos_LTR12C_ERV9_promoter` | positive_control | `LTR12C` | LTR | exon_overlap | `gene_expression` | `-0.857` | `16.55` | testis | `CCDC13-AS2` | 22.0 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr3:42770743:T%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:CD8-positive,%20alpha-beta%20T%20cell) |
| 4 | `disc_LINE_ccre_02` | discovery_candidate | `L2` | LINE | intronic | `splicing` | `+2.633` | `13.75` | motor neuron | `RAD9A` | 24.0 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr11:67366170:C%3EA&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:upper%20lobe%20of%20left%20lung) |
| 5 | `pos_MER41_APOL1` | positive_control | `MER41G` | LTR | intronic | `splicing` | `+2.318` | `12.06` | omental fat pad | `APOL1` | 22.8 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr22:36258584:C%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:naive%20thymus-derived%20CD4-positive,%20alpha-beta%20T%20cell) |
| 6 | `pos_LTR10_dELS_enhancer` | positive_control | `LTR10C` | LTR | intronic | `splicing` | `+1.955` | `10.11` | dorsolateral prefrontal cortex | `REV1` | 19.5 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr2:99470621:T%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:Calu3) |
| 7 | `young_lowmap_LTR5_Hs` | young_mappability_probe | `LTR5_Hs` | LTR | promoter_2kb | `gene_expression` | `-0.518` | `9.78` | GM23338 | `ZNF729` | 16.6 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr19:22284013:A%3ET&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:epithelial%20cell%20of%20prostate) |
| 8 | `disc_SINE_ccre_02` | discovery_candidate | `MIRb` | SINE | intronic | `splicing` | `+1.512` | `7.73` | dorsolateral prefrontal cortex | `ATP2B2` | 20.7 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr3:10336722:G%3ET&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:dorsolateral%20prefrontal%20cortex) |
| 9 | `pos_THE1B_CSF1R` | positive_control | `THE1B` | LTR | promoter_2kb | `splicing` | `+1.493` | `7.63` | placental basal plate | `CSF1R` | 18.5 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr5:150092667:T%3EC&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:GM12878) |
| 10 | `pos_Alu_exonized_splicing` | positive_control | `AluY` | SINE | exon_overlap | `gene_expression` | `-0.393` | `7.26` | naive thymus-derived CD8-positive, alpha-beta T cell | `ENSG00000273486` | 16.7 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr3:136843056:G%3EA&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:fibroblast%20of%20mammary%20gland) |
| 11 | `disc_Retroposon_SVA_01` | discovery_candidate | `SVA_A` | Retroposon | intronic | `splicing` | `+0.943` | `4.68` | dorsolateral prefrontal cortex | `STXBP5L` | 18.4 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr3:121190260:T%3EA&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:HeLa-S3) |
| 12 | `pos_Alu_UTR_polyA` | positive_control | `AluY` | SINE | utr_overlap | `splicing` | `+0.938` | `4.65` | mesendoderm | `NARS2` | 18.5 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr11:78443058:G%3EA&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:mucosa%20of%20descending%20colon) |
| 13 | `young_lowmap_AluY` | young_mappability_probe | `AluYk4` | SINE | promoter_2kb | `tss_promoter` | `+4.367` | `3.95` | endothelial cell of umbilical vein | `` | 20.9 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr6:106326480:G%3EC&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:K562) |
| 14 | `disc_Retroposon_SVA_02` | discovery_candidate | `SVA_A` | Retroposon | intergenic_proximal_50kb | `tss_promoter` | `+4.325` | `3.91` | testis | `` | 12.8 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr3:9591540:C%3ET&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:MG63) |
| 15 | `pos_MER41B_IFI6` | positive_control | `MER41B` | LTR | exon_overlap | `tss_promoter` | `-3.596` | `3.10` | K562 | `` | 20.0 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr1:27690405:T%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:K562) |
| 16 | `disc_LTR_ccre_03` | discovery_candidate | `MLT1A0` | LTR | exon_overlap | `gene_expression` | `-0.181` | `3.03` | peripheral blood mononuclear cell | `ENSG00000249236` | 18.2 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr5:56067098:T%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:EH) |
| 17 | `neg_matched_09_Alu` | negative_control | `AluJb` | SINE | intronic | `splicing` | `+0.591` | `2.79` | dorsolateral prefrontal cortex | `ATP13A5` | 14.7 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr3:193363091:C%3EA&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:keratinocyte) |
| 18 | `neg_matched_10_Alu` | negative_control | `AluJb` | SINE | intronic | `tss_promoter` | `+3.117` | `2.56` | K562 | `` | 15.2 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr16:71829717:A%3EC&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:endocrine%20pancreas) |
| 19 | `pos_MIR_CTCF_insulator` | positive_control | `MIR` | SINE | intronic | `gene_expression` | `+0.116` | `1.73` | hindlimb muscle | `SLC22A6` | 14.8 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr11:62975765:A%3EC&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:left%20colon) |
| 20 | `disc_LINE_ccre_01` | discovery_candidate | `L1MA4` | LINE | intergenic_distal_500kb | `chromatin_accessibility` | `-3.804` | `1.66` | foreskin melanocyte | `` | 14.2 | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chrX:21168902:A%3EC&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:foreskin%20melanocyte) |

### Functionality Breakdown (Positive vs. Negative vs. Discovery vs. Young Low-Mappability)

| functionality           | pilot_group             |   n_tes |   n_passes_mag |   n_empirical_hits |   median_abs_raw |   max_abs_raw |   median_tau |   null_mean |   null_sd |
|:------------------------|:------------------------|--------:|---------------:|-------------------:|-----------------:|--------------:|-------------:|------------:|----------:|
| chromatin_3d            | discovery_candidate     |      13 |              0 |                  0 |       0.00613813 |     0.0584988 |      0.4366  |  0.00925807 |  0.05     |
| chromatin_3d            | negative_control        |      10 |              0 |                  0 |       0.00602357 |     0.0207571 |      0.4079  |  0.00925807 |  0.05     |
| chromatin_3d            | positive_control        |      10 |              0 |                  0 |       0.0168665  |     0.0275023 |      0.3985  |  0.00925807 |  0.05     |
| chromatin_3d            | young_mappability_probe |       3 |              0 |                  0 |       0.0112044  |     0.0122058 |      0.3605  |  0.00925807 |  0.05     |
| chromatin_accessibility | discovery_candidate     |      13 |             13 |                  1 |       1.60642    |     4.31682   |      0.7619  |  1.74775    |  1.23698  |
| chromatin_accessibility | negative_control        |      10 |             10 |                  1 |       1.67332    |     4.62362   |      0.8046  |  1.74775    |  1.23698  |
| chromatin_accessibility | positive_control        |      10 |             10 |                  1 |       2.4085     |     4.27134   |      0.7745  |  1.74775    |  1.23698  |
| chromatin_accessibility | young_mappability_probe |       3 |              3 |                  0 |       1.98028    |     2.43094   |      0.4779  |  1.74775    |  1.23698  |
| gene_expression         | discovery_candidate     |      13 |              2 |                  2 |       0.0422381  |     0.181082  |      0.618   |  0.0296391  |  0.05     |
| gene_expression         | negative_control        |      10 |              1 |                  0 |       0.0151857  |     0.100355  |      0.65505 |  0.0296391  |  0.05     |
| gene_expression         | positive_control        |      10 |              8 |                  6 |       0.264292   |     2.74224   |      0.7812  |  0.0296391  |  0.05     |
| gene_expression         | young_mappability_probe |       3 |              1 |                  1 |       0.0394765  |     0.518463  |      0.5823  |  0.0296391  |  0.05     |
| histone_marks           | discovery_candidate     |      13 |             13 |                  1 |       1.15373    |     3.5989    |      0.7537  |  1.112      |  0.931323 |
| histone_marks           | negative_control        |      10 |             10 |                  1 |       0.868103   |     3.23229   |      0.7765  |  1.112      |  0.931323 |
| histone_marks           | positive_control        |      10 |             10 |                  3 |       2.16985    |     3.77661   |      0.75015 |  1.112      |  0.931323 |
| histone_marks           | young_mappability_probe |       3 |              3 |                  0 |       0.950929   |     1.33241   |      0.4307  |  1.112      |  0.931323 |
| polyadenylation         | discovery_candidate     |      13 |              0 |                  0 |       0          |     0         |      0       |  0          |  0.05     |
| polyadenylation         | negative_control        |      10 |              0 |                  0 |       0          |     0         |      0       |  0          |  0.05     |
| polyadenylation         | positive_control        |      10 |              0 |                  0 |       0          |     0         |      0       |  0          |  0.05     |
| polyadenylation         | young_mappability_probe |       3 |              0 |                  0 |       0          |     0         |      0       |  0          |  0.05     |
| splicing                | discovery_candidate     |      13 |              4 |                  3 |       0          |     2.63346   |      0       |  0.0708547  |  0.186406 |
| splicing                | negative_control        |      10 |              2 |                  1 |       0          |     0.59082   |      0       |  0.0708547  |  0.186406 |
| splicing                | positive_control        |      10 |              9 |                  8 |       1.37321    |     3.79167   |      0.45595 |  0.0708547  |  0.186406 |
| splicing                | young_mappability_probe |       3 |              0 |                  0 |       0          |     0.0824076 |      0       |  0.0708547  |  0.186406 |
| tf_binding              | discovery_candidate     |      13 |             13 |                  0 |       0.967634   |     2.85097   |      0.8345  |  1.33652    |  0.808394 |
| tf_binding              | negative_control        |      10 |             10 |                  0 |       1.36172    |     2.66643   |      0.8856  |  1.33652    |  0.808394 |
| tf_binding              | positive_control        |      10 |             10 |                  2 |       1.48205    |     4.25458   |      0.85815 |  1.33652    |  0.808394 |
| tf_binding              | young_mappability_probe |       3 |              3 |                  0 |       1.91003    |     1.94448   |      0.6767  |  1.33652    |  0.808394 |
| tss_promoter            | discovery_candidate     |      13 |             13 |                  2 |       0.668828   |     4.3251    |      0.7453  |  0.811088   |  0.89904  |
| tss_promoter            | negative_control        |      10 |             10 |                  1 |       0.406482   |     3.11678   |      0.82345 |  0.811088   |  0.89904  |
| tss_promoter            | positive_control        |      10 |             10 |                  5 |       2.67419    |     9.01896   |      0.74465 |  0.811088   |  0.89904  |
| tss_promoter            | young_mappability_probe |       3 |              3 |                  1 |       2.18322    |     4.36651   |      0.5791  |  0.811088   |  0.89904  |

### Top Active Tissue × Functionality Combinations

| biosample_name                 | ontology_curie   | biosample_type                | functionality   |   n_active_tes |   n_empirical_hit_tes |   mean_abs_raw |   max_abs_raw |   max_empirical_z |
|:-------------------------------|:-----------------|:------------------------------|:----------------|---------------:|----------------------:|---------------:|--------------:|------------------:|
| dorsolateral prefrontal cortex | UBERON:0009834   | tissue                        | splicing        |             14 |                    12 |       1.22123  |       2.63216 |          13.7405  |
| diencephalon                   | UBERON:0001894   | tissue                        | splicing        |             13 |                    12 |       1.03877  |       2.18652 |          11.3498  |
| motor neuron                   | CL:0000100       | in_vitro_differentiated_cells | splicing        |             14 |                    11 |       1.13792  |       2.63346 |          13.7475  |
| spinal cord                    | UBERON:0002240   | tissue                        | splicing        |             13 |                    11 |       1.10237  |       2.33984 |          12.1723  |
| cerebellum                     | UBERON:0002037   | tissue                        | splicing        |             13 |                    11 |       1.09254  |       2.21224 |          11.4878  |
| parietal lobe                  | UBERON:0001872   | tissue                        | splicing        |             13 |                    11 |       1.0338   |       2.12272 |          11.0075  |
| frontal cortex                 | UBERON:0001870   | tissue                        | splicing        |             14 |                    11 |       1.00514  |       2.02539 |          10.4854  |
| chorionic villus               | UBERON:0007106   | tissue                        | splicing        |             14 |                    10 |       1.05353  |       2.40365 |          12.5146  |
| adrenal gland                  | UBERON:0002369   | tissue                        | splicing        |             14 |                    10 |       0.958817 |       2.37695 |          12.3714  |
| endocrine pancreas             | UBERON:0000016   | tissue                        | splicing        |             14 |                    10 |       0.93288  |       2.36198 |          12.2911  |
| neuronal stem cell             | CL:0000047       | in_vitro_differentiated_cells | splicing        |             13 |                    10 |       0.887952 |       2.36068 |          12.2841  |
| metanephros                    | UBERON:0000081   | tissue                        | splicing        |             13 |                    10 |       1.04978  |       2.22135 |          11.5367  |
| urinary bladder                | UBERON:0001255   | tissue                        | splicing        |             14 |                    10 |       0.940294 |       2.19759 |          11.4092  |
| H1                             | EFO:0003042      | cell_line                     | splicing        |             13 |                    10 |       0.89666  |       2.11751 |          10.9796  |
| muscle of trunk                | UBERON:0001774   | tissue                        | splicing        |             14 |                    10 |       0.949684 |       2.09701 |          10.8696  |
| mesendoderm                    | NTR:0000856      | in_vitro_differentiated_cells | splicing        |             13 |                    10 |       0.860531 |       2.04427 |          10.5867  |
| occipital lobe                 | UBERON:0002021   | tissue                        | splicing        |             13 |                    10 |       0.974968 |       1.9873  |          10.2811  |
| temporal lobe                  | UBERON:0001871   | tissue                        | splicing        |             13 |                    10 |       0.941921 |       1.92969 |           9.97197 |
| testis                         | UBERON:0000473   | tissue                        | splicing        |             13 |                     9 |       0.970808 |       3.79167 |          19.9608  |
| lung                           | UBERON:0002048   | tissue                        | splicing        |             14 |                     9 |       0.970009 |       2.63053 |          13.7318  |
| trophoblast                    | UBERON:0000088   | tissue                        | splicing        |             14 |                     9 |       1.03918  |       2.41341 |          12.567   |
| placental basal plate          | NTR:0003013      | tissue                        | splicing        |             14 |                     9 |       1.05619  |       2.36979 |          12.333   |
| ovary                          | UBERON:0000992   | tissue                        | splicing        |             14 |                     9 |       0.94165  |       2.31771 |          12.0536  |
| amnion                         | UBERON:0000305   | tissue                        | splicing        |             14 |                     9 |       0.943101 |       2.27409 |          11.8196  |
| neurosphere                    | NTR:0000427      | primary_cell                  | splicing        |             13 |                     9 |       0.997888 |       2.26693 |          11.7811  |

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

### `pos_LTR7_PLS_promoter` (`chr4:46909121-46909457:-:LTR79`)
- **Top functionality**: `gene_expression` | **Plotted biosample**: `testis` (`UBERON:0000473`)
- **ISM peak 15-bp sequence** (centered at 1-based `46909159`): `AAACTTACCAAGGAC`
- Track overlay: `dissect_pos_LTR7_PLS_promoter_tracks.png`
- ISM SeqLogo: `dissect_pos_LTR7_PLS_promoter_ism.png`

### `disc_LINE_ccre_02` (`chr11:67365788-67366317:-:L2`)
- **Top functionality**: `splicing` | **Plotted biosample**: `motor neuron` (`CL:0000100`)
- **ISM peak 15-bp sequence** (centered at 1-based `67366170`): `CTGGAAGCCAGATTG`
- Track overlay: `dissect_disc_LINE_ccre_02_tracks.png`
- ISM SeqLogo: `dissect_disc_LINE_ccre_02_ism.png`

### `young_lowmap_AluY` (`chr6:106326293-106326586:+:AluYk4`)
- **Top functionality**: `tss_promoter` | **Plotted biosample**: `endothelial cell of umbilical vein` (`CL:0002618`)
- **ISM peak 15-bp sequence** (centered at 1-based `106326480`): `AGTCTGAGGCAGGAG`
- Track overlay: `dissect_young_lowmap_AluY_tracks.png`
- ISM SeqLogo: `dissect_young_lowmap_AluY_ism.png`

### `disc_LINE_ccre_01` (`chrX:21168802-21169059:-:L1MA4`)
- **Top functionality**: `chromatin_accessibility` | **Plotted biosample**: `foreskin melanocyte` (`CL:2000045`)
- **ISM peak 15-bp sequence** (centered at 1-based `21168889`): `TCAGGACAATTGGGG`
- Track overlay: `dissect_disc_LINE_ccre_01_tracks.png`
- ISM SeqLogo: `dissect_disc_LINE_ccre_01_ism.png`

### `disc_intronic_splicing_cand_01` (`chr10:76208872-76209183:+:AluSq`)
- **Top functionality**: `chromatin_3d` | **Plotted biosample**: `H1-hESC` (`EFO:0003042`)
- **ISM peak 15-bp sequence** (centered at 1-based `76208915`): `CTTTGGGAGGCCGAG`
- Track overlay: `dissect_disc_intronic_splicing_cand_01_tracks.png`
- ISM SeqLogo: `dissect_disc_intronic_splicing_cand_01_ism.png`

### `disc_LTR_ccre_01` (`chr7:45498771-45499338:+:LTR49`)
- **Top functionality**: `histone_marks` | **Plotted biosample**: `HUES48` (`EFO:0007083`)
- **ISM peak 15-bp sequence** (centered at 1-based `45499097`): `TTTGCCATTATAACC`
- Track overlay: `dissect_disc_LTR_ccre_01_tracks.png`
- ISM SeqLogo: `dissect_disc_LTR_ccre_01_ism.png`

## 4b. AlphaGenome v2 Hybrid Follow-Up (CpG Methylation, Single-Cell ATAC & Single-Cell RNA)

Each top `v1`-discovered hit was re-evaluated on **AlphaGenome v2** conditioned on its top discovered tissue (`condition_curie`), adding per-CpG `METHYLATION`, `SC_ATAC`, and `SC_GENE_EXPRESSION` alongside `v2` bulk validation:

| pilot_label                    | repName   | biosample_name   | condition_curie   | v2_output_type     |   v2_best_raw_score | v2_top_target   |
|:-------------------------------|:----------|:-----------------|:------------------|:-------------------|--------------------:|:----------------|
| pos_LTR7_PLS_promoter          | LTR79     | testis           | UBERON:0000473    | METHYLATION        |         -0.255708   | CpG:46908522    |
| pos_LTR7_PLS_promoter          | LTR79     | testis           | UBERON:0000473    | SC_ATAC            |         -1.40837    |                 |
| pos_LTR7_PLS_promoter          | LTR79     | testis           | UBERON:0000473    | SC_GENE_EXPRESSION |         -3.03869    | COX7B2          |
| pos_LTR7_PLS_promoter          | LTR79     | testis           | UBERON:0000473    | RNA_SEQ            |         -3.1701     | COX7B2          |
| pos_LTR7_PLS_promoter          | LTR79     | testis           | UBERON:0000473    | CAGE               |         -6.30369    |                 |
| pos_LTR7_PLS_promoter          | LTR79     | testis           | UBERON:0000473    | ATAC               |         -1.57116    |                 |
| pos_LTR7_PLS_promoter          | LTR79     | testis           | UBERON:0000473    | DNASE              |         -2.78983    |                 |
| pos_LTR7_PLS_promoter          | LTR79     | testis           | UBERON:0000473    | CHIP_TF            |         -2.36882    | POLR2G          |
| pos_LTR7_PLS_promoter          | LTR79     | testis           | UBERON:0000473    | CHIP_HISTONE       |         -0.879848   | H3K27ac         |
| pos_LTR7_PLS_promoter          | LTR79     | testis           | UBERON:0000473    | SPLICE_SITES       |          0.88757    | COX7B2          |
| disc_LINE_ccre_02              | L2        | motor neuron     | CL:0000100        | METHYLATION        |          0.112247   | CpG:67366375    |
| disc_LINE_ccre_02              | L2        | motor neuron     | CL:0000100        | SC_ATAC            |         -0.231769   |                 |
| disc_LINE_ccre_02              | L2        | motor neuron     | CL:0000100        | SC_GENE_EXPRESSION |         -0.0182976  | ENSG00000275484 |
| disc_LINE_ccre_02              | L2        | motor neuron     | CL:0000100        | RNA_SEQ            |         -0.0154653  | ENSG00000275484 |
| disc_LINE_ccre_02              | L2        | motor neuron     | CL:0000100        | CAGE               |         -0.100311   |                 |
| disc_LINE_ccre_02              | L2        | motor neuron     | CL:0000100        | ATAC               |         -0.342746   |                 |
| disc_LINE_ccre_02              | L2        | motor neuron     | CL:0000100        | DNASE              |         -0.167594   |                 |
| disc_LINE_ccre_02              | L2        | motor neuron     | CL:0000100        | CHIP_TF            |         -0.141011   | NFYB            |
| disc_LINE_ccre_02              | L2        | motor neuron     | CL:0000100        | CHIP_HISTONE       |         -0.215516   | H3K4me1         |
| disc_LINE_ccre_02              | L2        | motor neuron     | CL:0000100        | SPLICE_SITES       |          0.100831   | CLCF1           |
| young_lowmap_AluY              | AluYk4    | testis           | UBERON:0000473    | METHYLATION        |         -0.945058   | CpG:106326689   |
| young_lowmap_AluY              | AluYk4    | testis           | UBERON:0000473    | SC_ATAC            |          0.3911     |                 |
| young_lowmap_AluY              | AluYk4    | testis           | UBERON:0000473    | SC_GENE_EXPRESSION |         -0.0201454  | U4              |
| young_lowmap_AluY              | AluYk4    | testis           | UBERON:0000473    | RNA_SEQ            |          0.0264649  | ENSG00000233941 |
| young_lowmap_AluY              | AluYk4    | testis           | UBERON:0000473    | CAGE               |          3.37634    |                 |
| young_lowmap_AluY              | AluYk4    | testis           | UBERON:0000473    | ATAC               |          1.25324    |                 |
| young_lowmap_AluY              | AluYk4    | testis           | UBERON:0000473    | DNASE              |          1.70127    |                 |
| young_lowmap_AluY              | AluYk4    | testis           | UBERON:0000473    | CHIP_TF            |          0.873695   | POLR2A          |
| young_lowmap_AluY              | AluYk4    | testis           | UBERON:0000473    | CHIP_HISTONE       |          0.495923   | H3K27ac         |
| disc_LINE_ccre_01              | L1MA4     | SK-MEL-5         | EFO:0005720       | METHYLATION        |         -0.715219   | CpG:21168579    |
| disc_LINE_ccre_01              | L1MA4     | SK-MEL-5         | EFO:0005720       | SC_ATAC            |         -2.26307    |                 |
| disc_LINE_ccre_01              | L1MA4     | SK-MEL-5         | EFO:0005720       | SC_GENE_EXPRESSION |         -0.137863   | ENSG00000283546 |
| disc_LINE_ccre_01              | L1MA4     | SK-MEL-5         | EFO:0005720       | RNA_SEQ            |         -0.0976462  | CNKSR2          |
| disc_LINE_ccre_01              | L1MA4     | SK-MEL-5         | EFO:0005720       | CAGE               |         -0.0302312  |                 |
| disc_LINE_ccre_01              | L1MA4     | SK-MEL-5         | EFO:0005720       | ATAC               |         -2.56614    |                 |
| disc_LINE_ccre_01              | L1MA4     | SK-MEL-5         | EFO:0005720       | DNASE              |         -3.505      |                 |
| disc_LINE_ccre_01              | L1MA4     | SK-MEL-5         | EFO:0005720       | CHIP_TF            |         -2.27475    | POLR2AphosphoS5 |
| disc_LINE_ccre_01              | L1MA4     | SK-MEL-5         | EFO:0005720       | CHIP_HISTONE       |         -1.3786     | H3K27ac         |
| disc_intronic_splicing_cand_01 | AluSq     | H1-hESC          | EFO:0003042       | METHYLATION        |         -1.12919    | CpG:76208827    |
| disc_intronic_splicing_cand_01 | AluSq     | H1-hESC          | EFO:0003042       | SC_ATAC            |          1.9867     |                 |
| disc_intronic_splicing_cand_01 | AluSq     | H1-hESC          | EFO:0003042       | SC_GENE_EXPRESSION |          0.030323   | RN7SL518P       |
| disc_intronic_splicing_cand_01 | AluSq     | H1-hESC          | EFO:0003042       | RNA_SEQ            |          0.00348854 | ENSG00000228280 |
| disc_intronic_splicing_cand_01 | AluSq     | H1-hESC          | EFO:0003042       | CAGE               |          0.156156   |                 |
| disc_intronic_splicing_cand_01 | AluSq     | H1-hESC          | EFO:0003042       | ATAC               |          2.78914    |                 |
| disc_intronic_splicing_cand_01 | AluSq     | H1-hESC          | EFO:0003042       | DNASE              |          3.0224     |                 |
| disc_intronic_splicing_cand_01 | AluSq     | H1-hESC          | EFO:0003042       | CHIP_TF            |          4.28738    | RAD21           |
| disc_intronic_splicing_cand_01 | AluSq     | H1-hESC          | EFO:0003042       | CHIP_HISTONE       |          1.18058    | H3K4me1         |
| disc_intronic_splicing_cand_01 | AluSq     | H1-hESC          | EFO:0003042       | SPLICE_SITES       |          0.00599767 | LRMDA           |
| disc_LTR_ccre_01               | LTR49     | HUES48           | EFO:0007083       | METHYLATION        |          0.149723   | CpG:45498684    |
| disc_LTR_ccre_01               | LTR49     | HUES48           | EFO:0007083       | SC_ATAC            |         -1.09666    |                 |
| disc_LTR_ccre_01               | LTR49     | HUES48           | EFO:0007083       | SC_GENE_EXPRESSION |         -0.0502673  | ADCY1           |
| disc_LTR_ccre_01               | LTR49     | HUES48           | EFO:0007083       | RNA_SEQ            |         -0.0533767  | ADCY1           |
| disc_LTR_ccre_01               | LTR49     | HUES48           | EFO:0007083       | CAGE               |         -0.0255775  |                 |
| disc_LTR_ccre_01               | LTR49     | HUES48           | EFO:0007083       | ATAC               |         -0.622056   |                 |
| disc_LTR_ccre_01               | LTR49     | HUES48           | EFO:0007083       | DNASE              |         -0.709165   |                 |
| disc_LTR_ccre_01               | LTR49     | HUES48           | EFO:0007083       | CHIP_TF            |         -0.856254   | RBFOX2          |
| disc_LTR_ccre_01               | LTR49     | HUES48           | EFO:0007083       | CHIP_HISTONE       |         -1.5014     | H3K27ac         |

## 5. Genome-Wide Scale-Up Projections

| Genome-Wide Tier | Approx. Copies | Stage 1 (Atlas AVI) Est. Wall Time (4 workers) | Stage 2 (1 Mb K=3) Est. Wall Time (if run on top 10%) |
|---|---:|---:|---:|
| Focused Subfamily / Gene-Panel Screen | 1,000 | ~0.1 h | ~0.1 h |
| High-Priority cCRE + Exonized TE Screen | 25,000 | ~2.6 h | ~1.7 h |
| Broad cCRE-Overlapping Genome-Wide Pool | 100,000 | ~10.4 h | ~6.9 h |
