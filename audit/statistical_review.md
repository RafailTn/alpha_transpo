# Statistical review of alpha-transpo before revision

> Historical snapshot. The current reruns and coverage limits are in [README section 6](../README.md#6-revised-results-after-atlas-recovery). The original line references and statistics below apply to the archived outputs.

**Keep the screen for ranking. Rework the comparison design before making confirmatory claims.** Fix the checkpoint and reporting bugs before scaling up. The calculations reproduce, but the selected discoveries and ordinary controls have different score distributions even within the categories used for calibration.

## What reproduced

The audit covers the five completed runs in the working tree, excluding superseded results. I recomputed empirical ranks including control leave-one-out ranks, checked both sets of BH adjustments with SciPy, and reconstructed group tests from rank variances. The input was saved Stage 2 summary data. I also checked cached perturbation spans for all copies longer than 1,500 bp. I did not repeat model inference.

| Run | Testable discoveries | Minimum empirical BH q | Exploratory copies | Exploratory copy × functionality calls |
|---|---:|---:|---:|---:|
| Pilot | 20 | 0.1154 | 0 | 0 |
| Tier 5a | 410 | 0.0852 | 136 | 281 |
| SVA | 140 | 0.3446 | 0 | 0 |
| Alu | 1,338 | 0.1229 | 315 | 578 |
| LINE-1 | 1,424 | 0.0610 | 620 | 1,221 |

No empirical q passes 0.05. This is a result about the configured tests. The empirical p floor is 1/(n+1), and the smaller 1/(20n) bound in README line 143 applies only when tail fitting is available. The pilot q of 0.068 in the README is the exploratory minimum. The pilot has no independent reference labels across all eight modalities to establish sensitivity and specificity.

## Findings that change interpretation

1. **Withdraw the estimated 4–5% false-call fraction.** The README acknowledges selection and the exploratory nature of the tail fit. The issue is the quantitative forecast in `dissect.py:843–846,896`. It transfers a pooled rate from ordinary controls to Atlas-selected tests. As a diagnostic I ranked controls by maximum Atlas score within each null stratum and split at percentile >90. Among LINE-1 control tests, 0.905% in the upper group passed the exploratory rule versus 0.334% elsewhere. The corresponding Alu rates were 0.531% and 0.213%. Even empirical p ≤ 0.05 occurred in 9.85% versus 3.84% for LINE-1. These are descriptive rates on correlated tests. They show sensitivity to selection and do not estimate the true false discovery fraction. Reweighting controls to discovery stratum counts alone barely changes the LINE-1 projection (44.7 to 45.3 tests). It leaves within-stratum selection differences intact.

2. **The null pools materially different genomic compartments.** In `controls.py:51–60` and `aggregate.py:524–535,810–880`, one class combines UTR, exon and promoter overlaps. Among genic LINE-1 copies, 38.5% of discoveries and 7.9% of controls are UTR overlaps. For Alu the figures are 35.3% and 7.2%. I subdivided existing strata by genomic compartment for the group tests, retaining the original testable cohort and BH family. Pilot positive shifts fell from 6/8 to 3/8. Splicing q moved from 0.0099 to 0.315, gene expression to 0.062 and accessibility to 0.068. The other four runs retained their group decisions. LINE-1 polyadenylation's estimated probability of outranking a control fell from 0.632 to 0.607, counting ties as half. This is a sensitivity check with some small cells, not a replacement calibration. All testable SVA discoveries are intergenic, so the SVA results have especially narrow scope.

3. **Same-family matching is overstated.** Sampling includes family, but the empirical test pools families. In Tier 5a all 410 discoveries have fewer than 80 same-family controls in their stratum, and two CR1 copies have none. The 80-control check is for the pooled stratum. Describe this as a pooled reference in mixed runs or require family-specific support. The single-family runs avoid this particular problem.

4. **TF enrichment depends on the background.** `networks.py:296–340` uses cCRE class × length quartile over all discoveries. README line 162 implies cCRE class × null stratum. Replacing the strata as documented and holding all 910 Alu pairs fixed moved AluY–POLR2A q from 0.0203 to 0.1715 and AluY–POLR2AphosphoS5 from 0.0367 to 0.2132. POLR2G and RBFOX2 remained below 0.001. These associations use exploratory edges. Use testable copies only, predefine the strata, and preserve the evidence column through edge grouping (`networks.py:149–155,201–218,281–292`). Current exported TF and gene edges lose it.

## Fix before the next run

- **Cache integrity.** `atlas_prescreen.py:811–821,832–867` accepts existing chunk numbers without checking membership and counts attempted rows as complete. Pilot and Tier 5a show 100% progress, yet their Stage 1 summaries lack 820 and 411 cohort IDs and contain 146 and 321 excess duplicate rows respectively. Of the testable long controls, 35 pilot and 11 Tier 5a lack hotspot records and use midpoint windows. A further 18 untestable pilot long controls disagree with their recorded hotspot windows. All checked long windows in the three family runs agree. Validate exact ID sets, uniqueness and configuration on resume. Recover missing scores and invalidate affected windows before reaggregation. Stage 2 reuse currently checks seed indices without comparing windows (`perturb.py:414–445`). Reject legacy caches in direct aggregation too, where missing scorer fields are currently filled with blanks (`aggregate.py:1144–1150`).
- **Denominators and ties.** `aggregate.py:1181,1238–1245` counts controls that contribute no ranks. Pilot all uses 1,291 of the reported 1,486, pilot cCRE uses 1,156, and Tier 5a non-cCRE uses 1,685 of 1,807. Restrict reported counts and control fractions to participating strata. The strict exceedance expectation 1/(n+1) is an upper bound with ties. All 389 testable SVA splicing statistics are zero. Permuting these labels yields zero strict exceedances, while the report says 1.10 expected. The tie-adjusted win probability is 0.5 even though the z statistic is undefined.
- **Configuration and tissue counts.** Propagate the configured `--fdr` into `aggregate.py:1256–1324` and `dissect.py:841,892–894`, which assume 0.05. `perturb.py:285–291` retains the top 25 rows per scorer even below the floor and uses 0.015 for 3D. `aggregate.py:700–706,729–776` counts eligible retained rows and uses the run-wide union as the measured denominator. Document that definition, distinguish unavailable from undetected, and use explicit assay coverage for tissue breadth.

## Recommended design

For prioritization, report effects, descriptive ranks, group differences and coverage. For inference beyond Atlas selection, define the target population first. Apply equivalent selection to the reference population or calibrate on independent data with comparable selection, annotation, family and window support. Where comparable controls do not exist, report the limitation. Predefine the testing family and incorporate magnitude requirements before adjustment, for example by setting subthreshold p-values to one. Check calibration of the full selection and calling procedure on held-out genomic blocks, accounting for shared controls, nearby loci and correlated modalities. More controls improve rank resolution only after the comparison is defensible.

## Reproduction

The original results were deleted. Reproducing this historical audit requires a separate copy of the pre-revision Parquet results and Stage 2 caches. For current results, run `uv run python audit/verify_reruns.py`. The script reads existing files and prints diagnostics. It uses the repository's tail fitter and exact enrichment helper for those checks. Reproducing a fit does not validate its assumptions. The existing suite passed all 36 tests.
