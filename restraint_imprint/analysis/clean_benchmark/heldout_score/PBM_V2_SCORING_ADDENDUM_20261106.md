# MechLib v2 scoring addendum

6 November 2026 · Prespecified before held-out predictions or errors.

This addendum supersedes the earlier full-set primary and equal-structure weighting for this benchmark. All frozen geometry and metadata hashes remain authoritative. Primary analyses use the atlas-style B30-pass junctions (386,705 of 618,881 before predictor coverage). Repeat the analyses on the full geometry-QC set as sensitivity analyses. Keep the same predictor fits for both.

## Populations

The whole-cohort v2 versus matched unsplit v1 comparison includes every geometry-QC structure with common scored junctions, regardless of refinement label. The program contrasts use PHENIX post-default (821 structures before junction filtering) and REFMAC (412) as the primary comparison strata. The expanded comparator pools REFMAC, BUSTER and SHELXL (451 before filtering) as a sensitivity analysis. Report BUSTER and SHELXL counts separately. The single unidentified other-program entry stays out of program contrasts. The four pre-default PHENIX, two unresolved PHENIX, and 16 mixed-program entries also stay out of program contrasts.

These strata are defined by deposited program and version. The Phenix CDL v1.2 default begins at 1.10-2155 (Moriarty et al., 2016, DOI 10.1107/S2059798315022408). BUSTER documentation illustrates EH99 and supports custom dictionaries. Program labels alone leave the actual restraints unresolved. Use “REFMAC comparator” and “PHENIX post-default” in results. The historical matched analysis remains the pre/post-default comparison.

## Primary outcome and prespecified contrasts

Use absolute Cα–C–N(next) error in degrees on common v1/v2/CDL junctions. Compute each paired contrast as a mean over junctions within each structure, then over structures within each sequence group and analysis stratum. Average groups equally. Retain per-structure and per-group counts.

1. Whole cohort utility. Estimate v2 MAE minus matched unsplit v1 MAE. Improvement requires the upper endpoint of the two-sided 95% interval below zero.
2. Comparator utility. Estimate v2 MAE minus stock CDL MAE in REFMAC. Use the same criterion. Repeat in the expanded comparator.
3. Main imprint prediction. Define CDL advantage as MechLib MAE minus CDL MAE. Estimate PHENIX post-default advantage minus REFMAC advantage using matched unsplit v1 as the primary reference. A positive contrast with the lower endpoint above zero supports the prediction. Repeat with v2 as a prespecified secondary check and report its estimate even if the sign differs.

Use 10,000 paired bootstrap draws, seed 20261106. Sample entire sequence components with replacement from the union of components represented in the contrast. For cross-program contrasts, use the same sampled component multiplicities in both strata. Compute each stratum mean over its sampled groups and report the number of groups shared across strata. This preserves dependence when a component spans programs. Use percentile intervals. Report each contrast separately and keep the secondary analyses descriptive. These prospective comparisons can replicate a program-associated pattern in independent structures. The controlled intervention supplies separate causal evidence.

## Secondary outcomes

Report O–C–N(next) and C–N(next) separately in native units, with audited mappings and matched unsplit/v2 fits. For the historical ten terms, report the termwise cross-program CDL-advantage contrasts and the legacy aggregate only after matching its implementation and QC. Cα–C–N is the sole overlap between the three-term upgrade and the historical ten-term set. A ten-term v2 panel therefore uses the unchanged unsplit predictions for the other nine terms and labels that explicitly. Preserve a common denominator per contrast and report availability, including v2 fallback and B30 attrition by stratum.

## Execution gate

Archive and hash the addendum, cohort and geometry manifests, refinement strata, training inputs, fitted tables and exact scoring code before held-out evaluation. Review the code against hand-calculated atom mapping, seam, fallback, equal-group weighting and cross-stratum bootstrap fixtures. Held-out scoring follows implementation review and checksum verification.
