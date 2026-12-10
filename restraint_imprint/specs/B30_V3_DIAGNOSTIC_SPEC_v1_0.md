# B30 held-out agreement of MechLib v3: diagnostic specification v1.0

17 Nov 2026, Claude; frozen (SHA-256 recorded in the evidence ledger) before any v3 prediction is compared with any held-out deposit. Agreed in principle with Wei, 17 Nov.

## Role
A diagnostic, not a referee. The v3 specification (v1.1, 13 Nov) stated in advance that v3, built to remove agreement deposits owe to their libraries, should agree **less** well than v2 with held-out deposits. This analysis measures by how much. It cannot support or refute either library's strength, cannot change v3 (frozen, sha 8404d010), cannot alter the referee hierarchy (DECISIONS; DEC4–DEC7) and is never used to tune, select or shrink a library.

## Cohort and subset (unchanged from the frozen clean benchmark, B8/B9)
- Held-out join: 618,881 junction rows, 1,295 structures, 479 sequence components; frozen inputs junctions 8b3ccb9e, metadata 2e1a820d, strata 34525a76, fit manifest 967c6284, CDL 79c197e5, addendum 1139dfb6; v2 targets ef7b86b3.
- Primary subset: B30_window_pass = pass (386,705 rows), as defined in the frozen benchmark. Sensitivity: all rows.
- No addition or exclusion after any score is seen.

## Scoring (the frozen scorer, unchanged)
- Code: score.py (sha 28a51b8d) and build_cdl_gap_rows.py (sha 7cfbc0f5) from PBM_CLEAN_REBUILD_v1, imported unchanged; the kit refuses to run if either hash differs.
- Terms: the frozen scorer's two carbonyl-angle endpoints, Cα–C–N and O–C–N. Cα–C–O is not an endpoint of the frozen held-out benchmark and is not added.
- Prediction: score_term() applied once with the v2 targets and once with the v3 targets (same layout; v3 content in the `__v2` keys), on the same rows; CDL is evaluated by the same call. The kit checks that both calls keep identical rows.
- Error: absolute deviation per junction; structure mean; component mean of structure-level differences.

## Gate (before any v3 number is computed)
Recomputed v2 results must reproduce the frozen benchmark exactly (|difference| < 1e-12): Cα–C–N B30_primary v2 − unsplit −0.04937190310486871; v2 − CDL on REFMAC deposits +0.025727900479133443. On failure the run stops and writes nothing about v3.

## Contrasts (per angle; B30_primary primary, all rows sensitivity)
- v3 − v2 and v3 − CDL (negative = v3 closer to deposits), in four strata: all held-out, PHENIX post-default (CDL's home), REFMAC, expanded (REFMAC, BUSTER, SHELXL).
- Uncertainty: the frozen scorer's bootstrap() (sequence-component multinomial weights, 10,000 draws, seed 20261106), unchanged.
- Reported with each contrast: structures, components, junctions, group-weighted MAE of v2, v3 and CDL.

## Reading (fixed now; per angle, all-strata B30_primary contrast v3 − v2)
- Interval entirely > 0: "v3 agreed less well than v2 with held-out deposits", as expected.
- Interval includes 0: "v3 and v2 agreed about equally well".
- Interval entirely < 0: "v3 agreed slightly better than v2", against expectation; read with the stratum results, because on PHENIX post-default deposits agreement with a CDL-like pattern is partly inherited.
The text for each case is fixed in REFEREE_OUTCOME_TEXT_v1 block C. No winner is declared and no physical claim is made.

## Outputs
B30_V3_RESULT.json (gate, contrasts, coverage, input and code hashes), STRUCTURE_MAE_V3.tsv, RUN_LOCK.json.
