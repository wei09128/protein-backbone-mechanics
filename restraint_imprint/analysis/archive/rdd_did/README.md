# PBM_RDD_DID_v1 — did deposited geometry jump when PHENIX switched CDL on?

Read-only. Reads PDB headers + the feature CSV + the CDL v1.2 table; writes only to --out.

Per structure: CDL-shape slope b (within-structure, class-centred regression of observed
geometry on the CDL target). b=1 follows CDL's phi/psi shape fully, b=0 is flat.
PRIMARY outcome (fixed in code before running): composite b = mean over tau, Ca-C-N, Ca-C-O, C-N-Ca.

Analyses: (1) regression discontinuity on PHENIX build (cut 2155; bandwidths 400/700/1100;
with/without resolution covariate); (2) break scan + placebo cutoffs 1700/2600/3000;
(3) difference-in-differences PHENIX vs REFMAC (+/-3 y around the switch date estimated
as the 5th percentile deposition date of builds >= 2155) + yearly event-study table;
(4) placebo: REFMAC alone across the same date. Bootstrap over structures (1000).

Synthetic check (built-in jump 0.5 at build 2155): RDD recovered 0.49 (CI 0.46-0.52),
break scan located 2147, REFMAC placebo -0.007 (CI spans 0).

Caveats: users can override the PHENIX default (fuzzy design -> the jump is a lower bound);
mixed-altloc rows are guarded by duplicate-key removal and an 8-MAD outlier cut, not by
re-extraction; mmCIF-only entries without a .pdb file are skipped (counted in headers.tsv).

## Placebo outcome: scrambled CDL (pbm_rdd_scramble_placebo.py)
Permutes CDL (phi,psi) cells within each class (20 permutations), recomputes b, and reruns
the RDD (h=700, resolution covariate) and DiD. Imprint of CDL's specific shape predicts:
real-table jump, scrambled jumps centred on zero. Reuses headers.tsv from the main run.
Synthetic check: real RDD 0.49 vs scrambled mean -0.001 (range -0.02..0.01).

## Second natural experiment: CCP4 PTRANS revision (pbm_ptrans_natural_experiment.py)
Commit 16 Apr 2018 changed the trans-peptide-into-Pro link: Ca-C-N +1.515 deg, O-C-N -1.984 deg,
C-N +0.011 A. Outcome per structure: before-Pro minus non-Pro residual (reference surface from
pre-commit deposits only). DiD REFMAC vs PHENIX (pre < 2018-04-16, post >= 2019-01-01, 2015-2022),
half-year event study, and a by-REFMAC-version table (which release first shows the new targets).
Synthetic check (injected +1.0 / -1.5 / +0.008 in post-2018-09 REFMAC): recovered +0.95 / -1.52 / +0.0076.

## PTRANS v2, fixed control (pbm_ptrans_fixed_control.py)
Disclosed design correction: v1's PHENIX control crossed its own CDL switch inside the pre window.
Test 1: within REFMAC, versions <=5.8.0189 (deposited from 2012) vs 5.8.0222-0267, and vs >=5.8.0352.
Test 2: DiD with PHENIX restricted to CDL-era builds (>=2155); pre 2017-01-01..2018-04-15,
post 2019-01-01..2022-06-30; PHENIX-only change reported as placebo. Synthetic plumbing check passed
(T2 recovered +0.90 / -1.56 / +0.0079 against injected +1.0 / -1.5 / +0.008; PHENIX-only ~0).

## Planarity transmission test (pbm_ptrans_planarity_test.py)
PTRANS never changed Ca-C-O. Prediction recorded in the project doc before running: before-Pro
Ca-C-O contrast in REFMAC shifts +1.42 deg (5.8.0222-0267 vs <=0189) and +0.46 deg (>=0352 vs <=0189);
CDL-era PHENIX ~0; sum of the three carbonyl-C angle contrasts ~0. Same groups/reference as the
fixed-control run. Synthetic check: closure held (sum of three +0.02 / -0.04).

## Event study (pbm_event_study.py) - reviewer follow-up
Reads structure_scores.tsv from pbm_rdd_did.py. A: PHENIX x year event-study regression with year
fixed effects and resolution, reference = last full year before --release-date (use 2015-10-06,
phenixbb announcement of build 1.10.1-2155), leads should include 0. B: PHENIX mean b by 200-build
bins with bootstrap CIs. Optional --cluster-col for a sequence-group cluster bootstrap.
