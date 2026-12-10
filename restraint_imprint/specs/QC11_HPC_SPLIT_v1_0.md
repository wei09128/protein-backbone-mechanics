# QC11 - REGISTRATION v1.0 (07 Dec 2026): remaining confirmatory QM cases run on the LSUHS HPC

Status: REGISTERED 07 Dec 2026 ~11:16 CST (Wei approved; ledger QC11, v3.49), before any HPC production case.

1. **What changes.** Only the machine for a fixed list of not-yet-started cases. Method, kit and design are unchanged:
   PBM_QM_CONFIRM_v2 (qmc2.py sha c712a3f5..., qmc_v11.py sha 150c7333..., QC5 sha 3a87b1e9...), DESIGN.json sha
   ec069f40... (def2-TZVP, k 8, 20 residues), ORCA 6.1.1 (same build), Open MPI 4.1.6, 4 processes per case, the same xtb
   version as the workstation (enforced by preflight). The HPC calls the kit's own run_case; acceptance rules, tolerances
   and the failure rules (QC5) are untouched.
2. **Why.** Throughput: 65 of 160 cases accounted for on 7 Dec (61 PASS, 4 FAIL); ~4.2 cases/day locally projects ~30 Dec.
   The reason is capacity, not any result; no outcome endpoint has been computed.
3. **Split (fixed by ws_make_bundle.py at bundle time; list sha in MANIFEST.json).** Workstation: all finished cases, the
   5 running at bundle time, and the next 3 in run order (reserved). HPC: every other not-yet-started case (CLUSTER_LIST.txt).
   The workstation runner is stopped right after the bundle is made, so it starts no case beyond the reserved ones.
4. **Agreement check (fixed before any HPC result).** ALA-2-def2-tzvp and CYS-4-def2-tzvp (both PASS on the workstation)
   are rerun on the HPC. AGREE if both PASS on the HPC and every angle term differs by <= 0.02 deg and every bond term by
   <= 0.0005 A (the QC5 stationarity tolerances); chi1 differences are reported, not judged. Production may run in
   parallel; if the verdict is DISAGREE, all HPC production results are set aside (kept, not used) and the remaining cases
   return to the workstation. The check cases themselves are never merged (workstation results stand).
5. **Duplicates.** If a case is finished on both machines, the workstation result is used; the HPC copy is kept under
   hpc_provenance/duplicates.
6. **Interruptions.** A case whose process is killed by the infrastructure (job cancelled, node failure) leaves no
   status.json and is rerun from scratch (as ALA-3/4 after the 21-22 Nov restart). Any status.json written as FAIL stands,
   as on the workstation; failures are not rescued.
7. **Merge and analysis.** Finished HPC cases are copied into ~/pbm_qm_confirm_orca/cases (ws_merge_results.py, never
   overwriting) with provenance (CLUSTER_PREFLIGHT.json, CHECK_RESULT.json, MERGE.json, per-case machine.json); leftovers
   run on the workstation; one `run.sh analyse` over all 160. Panel-complete rule unchanged (>= 144/160 PASS).
