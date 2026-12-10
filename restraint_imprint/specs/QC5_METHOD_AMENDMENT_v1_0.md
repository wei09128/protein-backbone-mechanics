# QC5: method amendment to the confirmatory QM specification v1.0 (v1.0, FROZEN 19 Nov 2026)

Frozen with its SHA-256 in the evidence ledger before any calculation with the chosen method other than the gradient gate. Approved by Wei Chen, 19 Nov 2026 ~09:22 CST. It supersedes the QA1 draft (convergence handling only), which is withdrawn.

## 1. Why the amendment is needed (ledger QC3)
- **What psi4 does:** with ddX solvation, psi4 returns an analytic gradient without error, although its manual states that analytic gradients are not available with dd-based solvation models.
- **What we measured,** at the last frame of timing case ALA-2 (def2-TZVP, water), along the residual gradient with rigid-body and constrained-dihedral directions projected out:
  - finite-difference / analytic ratio 0.382 and 0.379 at h = 0.005 and 0.01 bohr in water;
  - 1.003 in vacuum.
- **What it does to the endpoint:** one step to the water line minimum moves Cα–C–N by +0.038° and Cα–C–O by −0.035°, beyond the 0.02° stationarity limit.

Water-phase geometry optimisation with psi4 + ddX is therefore not valid for this experiment. No QM value had been compared with any library when this was found.

## 2. Status of earlier water calculations
All of the following are diagnostic only and cannot enter the confirmatory analysis, the method choice or any library:
- the pilot water arms (S1, B1, F1),
- the exploratory screen SCR1,
- the basis allowance δ_b of v1.0,
- the two v1.0 timing cases (ALA-1, ALA-2; stopped 18 Nov 14:21, trajectories preserved in ~/pbm_qm_confirm_preQA1/).

The pilot's vacuum arm (R0) is unaffected.

## 3. Unchanged from v1.0
- **Question and molecule:** ACE–X–Ala–NME, the following Ala at (−120°, 130°), charges as at pH 7 (His as HIE).
- **Start geometries:** the 160 tleap geometries built by v1.0 are reused unchanged and checked against the points. The xtb (ALPB water) constrained pre-optimisation is kept, for speed only.
- **Points:** QM_POINTS_v1_0.tsv (sha b8e2cedd…) with ρ in QM_POINTS_RHO_v1_0.tsv.
- **Endpoint, analysis, decision rule, reading table and allowed wording** (spec sections 6, 8b and 10). They are executed by the frozen v1.1 module qmc_v11.py (sha 150c7333…), unmodified.
- **Feasibility ladder:** a 28-day budget; drop to the smaller basis with its allowance; reduce k from 8 to 4; then 12 residues; then external compute.
- **QC:** constraint error ≤ 0.5°, all peptides trans, connectivity unchanged.
- **Independence rules:** no library learns from QM (DEC4), and the QM is never used to choose between library variants.

## 4. Method (selected by the gate: correctness, then reproducibility, then feasibility, then closeness to v1.0)
- **Software:** ORCA 6.1.1 (Linux x86-64, shared, built against Open MPI 4.1.8), run with Open MPI 4.1.6 (conda env "starfusion"). OMPI_MCA_btl_vader_single_copy_mechanism=none.
- **Functional:** ωB97X-D3, ORCA keyword `wB97X-D3`. This replaces ωB97X-D, which ORCA does not provide; it is the same range-separated ωB97X design with D3 dispersion. Fixed before any calculation, by closeness to v1.0.
- **Basis candidates:** def2-SVP and def2-TZVP; the choice follows section 7.
- **Integrals:** RIJONX with def2/J. That means RI for Coulomb and exact exchange, with no seminumerical exchange grid; closer to v1.0 than RIJCOSX and faster at def2-SVP.
- **SCF and grid:** VeryTightSCF; DEFGRID3.
- **Solvent:** CPCM(water), ORCA 6.1.1 defaults.
- **Gate result (ledger QC6):** both RIJCOSX and RIJONX passed every test. FD/analytic ratios were 0.999–1.002 at G1–G3 in water, in the G1 vacuum control and with def2-TZVP; the three step sizes agreed.

## 5. Gradient validation gate
Performed before freezing (ledger QC6; kit PBM_ORCA_GATE_v0, orca_gate.py sha 88a0e868…), on these terms:
- **Geometries:** G1 = the last frame of ALA-2, G2 = the ASP-1 start, G3 = the GLY-1 start.
- **Directions:** the projected residual direction plus three random projected directions (seed 20261118).
- **Steps:** central differences at h = 0.0025, 0.005 and 0.01 bohr.
- **Pass:** |FD/analytic − 1| ≤ 0.05, or |FD − analytic| ≤ 5×10⁻⁶ Eh/bohr when |analytic| < 1×10⁻⁵; step sizes agreeing within 5%.

## 6. Optimisation, convergence and stationarity (per case)
1. **Optimiser:** ORCA's optimiser at `VeryTightOpt`, MaxIter 200.
   - The four dihedrals (φ_X, ψ_X, φ_Ala, ψ_Ala) are constrained at their target values: `{ D i j k l value C }`, with 0-based atoms.
   - If MaxIter is reached or ORCA stops after at least one cycle, the run restarts from the last geometry, at most twice.
   - Otherwise the case is OPT_FAILED, a QC FAIL.
2. **Endpoint stationarity (unchanged):** re-optimise from the converged geometry with a fresh optimiser and the same settings. The three carbonyl angles must move ≤ 0.02° and every bond ≤ 0.0005 Å; at most 2 rounds. Otherwise STATIONARITY_FAILED, a QC FAIL.
3. **Final residual gradient (new):** take an analytic gradient at the final geometry, with the same settings and EnGrad. Project out rigid-body motions and the four constrained-dihedral directions. The projected Cartesian gradient must have rms ≤ 3×10⁻⁵ and max ≤ 1×10⁻⁴ Eh/bohr. Otherwise NOT_STATIONARY, a QC FAIL. (Scale: at the ALA-2 curvature, 1×10⁻⁴ corresponds to about 0.004° of angle bias.)
4. **Existing checks:** the v1.0 QC checks follow.
5. **Timing:** per-case time is the sum of optimisation, stationarity, final gradient and xtb time.

## 7. Fresh pilot and basis rule (QM against QM)
- **Pilot:** molecule B with X = Ala at the four v1.0 pilot points (α −60/−40, β −120/130, ppII −75/145, left 60/40), at def2-SVP and def2-TZVP, under section 6.
- **Basis rule:** use def2-TZVP if, for any carbonyl angle, the SD of the residue-centred (SVP − TZVP) shift over the four points exceeds 0.10° (the v1.0 threshold); otherwise def2-SVP.
- **Basis allowance δ_b** (used only if the design falls back to SVP): per angle, |slope of the centred (SVP − TZVP) shift on centred v3 predictions at the four points|. This reads v3 only as a slope scale, never against QM values at production points.
- **Freeze:** BASIS_RULE.json is written once, and its SHA-256 is recorded.

## 8. Timing, design, production, analysis
- **Timing:** Ala points 1–4 at the rule basis (and at def2-SVP too if the rule says TZVP), under section 6.
- **Design:** DESIGN.json (basis, k, residues, workers) is written once by the unchanged ladder, using the mean per-case time of passing timing cases. It records the QC5 and basis-rule hashes.
- **Production:** point-order-major, as in v1.0. Production runs with 5 workers × 4 processes after the M4 MD finishes. Pilot and timing may run beside the MD with 2 workers.
- **Analysis:** the frozen v1.1 analysis, unchanged. The panel is complete if ≥ 90% of design cases pass QC.

## 9. Disclosures
- **Functional:** the change from ωB97X-D to ωB97X-D3 and the change of solvent model (ddX-PCM to CPCM) are reported in Methods with this amendment's reason.
- **Raw values seen:** the raw carbonyl angles of the two v1.0 timing cases (production points ALA-1 and ALA-2, under the invalid method) were displayed during the diagnosis; they are not used.
