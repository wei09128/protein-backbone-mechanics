# Potential-shape screen for MechLib corrections (EXPLORATORY; v0, 30 Nov 2026)

**Role.** Exploratory screen for the next study (a better general library). It decides nothing in the current paper, does not touch M4 (lock, builder, runner, scorer, outputs) and is never used to choose or rename a library here. Frozen before any trajectory.

**Question.** With v3's target surfaces and AMBER's force constants unchanged, does the *shape* of the bonded correction (harmonic vs Huber, saturating or flat-bottom) change stability, local geometry or backbone 3J(HN,Ha) in GB3 and ubiquitin enough to justify a confirmatory study?

**Arms (per protein):** AMBER_FIXED; V3_HARMONIC (= M4 MECHLIB_V3, rebuilt from its expression); V3_HUBER; V3_SATURATING; V3_FLATBOTTOM.

**Correction** for each of the 11 M4 terms, d = q - q_M(phi,psi), q_A = AMBER equilibrium, k = AMBER force constant:
  dU = lambda * [ f(d) - 0.5 k (q - q_A)^2 ],  lambda = 1 (lambda = 0 reproduces AMBER exactly).
  delta = c sqrt(RT/k), c = 2, T = 298 K (fixed now; not fitted). E_max = 0.5 k delta^2 = 2RT = 4.955 kJ/mol.
  harmonic f = 0.5 k d^2;  Huber f = 0.5 k d^2 if |d| <= delta else k delta (|d| - delta/2);
  saturating f = E_max (1 - exp(-k d^2 / (2 E_max)));  flat-bottom f = 0.5 k max(0, |d| - delta)^2.

**Gates (all must pass before any trajectory; written to GATES.json):**
1. lambda = 0 reproduces AMBER_FIXED energy and forces (< 1e-6).
2. V3_HARMONIC (new expression) reproduces M4 MECHLIB_V3 energy and forces (< 1e-6): checks the expression rewrite.
3. lambda = 1 per term: for 5 random bonds per term and shape, OpenMM single-bond energy equals the independent numpy f(d) - 0.5 k (q - q_A)^2 (relative < 1e-6), with d, q from single-bond probe forces.
4. Finite-difference forces of groups 1-11 agree with OpenMM forces (relative < 1e-3, h = 1e-5 nm, 6 atoms).
5. Serialization round trip preserves energies (< 1e-6).
6. CUDA context and a 2,000-step benchmark per arm; CPU fallback forbidden.

**Simulation.** M4 protocol and code (run_lineage imported read-only): same equilibration, 4 fs + HMR, Langevin 298 K, NPT. One new seed per protein (2026113001), velocities shared across arms. Production 20 ns per lineage (2 chunks of 10 ns); 2 workers (one per protein), arms in fixed order. Output ~/pbm_md_shape only.

**Read-outs (descriptive; single seed):** finite energies and C-alpha RMSD; mean and SD of the 11 corrected terms (per arm vs V3_HARMONIC and AMBER); 3J MSE with the M4 Karplus relation and residue sets (discard first 20%).
**Follow-up rule (fixed now).** A shape is "worth a confirmatory study" only if (a) it is stable in both proteins and (b) its 3J MSE is lower than V3_HARMONIC's in both proteins by more than the M4 paired seed-to-seed SD of that protein. Any follow-up uses new proteins and new seeds, because GB3 and ubiquitin are the M4 referee's systems and are spent for shape selection once this screen is read.

**Amendment v0.1 (30 Nov 2026, after the gates and before any trajectory).** V3_SATURATING failed gate 6 in both proteins (NaN within 2,000 CUDA steps after minimisation): because the correction replaces AMBER's harmonic term entirely, a saturating shape bounds the whole covalent potential of each corrected bond and angle at E_max = 2RT, so covalent geometry is not held. It is excluded, not repaired, and reported as a negative result. The remaining arms (AMBER_FIXED, V3_HARMONIC, V3_HUBER, V3_FLATBOTTOM) passed every gate; trajectories run for these only. Also fixed: GATES.json writing (numpy booleans).
