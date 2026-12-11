# Exploratory repulsion continuation

Extract into /mnt/c/Wei/PBM; run in amber:

```bash
conda activate amber
cd /mnt/c/Wei/PBM
bash PAPER3_TAU_REPULSION_v1/run_repulsion.sh
```

Return `paper3_tau_repulsion_v1_out/TAU_REPULSION_RETURN.zip`. The input defaults to the accepted precision ZIP. Supply input/output as optional first/second shell arguments. New output only.

## Exact perturbation

All ordinary non-exception heavy-atom pairs in this 22-atom ACE–ALA–NME model are selected before minimization. Hydrogen interactions and every exception, including 1–4, remain unchanged. Caps are included; this is not a protein-wide steric test. Particle parameters use arithmetic sigma and geometric epsilon mixing. The added correction is −lambda*A/r^12, A=4*epsilon*sigma^12. All original forces remain unchanged. Lambda is the fraction removed, not retained. Lambda values are 0, 0.1, 0.25, 0.5, 0.75, 1. Attraction, electrostatics, bonds, angles, torsions and target restraints remain present.

OpenMM CustomBondForce here stores selected pair corrections; it adds no chemical bonds to the topology. The force is isolated in group 30; target restraints are group 31. At all 81 fixed input geometries, correction energy and Cartesian forces at lambda=0/0.5/1 are checked against independent NumPy expressions before any minimization. A mismatch stops execution. This runtime audit is necessary because OpenMM is unavailable in the preparation environment.

## Interpretation and checks

Each continuation starts at a refined full-potential endpoint, keeping the same phi/psi targets. Reference minimization uses tolerance 0.005 and maximum 100000 iterations per lambda. Force component RMS must be <=0.01, target error <=1 degree, and all bond lengths in the original broad 0.05–0.20 nm range. Additional exploratory collapse screens require selected pair distances >=0.15 nm, preserved CA chirality sign and at least 10% of the original chirality volume. These are engineering screens, not comprehensive chemical validity criteria.

A failed stage stops that path; all failures are retained. Full removal of a repulsive term while retaining its attractive r^-6 term can make a potential unbounded below. Even a locally converged lambda=1 point is not a claim of stable thermodynamic equilibrium. Partial-removal sensitivity is informative if converged and structurally valid; collapse itself cannot establish the physical mechanism. No positive outcome is assumed.

The three histories at a target now start at nearly identical refined geometries; their agreement checks reproducibility near the sampled minimum, not independent basin discovery. All intermediate coordinates are saved. Corner contrasts require all three histories at all four corners to pass; otherwise they remain missing. Compare against lambda=0 and inspect pair distances, geometry and convergence before interpretation. No quantum n→pi* interaction is directly represented by this perturbation.

Validation here: Python compilation, shell syntax, independent correction-force finite-difference check and translational force balance. Actual OpenMM execution requires PC verification.

API references checked when preparing the code:
https://docs.openmm.org/latest/api-python/generated/openmm.openmm.CustomBondForce.html
https://docs.openmm.org/latest/api-python/generated/openmm.openmm.NonbondedForce.html
