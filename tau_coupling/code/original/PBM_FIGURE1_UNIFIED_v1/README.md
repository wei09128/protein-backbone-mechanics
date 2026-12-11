# Figure 1 unified atlas rerun v1

Unzip this package into /mnt/c/Wei/PBM. In conda amber, run bash PBM_FIGURE1_UNIFIED_v1/run_figure1.sh from /mnt/c/Wei/PBM. Requires numpy, pandas, sklearn, matplotlib. Creates a fresh output and RETURN_TO_CHAT.zip.

This package reuses the exact audited atlas hash, existing 60/20/20 PDB partition, 100000-row training sample seed20261006, and validation-selected additive k12 / joint k6 ridge alpha10. It refits the two models on training rows only. A hard reproduction gate requires every held-out PDB MSE to agree within 1e-5 deg² with the saved sensitivity return. Failure stops plotting and writes SUMMARY.json. No new model selection or new split.

Panels C,D,G,H are regenerated together; E reproduces held-out scores and conditional PDB bootstrap; F plots the saved validation harmonic grid. C uses training-bin residue means; density contours and the shared map support mask also use training rows. Maps use ten-degree bins with >=50 residues and >=20 PDBs. C is residue-weighted within bins, while inference averages per-PDB quantities. This distinction is explicit. No support-based test selection changes the overall held-out endpoint.

G region boxes are disjoint exploratory diagnostics and are listed in SUMMARY.json, not a test of a previously registered wall boundary. H groups GLY, PRO, ILE/VAL, OTHER (includes THR). Both plot supported average absolute model difference and all-row held-out equal-PDB gain. Signed differences and conditional PDB bootstrap intervals are exported. Different groups contain different PDB subsets and conformational distributions: comparisons do not isolate residue causality. Sparse amplitude groups with <20 PDBs get no estimate. I/J are not executed in this package.

Evidence source: RETURN_TO_CHAT(1).zip sensitivity run. Saved gain .10605072015378307 deg², 95% conditional PDB bootstrap [.09906493087887956,.1136640152182903], MSE3.276728244259713 versus3.1706775241059306. Fourier benchmark, not GAM replication. Previously inspected test set, not fresh confirmation; PDB-disjoint, not homology-disjoint. Bootstrap excludes model-training uncertainty. Joint-minus-additive is a prediction difference, not a uniquely identified physical interaction.

Validation here: syntax and independent Fourier periodicity/interaction self-test; diagnostic region boundary and assignment checks. Full atlas execution awaits WSL source CSV; no panels C/D/G/H have been fabricated. Original atlas and prior evidence are unchanged.
