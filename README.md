# Protein Backbone Mechanics

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.8+](https://img.shields.io/badge/python-3.8+-blue.svg)](https://www.python.org/downloads/)
[![Data: 1.7M residues](https://img.shields.io/badge/data-1.7M%20residues-green.svg)](#dataset)

**A complete framework for understanding and correcting protein and DNA backbone geometry, from first-principles mechanics to a practical, cross-force-field correction library.**

Wei Chen, Xiaohong Lu
Louisiana State University Health Sciences Center, Shreveport

---

## Overview

This repository contains the data, code, and geometry library for a series of papers that reinterprets protein backbone geometry as a mechanical system and delivers MechLib, a practical, conformation-dependent correction library for molecular mechanics force fields, extended to DNA.

| Paper | Title | Status | Main point |
|---|---|---|---|
| **τ coupling** (formerly Papers I and III) | A sampling-matched test of whether local peptide mechanics explains protein backbone bond-angle coupling | PROTEINS, in revision | Asks whether an isolated-peptide model reproduces how τ (N–Cα–C) changes with φ and ψ in proteins, comparing like with like at matched φ/ψ |
| **II** | Systematic bond-angle deformation across conformational space | paused | τ varies 8.4° peak-to-peak across the Ramachandran plane; deformation depends on conformation and residue |
| **MechLib** (formerly Paper IV) | MechLib: a conformation-dependent geometry library for protein and nucleic acid backbones | paused | Drop-in correction library for AMBER/OPLS-AA/M/CHARMM36, extended to the DNA backbone |
| **Restraint imprint** | The restraint imprint: how crystallographic refinement shapes deposited protein geometry | submitted to Nature Communications | Refinement writes library geometry into deposited coordinates; correcting for it restores conformation dependence that flat dictionaries removed, and its strength differs between protein crystals and an isolated peptide in water |

Earlier names: Paper I was merged into the τ-coupling paper, and files named `paper3_*` or `PaperIII` were renamed `tau_coupling_*` on 10 Dec 2026 (list in `RENAMES_20261210.md`). Files for Papers I, II and IV keep their names.

**The central deliverable is MechLib** — a conformation-dependent geometry correction library that replaces the fixed backbone bond-length and bond-angle equilibria used in AMBER, CHARMM, and OPLS with values derived directly from experimental structures, for both protein and DNA backbones.

---

## Quick Start

### Installation

```bash
git clone https://github.com/wei09128/protein-backbone-mechanics.git
cd protein-backbone-mechanics/library
pip install -r requirements.txt   # numpy only, for using the library itself
```

### Basic Usage

```python
from backbone_geometry_library import GeometryLibrary

lib = GeometryLibrary()

# Look up geometry for alanine in alpha-helix
geom = lib.get(phi=-63, psi=-43, residue='ALA')
print(f"tau = {geom['tau']:.1f} deg")
print(f"N-Ca bond = {geom['bond_NCA']:.3f} Ang")
```

### DNA Backbone Geometry

```python
from backbone_geometry_library import DNAGeometryLibrary

dna = DNAGeometryLibrary()
geom = dna.get(base='DA', bi_bii='BI', pucker_class='C2-endo')
# Returns corrected bond lengths/angles for this (base, BI/BII, pucker)
# combination, or None if unpopulated -- no pooled fallback for DNA.
```

### Command-Line Query

```bash
python backbone_geometry_library.py --phi -63 --psi -43 --residue GLY --compare
python backbone_geometry_library.py --phi -120 --psi 130 --all_residues
```

### OpenMM Force-Field Integration

```python
from openmm.app import PDBFile, ForceField
from backbone_geometry_library import apply_corrections

pdb = PDBFile('protein.pdb')
ff = ForceField('amber14-all.xml', 'amber14/tip3pfb.xml')
system = ff.createSystem(pdb.topology)

system = apply_corrections(system, pdb.topology, pdb.positions,
                            force_field='amber')  # or 'charmm' or 'opls'
```

Note: `apply_corrections()` computes phi/psi and looks up each residue's
correction **once, from the structure passed in** — the resulting target
geometry is fixed for the rest of that simulation, not re-queried every
timestep as the structure evolves.

---

## Repository Structure

```
protein-backbone-mechanics/
├── README.md
├── features_lj_v3_FINAL_CLEAN.csv     # Raw per-residue feature table (protein), 1,698,562 rows
│
├── library/                           # The MechLib deliverable (Paper IV)
│   ├── constants_library.json         # Main library: 5,303 (residue, phi, psi) cells x 21 classes
│   ├── constants_chi1.json            # chi1-dependent Cbeta angle corrections (2,987 entries)
│   ├── MechLib_protein_library.csv    # Flat, human-readable version of constants_library.json
│   ├── MechLib_protein_chi1_library.csv
│   ├── MechLib_DNA_library.csv        # DNA sugar-phosphate backbone corrections (74 entries)
│   ├── backbone_geometry_library.py   # GeometryLibrary, DNAGeometryLibrary, apply_corrections()
│   ├── apply_library_corrections.py   # Thin re-export shim (see module docstring)
│   ├── validate_mechlib_package.py    # Automated package validation suite (see below)
│   ├── requirements.txt               # numpy (only dependency to USE the library)
│   ├── requirements-dev.txt           # + pandas, for running validate_mechlib_package.py
│   └── README.md                      # Full library API documentation
│
├── manuscript/
│   ├── paper1_rdm_v3_clear.docx
│   ├── paper2_gd_v3_clear.docx
│   ├── tau_coupling/                 # current manuscript; earlier_versions/ (Oct 2026, JCIM v3)
│   ├── paper4_v3_JCIM_MAIN.docx
│   └── paper4_v3_JCIM_SI.docx
│
├── figures_and_supplementary_material/
│   ├── paper1_figure1.png ... paper1_figure7.png, paper1_table_S1_stiffness_comparison.csv
│   ├── paper2_TOC_graphic.png, paper2_figure1.png ... paper2_figure5.png,
│   │   paper2_figure_s3_sidechain_scatter.png, paper2_table_s1.csv, paper2_s2.csv,
│   │   paper2_table_s4_relaxing.xlsx, paper2_log.txt
│   ├── tau_coupling/                 # figures, source-data package; earlier_versions/
│   └── paper4_TOC.png, paper4_figure1_protein_amber_mechlib.png ... paper4_figure9_resolution_check.png
│
├── tau_coupling/                     # τ-coupling revision: code, results, SI tables, umbrella windows
│
├── restraint_imprint/                # restraint-imprint paper (Nature Communications); see its README
│
└── scripts/                           # Analysis pipeline, prefixed by paper (paper1_*, paper2_*,
                                        # tau_coupling_*, paper4_*) plus shared utilities (geom_utils.py,
                                        # molcore.py, nerf_builder.py, pdb_loader.py,
                                        # features_collector.py, download_pdbs.py, etc.).
                                        # See scripts/ for the complete, current listing --
                                        # this section intentionally isn't duplicated here to
                                        # avoid drifting out of sync with it again.
```

.github/workflows/validate-mechlib.yml runs `library/validate_mechlib_package.py`
automatically on every push or pull request touching `library/`.

---

## Key Results

Verified directly against `library/` and the current manuscripts (Table S2 in Paper IV's Supporting Information):

| Comparison | Result | Detail | n |
|---|---|---|---|
| Protein vs. AMBER ff14SB | **38.7%** phantom strain reduction | 95% CI [38.1%, 39.3%] | 1,698,562 residues |
| Protein, temporally blind holdout (2020-2026 structures) | **39.7%** | cf. 37.8% in-sample | 428,750 residues |
| Protein vs. OPLS-AA/M | ≈ same as AMBER | 10 of 11 bonded terms numerically identical | 1,698,562 residues |
| Protein vs. CHARMM36 CMAP | r = -0.25, p < 0.001 | independent geometric vs. energetic correction | 740 bins |
| DNA vs. AMBER parm10 (median, overall) | **85.4%** | 95% CI [84.9%, 85.9%] | 157,562 nucleotides |
| DNA, BI / BII backbone state | 85.4% / 85.8% | both states after chain-connectivity fix | 118,254 / 20,508 nt |
| DNA delta-chi coupling (C1'-O4'-C4' angle) | eta-squared = 0.073 | vs. 0.026 for a geometrically unrelated control angle | 150,022 nt |

The temporally blind result is the strongest single piece of evidence here: a correction
library built only from structures deposited before 2020 performs, if anything, slightly
*better* on structures deposited after 2020 than on its own training data — the pattern
expected of a real, generalizable geometric regularity rather than overfitting.

---

## Paper Summaries

### Paper I — The Ramachandran Plot as a Mechanical Force Field (merged into τ coupling)
Reinterprets the Ramachandran plot in explicitly mechanical terms: local (phi,psi) conformations
represent dynamic equilibria among steric, electrostatic, and hydrogen-bonding forces, with two
orthogonal steric discontinuities at phi ~ -60 deg and psi ~ -40 deg.

### Paper II — Systematic Bond-Angle Deformation Across Conformational Space
Shows backbone bond angles are not fixed: tau (N-Ca-C) varies 8.4 deg peak-to-peak across the
Ramachandran plane, deforming systematically with conformation and residue identity.

### τ coupling (formerly Papers I and III)
Asks whether local peptide physics explains how backbone bond angles, above all τ (N–Cα–C), couple to φ and ψ in
proteins. Isolated-peptide models are compared with protein structures at matched φ/ψ sampling, so that differences
cannot come from where in the Ramachandran plane each set happens to sample. Earlier versions (the GAM coupling
analysis and the Ramachandran-mechanics paper) are kept under `manuscript/tau_coupling/earlier_versions/`.
Analyses added for the PROTEINS revision (umbrella MD at 300 K, ten peptide models, cryo-EM/NMR/AlphaFold cohorts,
SI tables and raw umbrella windows) are in `tau_coupling/` (see its README).

### Restraint imprint
Measures how much of a restraint library crystallographic refinement writes into deposited coordinates, finds the
library switch in the archive, removes the imprint by calculation and tests the result against referees that no
candidate library could have shaped. All code, frozen specifications, the evidence ledger and results are in
`restraint_imprint/` (see its README).

### Paper IV — MechLib
Builds, validates, and delivers the correction library itself: consistent phantom-strain
reduction across four independently verified force fields, a temporally blind holdout test
ruling out overfitting, and extension of the entire framework to the DNA sugar-phosphate
backbone, including a formally quantified delta-chi coupling.

---

## Dataset

Backbone geometry extracted from crystal structures via the PISCES server (sequence
identity and resolution filters as described in each paper's Methods), yielding
**1,698,562** quality-filtered protein residues. The raw per-residue feature table,
`features_lj_v3_FINAL_CLEAN.csv`, is included at the repository root.

DNA backbone geometry was extracted analogously from a non-redundant DNA structure set;
see Paper IV Methods 2.6 for the full curation pipeline.

---

## Validating the Library

```bash
cd library
pip install -r requirements-dev.txt
python validate_mechlib_package.py
```

This runs the full automated check (schema coverage, chi1 bin-size resolution, CSV/JSON/README
count consistency, correct removal of the AMBER-native frcmod path, `apply_corrections()`
observable coverage, shim delegation, CLI presence, the phi/psi truthy-zero edge case, and DNA
library wiring). A GitHub Actions workflow runs this automatically on every push or pull request
touching `library/`.

---

## Citation

If you use MechLib or any part of this work, please cite the relevant paper(s) in this series
(Papers I-IV, Chen & Lu). Full citation details will be added once each paper's DOI is assigned;
see `manuscript/` for the current preprint/submission text of each.

---

## License

MIT License. See [LICENSE](LICENSE) for details.

The geometry library (`constants_library.json`, `constants_chi1.json`, `MechLib_DNA_library.csv`)
is released under CC-BY-4.0 for maximum reuse.

---

## Contact

**Wei Chen** and **Xiaohong Lu** — Louisiana State University Health Sciences Center, Shreveport

Issues and pull requests welcome.
