# R2.2 external cohorts: design (FROZEN 01 Dec 2026 after Wei's approval and the step-0 probes; see LOG)
Review item TC-R2.2 (Reviewer 2: apply additive and joint models to cryo-EM, NMR, amyloid and AlphaFold structures). Step TC-S15. Rule 11: no code depends on an external service until one call to it has been shown (step 0).

## Question each cohort answers
The three cohorts are not independent physics. Each carries its own geometric prior, and that is what makes them informative:
| Cohort | Geometry prior | What a result would mean |
|---|---|---|
| Cryo-EM, resolution <= 2.5 A | refinement restraints (mostly Phenix with CDL); weaker data term than X-ray at the same nominal resolution | how much of the X-ray coupling survives when the restraint library carries more of the geometry |
| AlphaFold DB, residues with pLDDT > 90 | learned from PDB geometry, then relaxed with an Amber force field | whether a learned model reproduces the protein coupling or the force field's |
| Solution NMR (model 1 of each ensemble) | force field and restraint protocol (e.g. XPLOR-NIH/CNS); little direct information on valence angles | a near-control: coupling here should resemble the force field used, not the X-ray atlas |
| Amyloid (cryo-EM/ssNMR fibrils) | as above | counts only: alanine residues in the α/PPII corner windows are expected to be too few; report support, no contrast |

## Analyses (identical to the atlas; nothing refitted)
1. Frozen additive and joint Fourier models (D008 and the additive npz; code/original/PBM_FIGURE1_UNIFIED_v1) applied to every residue: equal-PDB mean MSE difference with PDB-bootstrap interval (2,000).
2. Matched alanine contrasts and residuals against the ff14SB vacuum model (D012) with the same windows, support rule (>= 50 residues and >= 20 entries per corner) and bootstrap; regions failing support are reported as unsupported, not dropped silently.
3. The same atlas-side quality filters where the field exists (chain breaks, occupancy); B-factor filter replaced by pLDDT for AFDB; none for NMR.

## Selection (to be confirmed by the step-0 probe; nothing below is typed into code before then)
- Cryo-EM: RCSB entries, method electron microscopy, resolution <= 2.5 A, protein polymer; one chain per entry; redundancy reduced at 30% sequence identity with MMseqs2 as in the atlas; entries overlapping the X-ray atlas at >= 30% identity listed and reported both ways.
- AFDB: the human proteome (Wei, 01 Dec), fixed before any τ is computed; residues with pLDDT > 90; one model per UniProt entry.
- NMR: RCSB entries, method solution NMR, protein, model 1; redundancy reduction as for cryo-EM.
- Amyloid: RCSB full-text 'amyloid fibril' (4,887 entries, 01 Dec) proved too broad; selection = deposited classification (_struct_keywords.pdbx_keywords) containing FIBRIL or AMYLOID (primary), plus method EM or solid-state NMR (sensitivity); fixed before refined counts. Contrasts only if every corner passes support.

## Gate (written before any τ is computed)
- Per cohort: entries retrieved = entries parsed + entries dropped (reasons listed); per corner window, alanine residues and entries; PASS for contrasts if every corner of a region has >= 50 residues from >= 20 entries.
- Each external list is a DATA row (EXTERNAL) with source, query, retrieval date and member count (L23); the AFDB proteome and any annotation list are loaded from files, never typed (L01).
- Analysis choices enumerated now: cohort (3 with contrasts + amyloid counts), resolution cut for cryo-EM (<= 2.5 A primary; <= 3.0 A sensitivity), pLDDT cut (> 90 primary; > 70 sensitivity), NMR model (model 1 primary; all models averaged per entry sensitivity).

## Step 0 for Wei (before any code): one probe per service, output pasted into the chat
Endpoints and query syntax will be written against the probe responses, not from memory. The first command block will be supplied in the chat after Wei approves this design.

## Decisions (Wei, 01 Dec 2026)
1. Scope approved: cryo-EM, AFDB, NMR with contrasts; amyloid checked for support.
2. AFDB proteome: human.
3. A cohort (or region) failing support gets no analysis or table; one sentence in the SI external-cohort section and in the letter (R2.2) states that it was not analysed and why (threshold given). Not in main Methods. The sentence is written only after the support check has run.

## Probe results and frozen selection (01 Dec 2026)
- RCSB search: exptl.method, entity_poly.rcsb_entity_polymer_type, rcsb_entry_info.resolution_combined (less_or_equal) and group_by sequence_identity (30) all valid.
- Cryo-EM <= 2.5 A: 3,080 protein entries; 3,323 sequence groups + 121 ungrouped entities. Solution NMR: 13,126 entries; 6,939 groups + 257 ungrouped.
- AFDB: API live (AF-P69905-F1); human proteome UP000005640_9606_HUMAN_v6.tar, 5,177,506,304 bytes.
- Unit = one representative entity per group (ungrouped entities are their own units); AFDB unit = UniProt entry (all fragments of one protein = one unit).
- Support = every corner >= 50 residues and >= 20 units; contrasts only for passing regions.
