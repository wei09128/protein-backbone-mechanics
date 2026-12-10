# Decisions (consolidated; frozen entries are also in LEDGER.md)

## Names
- v2 = "deposit-average library" (MechLib v2, training targets sha ef7b86b3): the average of deposited geometry, imprint included.
- v3 = "de-imprinted library" (sha 8404d010): deposits corrected for measured refinement transmission in Ca-C-N, O-C-N, Ca-C-O; other terms = v2.
- In the manuscript "MechLib" = v2 until the referees report.

## Referee hierarchy and naming rule (16 Nov, before any library was scored on water QM or MD)
1. Confirmatory water QM (molecule B ACE-X-Ala-NME; spec v1.0 + amendment QC5) - primary.
2. MD/NMR M4 (8 seeds x 100 ns; A2) - independent solution referee.
3. Atomic-resolution deposits (spec 82f68380) - crystal referee.
4. COD - additional, underpowered, descriptive only (DEC1, DEC3).
Deposit fit (B30, home advantage) is diagnostic only.
v3 replaces v2 as MechLib (for the angles concerned) only if the primary referee supports v3 and no other confirmatory referee contradicts it (DEC7). Mixed or inconclusive: no winner forced; report environment dependence if crystals and isolated peptide disagree.

## Numbered decisions
- DEC1 (16 Nov): COD referee only; never trains, selects or calibrates.
- DEC2 (16 Nov): superseded by DEC4.
- DEC3 (16 Nov): COD underpowered -> descriptive only; no region promoted to a claim.
- DEC4 (17 Nov, Wei): no library learns from QM or COD; v4-lite not built.
- DEC5 (17 Nov): reserve split for the next study: group RESERVED iff int(SHA-256(sequence_group),16) mod 10 in {0,1,2} (2,515/8,284 groups); never used to fit or tune.
- DEC6 (17 Nov): atomic referee on v2 and v3 only; roadmap = environment-resolved geometry.
- DEC7 (17 Nov, Wei): MD contradicts v3 iff MSE(v3) - MSE(v2) > 0 in BOTH proteins with both 95% paired-seed intervals excluding 0 (frozen scorer); MD says nothing about O-C-N. Outcome 30 Nov: not met.
- MD3 (19 Nov): full 8 seeds kept (no 4-seed stop).
- QC5 (19 Nov): QM method amendment (ORCA/CPCM/wB97X-D3) after the ddX gradient failure; old water calculations diagnostic only.
- SHP1 (30 Nov): saturating shape excluded at gate 6; SHP4 (1 Dec): Huber replication registered (exploratory).
