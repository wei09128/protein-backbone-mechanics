"""TC-S15a: matched beta contrast for the amyloid fibril cohort, protein as the unit of independence.
Fixed 01 Dec 2026 before any amyloid tau was examined:
 1. Residues: amyloid_beta_windows_tau.csv (PRIMARY fibril entries, beta corner windows, phi/psi/tau).
 2. Protein of each residue: amyloid_chain_protein.csv (UniProt accession, else exact sequence).
 3. Within an entry, stacked copies of the same residue number are averaged (observed and predicted tau).
 4. Within a protein, entries are averaged with equal weight; proteins are weighted equally in each corner.
 5. Support: every corner >= 50 dedup residues and >= 20 distinct proteins; otherwise no contrast is reported.
 6. Model: ff14SB vacuum minimized grid (D012) by bilinear interpolation, as for the X-ray atlas.
 7. Interval: 2,000 bootstrap resamples of proteins (one resample shared by the four corners), percentile 95%.
Usage: python -I r22_amyloid_beta_contrast.py TAU_CSV PROTEIN_CSV NODES_CSV OUT_JSON
"""
import json, sys, numpy as np, pandas as pd
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from matched_residues import grid_predictor

CORN = [(10, 10, +1), (10, -10, -1), (-10, 10, -1), (-10, -10, +1)]
tau_csv, prot_csv, nodes_csv, out_json = sys.argv[1:5]
t = pd.read_csv(tau_csv, dtype={'pdb_id': str, 'chain': str, 'seq': str})
p = pd.read_csv(prot_csv, dtype=str)
n_in = len(t)
t = t.merge(p, on=['pdb_id', 'chain'], how='left')
unmapped = int(t.protein.isna().sum())
t = t[t.protein.notna()].copy()
pred = grid_predictor(nodes_csv)
t['pred'] = [pred('beta', int(a), int(b), np.array([x]), np.array([y]))[0] for a, b, x, y in zip(t.offset_phi, t.offset_psi, t.phi, t.psi)]
# 3. stacked copies -> one value per (entry, residue number)
r = t.groupby(['offset_phi', 'offset_psi', 'protein', 'pdb_id', 'seq'], as_index=False)[['tau', 'pred']].mean()
# 4. entries equal within protein
e = r.groupby(['offset_phi', 'offset_psi', 'protein', 'pdb_id'], as_index=False)[['tau', 'pred']].mean()
q = e.groupby(['offset_phi', 'offset_psi', 'protein'], as_index=False)[['tau', 'pred']].mean()
support = r.groupby(['offset_phi', 'offset_psi']).agg(dedup_residues=('seq', 'size'), entries=('pdb_id', 'nunique'),
                                                     proteins=('protein', 'nunique')).reset_index()
passed = bool(((support.dedup_residues >= 50) & (support.proteins >= 20)).all())
res = dict(rows_in=n_in, rows_unmapped_dropped=unmapped, support=support.to_dict('records'), support_pass=passed,
           rule='every corner >= 50 dedup residues and >= 20 distinct proteins')
if passed:
    prots = np.array(sorted(q.protein.unique())); ix = {k: i for i, k in enumerate(prots)}
    def contrast(w):
        out = {'obs': 0.0, 'mod': 0.0}
        for a, b, s in CORN:
            h = q[(q.offset_phi == a) & (q.offset_psi == b)]; ww = w[h.protein.map(ix).values]
            for k, c in (('obs', 'tau'), ('mod', 'pred')):
                out[k] += s * (ww * h[c].values).sum() / ww.sum() / 4
        return out
    c0 = contrast(np.ones(len(prots)))
    rng = np.random.default_rng(20261201); bs = []
    for _ in range(2000):
        bs.append(contrast(np.bincount(rng.integers(0, len(prots), len(prots)), minlength=len(prots)).astype(float)))
    resid = np.array([b['obs'] - b['mod'] for b in bs])
    res.update(protein_contrast=c0['obs'], model_contrast=c0['mod'], residual=c0['obs'] - c0['mod'],
               residual_ci95=np.percentile(resid, [2.5, 97.5]).tolist(), n_proteins=len(prots), bootstrap='2000 protein resamples, percentile')
json.dump(res, open(out_json, 'w'), indent=1, default=float)
print(json.dumps(res, indent=1, default=float))
