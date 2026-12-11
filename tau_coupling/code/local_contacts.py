"""Closest local heavy-atom contact (Table S1 pairs) in the minimized ff14SB vacuum peptide at each 10-deg bin centre."""
import sys, json, numpy as np, pandas as pd; sys.path.insert(0,'/home/claude/rev/scripts')
from pepcore import *
pairs = pd.read_csv('/home/claude/p3pkg/Table_S1_repulsion_pairs.csv'); print(pairs.columns.tolist()[:6])
I = pairs.iloc[:,0].values.astype(int); J = pairs.iloc[:,1].values.astype(int)
names = (pairs.iloc[:,2].astype(str)+'–'+pairs.iloc[:,3].astype(str)).values
M = Minimizer('vacuum')
fixed = [np.load(f'{X}/positions/{k}_grid_2_2.npy') for k in ('alpha_10_10','beta_10_10','ppii_-10_10')]
fm = pd.read_csv('out/fullmap_ff14sb_vac.csv'); fm = fm[fm.tau.notna()]
sol = {}; rows = []
for r in fm.sort_values(['phi','psi']).itertuples():
    cands = [sol[k] for k in ((r.phi, r.psi-10), (r.phi-10, r.psi)) if k in sol] + fixed
    best = None
    for c in cands:
        q = M.run(c, float(r.phi), float(r.psi))
        if q['err'] < 0.05 and q['frms'] <= 0.01 and (best is None or q['E'] < best['E']-1e-6): best = q
    if best is None: continue
    sol[(r.phi, r.psi)] = best['pos']
    d = np.linalg.norm(best['pos'][I]-best['pos'][J], axis=1)*10   # Angstrom
    k = int(np.argmin(d))
    rows.append(dict(phi=r.phi, psi=r.psi, tau=best['tau'], tau_ref=r.tau, local_min_dist=d[k], closest_pair=names[k],
                     dist_O_im1__N_ip1=float(np.linalg.norm(best['pos'][5]-best['pos'][16])*10)))
o = pd.DataFrame(rows); o.to_csv('out/local_contacts_ff14sb_vac.csv', index=False)
print(len(o), 'max |tau - fullmap tau|', (o.tau-o.tau_ref).abs().max()); print(o.closest_pair.value_counts().head(6))
