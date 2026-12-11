"""Matched-grid nodes (492, identical to archived targets) + full 10-degree map for one model."""
import sys, json, numpy as np, pandas as pd; sys.path.insert(0,'/home/claude/rev/scripts')
from pepcore import *
name = sys.argv[1]; mode = sys.argv[2]   # matched | fullmap
SPEC = {'ff14sb_vac': (None,'vacuum'), 'ff14sb_gbn2': ('ff14sb','gbn2'), 'ff14sb_obc2': ('ff14sb','obc2'),
        'ff19sb_vac': ('ff19sb','vacuum'), 'ff19sb_gbn2': ('ff19sb','gbn2'),
        'c36m_vac': ('c36m','vacuum'), 'c36m_gbn2': ('c36m','gbn2')}
ff, env = SPEC[name]
M = Minimizer(env, ff=ff)
man = json.load(open(f'{X}/MANIFEST.json'))
rows = []
for n in (man['nodes'] if mode=='matched' else []):
    key = f"{n['region']}_{n['offset_phi']}_{n['offset_psi']}_{n['kind']}_{n['i']}_{n['j']}"
    st = np.load(f'{X}/positions/{key}.npy')
    r = M.run(st, n['target_phi'], n['target_psi'])
    rows.append(dict(region=n['region'], offset_phi=n['offset_phi'], offset_psi=n['offset_psi'], kind=n['kind'],
        i=n['i'], j=n['j'], target_phi=n['target_phi'], target_psi=n['target_psi'], tau=r['tau'],
        frms=r['frms'], err=r['err'], E=r['E'], archived_vac_tau=n['tau_deg']))
if mode == 'matched':
    pd.DataFrame(rows).to_csv(f'out/matched_nodes_{name}.csv', index=False)
    print(name, 'matched done', flush=True); sys.exit()
# full map, 10 deg, sweep with continuation + fixed starts; keep lowest-energy passing solution
fixed = [np.load(f'{X}/positions/alpha_10_10_grid_2_2.npy'), np.load(f'{X}/positions/beta_10_10_grid_2_2.npy'),
         np.load(f'{X}/positions/ppii_-10_10_grid_2_2.npy')]
G = np.arange(-175, 180, 10); sol = {}; out = []
mp = pd.read_csv('/home/claude/p3pkg/source_data/x/RETURN_TO_CHAT(20261007-182254)/maps.csv')
sup = {(round(r.phi), round(r.psi)) for r in mp.itertuples() if r.supported}
def near(phi, psi):   # within one bin (incl. diagonals, periodic) of a supported bin
    return any((((phi+dp+180)%360)-180, ((psi+ds+180)%360)-180) in sup for dp in (-10,0,10) for ds in (-10,0,10))
cheap = name == 'ff14sb_vac'
for a, phi in enumerate(G):
    for b, psi in enumerate(G):
        if not near(int(phi), int(psi)): continue
        cont = [sol[x] for x in ((a, b-1), (a-1, b)) if x in sol]
        best = None
        for c in (cont + fixed if cheap else cont):
            r = M.run(c, float(phi), float(psi))
            ok = np.isfinite(r['E']) and r['err'] < 0.05 and r['frms'] <= 0.01
            if ok and (best is None or r['E'] < best['E'] - 1e-6): best = r
        if best is None and not cheap:
            for c in fixed:
                r = M.run(c, float(phi), float(psi))
                ok = np.isfinite(r['E']) and r['err'] < 0.05 and r['frms'] <= 0.01
                if ok and (best is None or r['E'] < best['E'] - 1e-6): best = r
        if best is None:
            out.append(dict(phi=phi, psi=psi, tau=np.nan, E=np.nan, frms=np.nan, err=np.nan)); continue
        sol[(a, b)] = best['pos']
        out.append(dict(phi=phi, psi=psi, tau=best['tau'], E=best['E'], frms=best['frms'], err=best['err']))
pd.DataFrame(out).to_csv(f'out/fullmap_{name}.csv', index=False)
print(name, 'fullmap done; failed nodes:', int(pd.DataFrame(out).tau.isna().sum()), flush=True)
