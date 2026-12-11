"""R1.3b: restraint force-constant invariance. For k in 1e2..1e5 minimize at the 12 corner targets;
record achieved torsions and tau; re-evaluate the stiff (k=1e5) constrained minimum AT the achieved torsions."""
import sys, json, numpy as np, pandas as pd; sys.path.insert(0,'/home/claude/rev/scripts')
from pepcore import *
CENT = dict(alpha=(-60,-40), beta=(-120,130), ppii=(-75,145))
KS = [1e2, 3e2, 1e3, 1e4, 1e5]
rows=[]
for env in ['vacuum','gbn2']:
    M = Minimizer(env)
    for reg,(p0,s0) in CENT.items():
        for dp in (10,-10):
            for ds in (10,-10):
                st = np.load(f'{X}/positions/{reg}_{dp}_{ds}_grid_2_2.npy')
                tp, ts = p0+dp, s0+ds
                for k in KS:
                    r = M.run(st, tp, ts, k=k, ramp=())
                    s = M.run(r['pos'], r['phi'], r['psi'], k=1e5, ramp=())   # constrained min at achieved angles
                    rows.append(dict(env=env, region=reg, dphi=dp, dpsi=ds, k=k, target_phi=tp, target_psi=ts,
                        ach_phi=r['phi'], ach_psi=r['psi'], off_phi=wrap(r['phi']-tp), off_psi=wrap(r['psi']-ts),
                        tau_k=r['tau'], tau_stiff_at_ach=s['tau'], frms=r['frms'], frms_stiff=s['frms']))
d = pd.DataFrame(rows); d.to_csv('out/kscan_raw.csv', index=False)
d['dtau_vs_stiff_at_ach'] = d.tau_k - d.tau_stiff_at_ach
# naive contrast (tau_k at whatever angles were reached) and corrected (stiff tau at targets)
def C(g, col):
    t = {(r.dphi, r.dpsi): r[col] for _, r in g.iterrows()}
    return (t[(10,10)] - t[(10,-10)] - t[(-10,10)] + t[(-10,-10)])/4
out=[]
for (env,reg,k), g in d.groupby(['env','region','k']):
    out.append(dict(env=env, region=reg, k=k, C_naive=C(g,'tau_k'),
        max_abs_torsion_offset=np.abs(g[['off_phi','off_psi']]).values.max(),
        max_abs_dtau_vs_stiff_at_achieved=np.abs(g.dtau_vs_stiff_at_ach).max(), max_frms=g.frms.max()))
o = pd.DataFrame(out); o.to_csv('out/kscan_summary.csv', index=False)
pd.set_option('display.width',200); print(o.round(5).to_string(index=False))
