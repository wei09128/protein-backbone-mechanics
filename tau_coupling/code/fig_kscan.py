import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
s = pd.read_csv('out/kscan_summary.csv'); r = pd.read_csv('out/kscan_raw.csv')
col = dict(alpha='#0072B2', beta='#D55E00', ppii='#009E73'); lab = dict(alpha='α', beta='β', ppii='PPII')
fig, ax = plt.subplots(1, 3, figsize=(13, 3.9), constrained_layout=True)
for reg in col:
    g = s[(s.env=='vacuum')&(s.region==reg)]
    ax[0].loglog(g.k, g.max_abs_torsion_offset, 'o-', c=col[reg], lw=2, ms=7, label=lab[reg])
    ax[1].semilogx(g.k, g.C_naive, 'o-', c=col[reg], lw=2, ms=7, label=lab[reg])
    ax[1].axhline(g[g.k==1e5].C_naive.iloc[0], c=col[reg], lw=0.8, ls=':')
rr = r[r.env=='vacuum']
for reg in col:
    q = rr[rr.region==reg]
    ax[2].semilogx(q.k*np.exp(np.random.default_rng(0).normal(0,0.05,len(q))), q.tau_k-q.tau_stiff_at_ach, 'o', c=col[reg], ms=6, alpha=0.8, label=lab[reg])
ax[2].axhspan(-0.002, 0.002, color='#ddd', zorder=0)
ax[0].set(xlabel='Restraint k (kJ mol⁻¹)', ylabel='Max |achieved − target| torsion (°)')
ax[1].set(xlabel='Restraint k (kJ mol⁻¹)', ylabel='Contrast at reached torsions (°)')
ax[2].set(xlabel='Restraint k (kJ mol⁻¹)', ylabel='τ(k) − constrained τ at reached φ,ψ (°)', ylim=(-0.006, 0.006))
for a, t in zip(ax, ['A  Soft restraints miss their targets', 'B  …which alone moves the naive contrast', 'C  τ at the reached torsions is k-invariant']):
    a.set_title(t, loc='left', fontweight='bold', fontsize=11)
    for sp in ('top','right'): a.spines[sp].set_visible(False)
ax[0].legend(frameon=False)
fig.savefig('fig/FigS_kscan.png', dpi=160)
