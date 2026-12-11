import sys, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
model = sys.argv[1] if len(sys.argv) > 1 else 'ff14sb_vac'
label = {'ff14sb_vac':'ff14SB, vacuum','ff14sb_gbn2':'ff14SB, GBn2','ff19sb_vac':'ff19SB, vacuum',
         'ff19sb_gbn2':'ff19SB, GBn2','c36m_vac':'CHARMM36, vacuum','c36m_gbn2':'CHARMM36, GBn2'}.get(model, model)
mp = pd.read_csv('/home/claude/p3pkg/source_data/x/RETURN_TO_CHAT(20261007-182254)/maps.csv')
md = pd.read_csv(f'out/fullmap_{model}.csv')
G = np.arange(-175, 180, 10); ix = {g:i for i,g in enumerate(G)}
def grid(df, col, mask=None):
    A = np.full((36,36), np.nan)
    for r in df.itertuples():
        v = getattr(r, col)
        if mask is not None and not mask(r): continue
        A[ix[int(round(r.psi))], ix[int(round(r.phi))]] = v
    return A
P = grid(mp, 'mean_tau', lambda r: r.supported)
M = grid(md, 'tau')
S = ~np.isnan(P); Mm = np.where(S, M, np.nan)
off = np.nanmean(Mm) - np.nanmean(P)
def contrast(A):
    C = np.full_like(A, np.nan)
    for i in range(36):
        for j in range(36):
            ip, im, jp, jm = (i+1)%36, (i-1)%36, (j+1)%36, (j-1)%36
            v = [A[ip,jp], A[im,jp], A[ip,jm], A[im,jm]]   # [psi,phi] index: (psi+,phi+),(psi-,phi+),(psi+,phi-),(psi-,phi-)
            if np.all(np.isfinite(v)): C[i,j] = (v[0]-v[1]-v[2]+v[3])/4
    return C
CP = contrast(P); CM = contrast(np.where(S, M, np.nan))   # model contrast on the same supported stencil
ext = [-180,180,-180,180]
fig, ax = plt.subplots(2, 3, figsize=(13.5, 8.6), constrained_layout=True)
def show(a, A, title, cmap, norm=None, vmin=None, vmax=None, cl=''):
    im = a.imshow(A, origin='lower', extent=ext, cmap=cmap, norm=norm, vmin=vmin, vmax=vmax, interpolation='nearest')
    a.set_title(title, loc='left', fontweight='bold', fontsize=11); a.set_xlabel('φ (°)'); a.set_ylabel('ψ (°)')
    a.set_xticks([-180,-90,0,90,180]); a.set_yticks([-180,-90,0,90,180]); a.set_facecolor('#f2f2f2')
    for s in ('top','right'): a.spines[s].set_visible(False)
    cb = fig.colorbar(im, ax=a, shrink=0.85); cb.set_label(cl)
lo, hi = np.nanpercentile(np.r_[P[S], Mm[S]-off], [1, 99])
show(ax[0,0], P, 'A  Protein atlas, mean τ', 'viridis', vmin=lo, vmax=hi, cl='τ (°)')
show(ax[0,1], Mm-off, f'B  {label}, minimized τ', 'viridis', vmin=lo, vmax=hi, cl=f'τ (°), offset {off:+.2f}° removed')
show(ax[0,2], Mm-off-P, 'C  Model − protein (shape)', 'RdBu_r', norm=TwoSlopeNorm(0, -3, 3), cl='Δτ (°)')
L = np.nanpercentile(np.abs(np.r_[CP[np.isfinite(CP)], CM[np.isfinite(CM)]]), 98)
show(ax[1,0], CP, 'D  Protein contrast map', 'RdBu_r', norm=TwoSlopeNorm(0, -L, L), cl='C (°)  ≈ Δ²∂²τ/∂φ∂ψ')
show(ax[1,1], CM, f'E  Model contrast map', 'RdBu_r', norm=TwoSlopeNorm(0, -L, L), cl='C (°)')
for a in (ax[1,0], ax[1,1]):
    for nm,(p,s) in dict(α=(-60,-40), β=(-120,130), PPII=(-75,145)).items():
        a.plot(p, s, 'o', mfc='none', mec='k', ms=9, mew=1.2); a.annotate(nm, (p, s), xytext=(6,6), textcoords='offset points', fontsize=9)
ok = np.isfinite(CP) & np.isfinite(CM)
ax[1,2].axhline(0, c='#999', lw=0.8); ax[1,2].axvline(0, c='#999', lw=0.8)
ax[1,2].scatter(CP[ok], CM[ok], s=10, c='#0072B2', alpha=0.6, edgecolors='none')
r = np.corrcoef(CP[ok], CM[ok])[0,1]
ax[1,2].set_title('F  Contrast agreement across the map', loc='left', fontweight='bold', fontsize=11)
ax[1,2].set_xlabel('Protein C (°)'); ax[1,2].set_ylabel('Model C (°)')
ax[1,2].text(0.03, 0.95, f'Pearson r = {r:.2f}, n = {ok.sum()} centres', transform=ax[1,2].transAxes, va='top')
for s in ('top','right'): ax[1,2].spines[s].set_visible(False)
fig.savefig(f'fig/draft_maps_{model}.png', dpi=160)
pd.DataFrame(dict(model=[model], offset=[off], r_contrast=[r], n=[int(ok.sum()),],
     rmse_shape=[np.sqrt(np.nanmean((Mm-off-P)**2))])).to_csv(f'out/mapstats_{model}.csv', index=False)
print(model, 'offset', round(off,3), 'contrast r', round(r,3), 'n', ok.sum(), 'shape RMSE', round(np.sqrt(np.nanmean((Mm-off-P)**2)),3))
