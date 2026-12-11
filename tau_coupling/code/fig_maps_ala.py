import sys, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
model = sys.argv[1]
label = {'ff14sb_vac':'ff14SB, vacuum','ff14sb_gbn2':'ff14SB, GBn2'}.get(model, model)
z = np.load('out/ala_atlas_maps.npz'); P, CP, SE, S = z['P'], z['CP'], z['SE'], z['S']
G = np.arange(-175, 180, 10); ix = {g:i for i,g in enumerate(G)}
md = pd.read_csv(f'out/fullmap_{model}.csv'); M = np.full((36,36), np.nan)
for r in md.itertuples(): M[ix[int(r.psi)], ix[int(r.phi)]] = r.tau
Mm = np.where(S, M, np.nan); off = np.nanmean(Mm) - np.nanmean(np.where(np.isfinite(Mm), P, np.nan))
def contrast(A):
    C = np.full_like(A, np.nan)
    for i in range(36):
        for j in range(36):
            ip, im, jp, jm = (i+1)%36, (i-1)%36, (j+1)%36, (j-1)%36
            v = [A[ip,jp], A[im,jp], A[ip,jm], A[im,jm]]
            if np.all(np.isfinite(v)): C[i,j] = (v[0]-v[1]-v[2]+v[3])/4
    return C
CM = contrast(Mm); sig = np.abs(CP) > 2*SE
ext = [-180,180,-180,180]
fig, ax = plt.subplots(2, 3, figsize=(13.5, 8.6), constrained_layout=True)
def show(a, A, title, cmap, norm=None, vmin=None, vmax=None, cl=''):
    im = a.imshow(A, origin='lower', extent=ext, cmap=cmap, norm=norm, vmin=vmin, vmax=vmax, interpolation='nearest')
    a.set_title(title, loc='left', fontweight='bold', fontsize=11); a.set_xlabel('φ (°)'); a.set_ylabel('ψ (°)')
    a.set_xticks([-180,-90,0,90,180]); a.set_yticks([-180,-90,0,90,180]); a.set_facecolor('#f2f2f2')
    for s in ('top','right'): a.spines[s].set_visible(False)
    cb = fig.colorbar(im, ax=a, shrink=0.85); cb.set_label(cl); return im
lo, hi = np.nanpercentile(np.r_[P[S], (Mm-off)[np.isfinite(Mm)]], [1, 99])
show(ax[0,0], P, 'A  Protein alanine, mean τ', 'viridis', vmin=lo, vmax=hi, cl='τ (°)')
show(ax[0,1], Mm-off, f'B  {label}, minimized τ', 'viridis', vmin=lo, vmax=hi, cl=f'τ (°), offset {off:+.2f}° removed')
show(ax[0,2], Mm-off-P, 'C  Model − protein', 'RdBu_r', norm=TwoSlopeNorm(0, -3, 3), cl='Δτ (°)')
L = np.nanpercentile(np.abs(np.r_[CP[np.isfinite(CP)], CM[np.isfinite(CM)]]), 98)
CPs = np.where(sig, CP, np.nan); CPn = np.where(~sig & np.isfinite(CP), 1.0, np.nan)
ax[1,0].imshow(CPn, origin='lower', extent=ext, cmap='Greys', vmin=0, vmax=4, interpolation='nearest')
im = ax[1,0].imshow(CPs, origin='lower', extent=ext, cmap='RdBu_r', norm=TwoSlopeNorm(0, -L, L), interpolation='nearest')
ax[1,0].set_title('D  Protein alanine contrast (|C| > 2 SE)', loc='left', fontweight='bold', fontsize=11)
ax[1,0].set_facecolor('#f2f2f2'); ax[1,0].set_xlabel('φ (°)'); ax[1,0].set_ylabel('ψ (°)'); ax[1,0].set_xticks([-180,-90,0,90,180]); ax[1,0].set_yticks([-180,-90,0,90,180])
for s in ('top','right'): ax[1,0].spines[s].set_visible(False)
fig.colorbar(im, ax=ax[1,0], shrink=0.85).set_label('C (°) ≈ Δ²∂²τ/∂φ∂ψ; grey: |C| ≤ 2 SE')
show(ax[1,1], np.where(np.isfinite(CP), CM, np.nan), 'E  Model contrast, same centres', 'RdBu_r', norm=TwoSlopeNorm(0, -L, L), cl='C (°)')
for a in (ax[1,0], ax[1,1]):
    for nm,(p,s) in dict(α=(-60,-40), β=(-120,130), PPII=(-75,145)).items():
        a.plot(p, s, 'o', mfc='none', mec='k', ms=9, mew=1.2); a.annotate(nm, (p, s), xytext=(6,6), textcoords='offset points', fontsize=9)
ok = np.isfinite(CP) & np.isfinite(CM); oks = ok & sig
ax[1,2].axhline(0, c='#999', lw=0.8); ax[1,2].axvline(0, c='#999', lw=0.8)
ax[1,2].errorbar(CP[ok & ~sig], CM[ok & ~sig], xerr=2*SE[ok & ~sig], fmt='o', ms=4, c='#bbb', elinewidth=0.6, label='|C| ≤ 2 SE')
ax[1,2].errorbar(CP[oks], CM[oks], xerr=2*SE[oks], fmt='o', ms=5, c='#0072B2', elinewidth=0.8, label='|C| > 2 SE')
lim = max(np.nanmax(np.abs(CP[ok])), np.nanmax(np.abs(CM[ok])))*1.1; ax[1,2].plot([-lim, lim], [-lim, lim], c='#999', lw=0.8, ls='--')
r_all = np.corrcoef(CP[ok], CM[ok])[0,1]; r_sig = np.corrcoef(CP[oks], CM[oks])[0,1]; agree = np.mean(np.sign(CP[oks]) == np.sign(CM[oks]))
ax[1,2].set_title('F  Contrast agreement', loc='left', fontweight='bold', fontsize=11); ax[1,2].set_xlabel('Protein alanine C (°)'); ax[1,2].set_ylabel('Model C (°)')
ax[1,2].text(0.03, 0.97, f'all: r = {r_all:.2f} (n = {ok.sum()})\n|C|>2SE: r = {r_sig:.2f}, sign agrees {100*agree:.0f}% (n = {oks.sum()})', transform=ax[1,2].transAxes, va='top', fontsize=9)
ax[1,2].legend(frameon=False, loc='lower right', fontsize=9)
for s in ('top','right'): ax[1,2].spines[s].set_visible(False)
fig.savefig(f'fig/draft_maps_ALA_{model}.png', dpi=160)
pd.DataFrame([dict(model=model, offset=off, shape_rmse=float(np.sqrt(np.nanmean((Mm-off-P)**2))), r_all=r_all, n_all=int(ok.sum()), r_sig=r_sig, n_sig=int(oks.sum()), sign_agree_sig=agree)]).to_csv(f'out/mapstats_ALA_{model}.csv', index=False)
print(model, dict(offset=round(off,3), shape_rmse=round(float(np.sqrt(np.nanmean((Mm-off-P)**2))),3), r_all=round(r_all,2), n=int(ok.sum()), r_sig=round(r_sig,2), n_sig=int(oks.sum()), sign_agree=round(agree,2)))
