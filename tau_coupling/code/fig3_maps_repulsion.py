"""Figure 3 (revision): submitted Fig 2 and the maps figure merged (Wei, 11 Dec).
A-C tau maps (protein alanine, ff14SB vacuum minimized, difference); D-F contrast maps and agreement; G repulsion sensitivity
(submitted Fig 2D). Submitted Fig 2A-B duplicate Fig 1; 2C equals the 'corner centres' bars of Fig 4F.
Inputs (tracks/TC/results): ala_atlas_maps.npz (D033), fullmap_ff14sb_vac.csv, repulsion_contrasts.csv (from
TAU_REPULSION_RETURN_MANIFEST.json of the October package). Output: paper/figures/Figure3_maps_repulsion.png/.pdf + source CSV."""
import pathlib, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.gridspec import GridSpec
T = pathlib.Path(__file__).resolve().parent.parent; R = T / 'results'; O = T / 'paper/figures'
plt.rcParams.update({'font.size': 12.5, 'axes.titlesize': 13, 'axes.labelsize': 12.5, 'xtick.labelsize': 12, 'ytick.labelsize': 12,
                     'legend.fontsize': 12, 'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42})
z = np.load(R / 'ala_atlas_maps.npz'); P, CP, SE, S = z['P'], z['CP'], z['SE'], z['S']
G = np.arange(-175, 180, 10); ix = {g: i for i, g in enumerate(G)}
md = pd.read_csv(R / 'fullmap_ff14sb_vac.csv'); M = np.full((36, 36), np.nan)
for r in md.itertuples(): M[ix[int(r.psi)], ix[int(r.phi)]] = r.tau
Mm = np.where(S, M, np.nan); off = np.nanmean(Mm) - np.nanmean(np.where(np.isfinite(Mm), P, np.nan))
def contrast(A):
    C = np.full_like(A, np.nan)
    for i in range(36):
        for j in range(36):
            ip, im, jp, jm = (i+1) % 36, (i-1) % 36, (j+1) % 36, (j-1) % 36
            v = [A[ip, jp], A[im, jp], A[ip, jm], A[im, jm]]
            if np.all(np.isfinite(v)): C[i, j] = (v[0]-v[1]-v[2]+v[3])/4
    return C
CM = contrast(Mm); sig = np.abs(CP) > 2*SE; ext = [-180, 180, -180, 180]
fig = plt.figure(figsize=(15.5, 8.4)); gs = GridSpec(2, 12, figure=fig, hspace=0.42, wspace=1.9)
axA, axB, axC = (fig.add_subplot(gs[0, k:k+4]) for k in (0, 4, 8))
axD, axE, axF, axG = (fig.add_subplot(gs[1, k:k+3]) for k in (0, 3, 6, 9))
def frame(a, title):
    a.set_title(title, loc='left', fontweight='bold'); a.set_xlabel('φ (°)'); a.set_ylabel('ψ (°)')
    a.set_xticks([-180, 0, 180]); a.set_yticks([-180, 0, 180]); a.set_facecolor('#f2f2f2'); a.set_aspect('equal')
def mapim(a, A, **k): return a.imshow(A, origin='lower', extent=ext, interpolation='nearest', **k)
lo, hi = np.nanpercentile(np.r_[P[S], (Mm-off)[np.isfinite(Mm)]], [1, 99])
mapim(axA, P, cmap='viridis', vmin=lo, vmax=hi); frame(axA, 'A  Protein alanine τ')
im = mapim(axB, Mm-off, cmap='viridis', vmin=lo, vmax=hi); frame(axB, 'B  Peptide τ (ff14SB, vacuum)')
fig.colorbar(im, ax=[axA, axB], shrink=0.8, pad=0.02).set_label('τ (°)')
im = mapim(axC, Mm-off-P, cmap='RdBu_r', norm=TwoSlopeNorm(0, -3, 3)); frame(axC, 'C  Peptide − protein')
fig.colorbar(im, ax=axC, shrink=0.8, pad=0.03).set_label('Δτ (°)')
L = np.nanpercentile(np.abs(np.r_[CP[np.isfinite(CP)], CM[np.isfinite(CM)]]), 98); nrm = TwoSlopeNorm(0, -L, L)
mapim(axD, np.where(~sig & np.isfinite(CP), 1.0, np.nan), cmap='Greys', vmin=0, vmax=4)
mapim(axD, np.where(sig, CP, np.nan), cmap='RdBu_r', norm=nrm); frame(axD, 'D  Protein contrast')
im = mapim(axE, np.where(np.isfinite(CP), CM, np.nan), cmap='RdBu_r', norm=nrm); frame(axE, 'E  Peptide contrast')
for a in (axD, axE):
    a.set_xlim(-180, 0); a.set_ylim(-90, 180); a.set_xticks([-180, -90, 0]); a.set_yticks([-90, 0, 90, 180])
    for nm, (p, s) in dict(α=(-60, -40), β=(-120, 130), PPII=(-75, 145)).items():
        a.plot(p, s, 'o', mfc='none', mec='k', ms=10, mew=1.3)
        a.annotate(nm, (p, s), xytext=(7, -14) if nm == 'α' else (-8, 9) if nm == 'β' else (6, 7), textcoords='offset points', fontsize=12)
fig.colorbar(im, ax=[axD, axE], shrink=0.8, pad=0.02).ax.set_title('C (°)', fontsize=12, pad=8)
ok = np.isfinite(CP) & np.isfinite(CM); oks = ok & sig
axF.axhline(0, c='#999', lw=0.8); axF.axvline(0, c='#999', lw=0.8)
axF.errorbar(CP[ok & ~sig], CM[ok & ~sig], xerr=2*SE[ok & ~sig], fmt='o', ms=4, c='#bbb', elinewidth=0.6, label='|C| ≤ 2 SE')
axF.errorbar(CP[oks], CM[oks], xerr=2*SE[oks], fmt='o', ms=5, c='#0072B2', elinewidth=0.8, label='|C| > 2 SE')
lim = max(np.nanmax(np.abs(CP[ok])), np.nanmax(np.abs(CM[ok]))) * 1.1; axF.plot([-lim, lim], [-lim, lim], c='#999', lw=0.8, ls='--')
r_all = np.corrcoef(CP[ok], CM[ok])[0, 1]; r_sig = np.corrcoef(CP[oks], CM[oks])[0, 1]; agree = np.mean(np.sign(CP[oks]) == np.sign(CM[oks]))
axF.set_title('F  Contrast agreement', loc='left', fontweight='bold'); axF.set_xlabel('Protein C (°)'); axF.set_ylabel('Peptide C (°)')
axF.legend(frameon=False, loc='upper left', fontsize=11, handletextpad=0.2, borderaxespad=0.1)
rp = pd.read_csv(R / 'repulsion_contrasts.csv'); rp = rp[rp.removed_pct <= 75]
for reg, lab, c in (('alpha', 'α', '#0072B2'), ('beta', 'β', '#D55E00'), ('ppii', 'PPII', '#009E73')):
    q = rp[rp.region == reg].sort_values('removed_pct'); axG.plot(q.removed_pct, q.contrast_deg, 'o-', c=c, ms=6)
    axG.annotate(lab, (q.removed_pct.iloc[-1], q.contrast_deg.iloc[-1]), xytext=(6, 0), textcoords='offset points', va='center', color=c, fontsize=12)
axG.axhline(0, c='k', lw=0.8); axG.set_xlim(-5, 92); axG.set_xticks([0, 25, 50, 75])
axG.set_title('G  Weakened repulsion', loc='left', fontweight='bold'); axG.set_xlabel('Repulsion removed (%)'); axG.set_ylabel('Peptide C (°)')
for e in ('png', 'pdf'): fig.savefig(O / f'Figure3_maps_repulsion.{e}', dpi=240, bbox_inches='tight')
rp.to_csv(O / 'Figure3G_source_data.csv', index=False)
print(dict(offset=round(off, 3), rmse=round(float(np.sqrt(np.nanmean((Mm-off-P)**2))), 3), r_all=round(r_all, 2), n=int(ok.sum()), r_sig=round(r_sig, 2), n_sig=int(oks.sum()), sign_agree=round(agree, 2)))
