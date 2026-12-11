"""Steric-coupling test (LOG 2026-12-03 FROZEN): does the four-corner contrast of local contact distance
track the tau contrast, in the minimized ff14SB peptide and in protein alanine?
Inputs: results/fullmap_ff14sb_vac.csv (D030), results/local_contacts_ff14sb_vac.csv (D032), results/ala_atlas_maps.npz (D033).
Output: results/steric_coupling_centres.csv; summary printed.
Grid convention as ala_maps.py: rows = psi, columns = phi, 10-deg bins centred at -175..175."""
import numpy as np, pandas as pd, os
from scipy.stats import spearmanr
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results')
G = np.arange(-175, 180, 10); ix = {g: i for i, g in enumerate(G)}
z = np.load(os.path.join(R, 'ala_atlas_maps.npz')); P, CP, SE, S = z['P'], z['CP'], z['SE'], z['S']

def grid(df, col):
    A = np.full((36, 36), np.nan)
    for r in df.itertuples():
        A[ix[int(r.psi)], ix[int(r.phi)]] = getattr(r, col)
    return np.where(S, A, np.nan)

def contrast(A):
    C = np.full_like(A, np.nan)
    for i in range(36):
        for j in range(36):
            ip, im, jp, jm = (i + 1) % 36, (i - 1) % 36, (j + 1) % 36, (j - 1) % 36
            v = [A[ip, jp], A[im, jp], A[ip, jm], A[im, jm]]
            if np.all(np.isfinite(v)):
                C[i, j] = (v[0] - v[1] - v[2] + v[3]) / 4
    return C

fm = pd.read_csv(os.path.join(R, 'fullmap_ff14sb_vac.csv'))
lc = pd.read_csv(os.path.join(R, 'local_contacts_ff14sb_vac.csv'))
CM = contrast(grid(fm, 'tau'))
CD = {'closest': contrast(grid(lc, 'local_min_dist')), 'O_N': contrast(grid(lc, 'dist_O_im1__N_ip1'))}
cen = np.isfinite(CP) & np.isfinite(CM)
assert cen.sum() == 75, cen.sum()
ii, jj = np.where(cen)
df = pd.DataFrame(dict(phi=G[jj], psi=G[ii], C_protein=CP[ii, jj], SE_protein=SE[ii, jj], C_model=CM[ii, jj],
                       Cd_closest=CD['closest'][ii, jj], Cd_O_N=CD['O_N'][ii, jj]))
df['sig'] = np.abs(df.C_protein) > 2 * df.SE_protein
df['resid'] = df.C_protein - df.C_model
# PPII significant-negative cluster as described in TC-P07: phi ~ -75, psi 140-150 region; take significant negative centres with phi in [-95,-55], psi in [115,175]
df['ppii_neg'] = df.sig & (df.C_protein < 0) & df.phi.between(-95, -55) & df.psi.between(115, 175)
df.to_csv(os.path.join(R, 'steric_coupling_centres.csv'), index=False)

def rho(x, y):
    r, p = spearmanr(x, y); return f'rho = {r:+.3f}, p = {p:.2g}, n = {len(x)}'
print('centres', len(df), '| significant', int(df.sig.sum()), '| PPII significant-negative', int(df.ppii_neg.sum()))
print('check: rho(C_protein, C_model) all', rho(df.C_protein, df.C_model), '(D034 Pearson r = 0.499)')
for m in ('closest', 'O_N'):
    c = df[f'Cd_{m}']
    print(f'\n== metric {m}')
    print('T1 model  : ', rho(df.C_model, c))
    print('T2 protein: ', rho(df.C_protein, c), '| significant only:', rho(df.C_protein[df.sig], c[df.sig]))
    print('T3 resid  : ', rho(df.resid, c))
    print('   C_d at PPII-neg centres: median {:+.4f} A | other centres median {:+.4f} A, IQR [{:+.4f}, {:+.4f}]'.format(
        c[df.ppii_neg].median(), c[~df.ppii_neg].median(), *np.percentile(c[~df.ppii_neg], [25, 75])))
print('\nPPII significant-negative centres:')
print(df[df.ppii_neg].round(4).to_string(index=False))
