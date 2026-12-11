import numpy as np, pandas as pd, sys
sys.path.insert(0, '/home/claude/rev/scripts')
from fourier_export import basis
R = "/home/claude/p3pkg/source_data/x/RETURN_TO_CHAT(20261007-182254)"
a = pd.read_csv('data/atlas_prepared.csv.gz')
test = set(pd.read_csv(f'{R}/test_PDB_gain.csv').pdb_id)
t = a[a.pdb_id.isin(test)].copy(); print('test PDBs', t.pdb_id.nunique(), 'residues', len(t))
co = pd.read_csv('out/Table_S_Fourier_coefficients.csv')
for m, K, j in (('additive', 12, False), ('joint', 6, True)):
    c = co[co.model == m].coefficient_deg.values
    B, _ = basis(t.phi.values, t.psi.values, K, j)
    t[m] = c[0] + B @ c[1:]
t['g'] = (t.tau - t.additive)**2 - (t.tau - t.joint)**2
gp = t.groupby('pdb_id').apply(lambda h: ((h.tau-h.additive)**2).mean() - ((h.tau-h.joint)**2).mean())
print('equal-PDB gain', round(gp.mean(), 5), '(published 0.10605)')
# per-bin analysis
t['bphi'] = (np.floor(t.phi/10)*10+5).round(); t['bpsi'] = (np.floor(t.psi/10)*10+5).round()
mp = pd.read_csv(f'{R}/maps.csv'); mp['bphi'] = mp.phi.round(); mp['bpsi'] = mp.psi.round()
a['bphi'] = (np.floor(a.phi/10)*10+5).round(); a['bpsi'] = (np.floor(a.psi/10)*10+5).round()
a['steric_min'] = a[['steric_mindist_phi','steric_mindist_psi']].min(axis=1)
st = a.groupby(['bphi','bpsi']).steric_min.median().rename('steric_min_median')
b = t.groupby(['bphi','bpsi']).agg(gain=('g','mean'), n_test=('g','size')).join(st).reset_index()
b = b.merge(mp[['bphi','bpsi','train_n','supported','mean_tau','difference']], on=['bphi','bpsi'])
b = b[b.supported & (b.n_test >= 30)].copy()
# steepness of the empirical tau map (central differences on the supported grid)
T = mp.pivot(index='bpsi', columns='bphi', values='mean_tau').where(mp.pivot(index='bpsi', columns='bphi', values='supported').astype(bool))
gy, gx = np.gradient(T.values, 10.0)
G = pd.DataFrame(np.hypot(gx, gy), index=T.index, columns=T.columns).stack().rename('grad').reset_index()
b = b.merge(G, on=['bpsi','bphi'], how='left')
b['log_density'] = np.log10(b.train_n); b['abs_jma'] = b.difference.abs()
from scipy.stats import spearmanr
print('bins', len(b))
for v in ['log_density','grad','steric_min_median','abs_jma']:
    ok = b[v].notna(); r, p = spearmanr(b.loc[ok, v], b.loc[ok, 'gain']); print(f'Spearman gain vs {v}: rho={r:.2f} p={p:.1e} n={ok.sum()}')
import numpy.linalg as la
ok = b[['log_density','grad','steric_min_median']].notna().all(1); X = b.loc[ok, ['log_density','grad','steric_min_median']]
Z = (X - X.mean())/X.std(); A = np.column_stack([np.ones(ok.sum()), Z]); w = np.sqrt(b.loc[ok,'n_test'])
coef, *_ = la.lstsq(A*w.values[:,None], b.loc[ok,'gain']*w, rcond=None)
print('weighted std-coefs (intercept, log_density, grad, steric_min):', np.round(coef, 4))
# share of total gain from low-density boundary bins
q = b.log_density.quantile(0.25)
tot = (b.gain*b.n_test).sum(); low = (b.gain*b.n_test)[b.log_density <= q].sum()
print(f'lowest-density quartile of bins holds {100*(b.n_test[b.log_density<=q].sum()/b.n_test.sum()):.1f}% of test residues but {100*low/tot:.1f}% of total gain')
b.to_csv('out/r21_bins.csv', index=False)
