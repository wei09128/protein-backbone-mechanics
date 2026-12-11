"""Alanine-only atlas map (equal-PDB bin means, PDB bootstrap SE) and contrast map; compare with model full maps."""
import sys, numpy as np, pandas as pd
a = pd.read_csv('data/atlas_prepared.csv.gz'); a = a[a.resname == 'ALA']
G = np.arange(-175, 180, 10); ix = {g: i for i, g in enumerate(G)}
a['i'] = ((np.floor(a.psi/10)*10+5).round().astype(int)).map(ix); a['j'] = ((np.floor(a.phi/10)*10+5).round().astype(int)).map(ix)
pm = a.groupby(['i','j','pdb_id']).tau.mean().reset_index()           # per-PDB bin means
cnt = a.groupby(['i','j']).agg(n=('tau','size'), k=('pdb_id','nunique')).reset_index()
sup = cnt[(cnt.n >= 50) & (cnt.k >= 20)]; S = np.zeros((36,36), bool); S[sup.i, sup.j] = True
pm = pm[S[pm.i, pm.j]]
ids = np.array(sorted(pm.pdb_id.unique())); pos = {p: n for n, p in enumerate(ids)}; pm['p'] = pm.pdb_id.map(pos)
def emap(w):
    A = np.full((36,36), np.nan)
    ww = w[pm.p.values]; num = np.zeros((36,36)); den = np.zeros((36,36))
    np.add.at(num, (pm.i.values, pm.j.values), ww*pm.tau.values); np.add.at(den, (pm.i.values, pm.j.values), ww)
    with np.errstate(invalid='ignore', divide='ignore'): A = num/den
    A[~S] = np.nan; return A
def contrast(A):
    C = np.full_like(A, np.nan)
    for i in range(36):
        for j in range(36):
            ip, im, jp, jm = (i+1)%36, (i-1)%36, (j+1)%36, (j-1)%36
            v = [A[ip,jp], A[im,jp], A[ip,jm], A[im,jm]]
            if np.all(np.isfinite(v)): C[i,j] = (v[0]-v[1]-v[2]+v[3])/4
    return C
P = emap(np.ones(len(ids))); CP = contrast(P)
rng = np.random.default_rng(20261130); Bs = []
for b in range(300):
    Bs.append(contrast(emap(np.bincount(rng.integers(0, len(ids), len(ids)), minlength=len(ids)).astype(float))))
Bs = np.array(Bs); SE = np.nanstd(Bs, axis=0)
np.savez('out/ala_atlas_maps.npz', P=P, CP=CP, SE=SE, S=S)
print('supported Ala bins', S.sum(), 'contrast centres', np.isfinite(CP).sum(), 'with |C|>2SE', np.sum(np.abs(CP) > 2*SE))
