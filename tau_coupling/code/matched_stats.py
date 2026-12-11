"""Equal-PDB corner means -> contrast -> residual; PDB bootstrap (one resample of PDB ids shared by all corners)."""
import numpy as np, pandas as pd
CORN = [(10,10,+1),(10,-10,-1),(-10,10,-1),(-10,-10,+1)]
def contrasts(df, cols=('observed_tau_deg','predicted_tau_deg')):
    out = {}
    for reg, g in df.groupby('region'):
        v = {c: 0.0 for c in cols}
        for p, s, sg in CORN:
            h = g[(g.offset_phi==p)&(g.offset_psi==s)]
            for c in cols: v[c] += sg*h[c].mean()/4
        out[reg] = v
    return out
def bootstrap(df, B=2000, seed=20261130, cols=('observed_tau_deg','predicted_tau_deg')):
    rng = np.random.default_rng(seed)
    ids = np.array(sorted(df.pdb_id.unique())); res = {r: [] for r in df.region.unique()}
    # precompute per (region,corner) arrays indexed by pdb
    pos = {pid:i for i,pid in enumerate(ids)}
    arr = {}
    for (reg,p,s), h in df.groupby(['region','offset_phi','offset_psi']):
        arr[(reg,p,s)] = (h.pdb_id.map(pos).values, (h[cols[0]]-h[cols[1]]).values)
    for b in range(B):
        w = np.bincount(rng.integers(0, len(ids), len(ids)), minlength=len(ids))
        for reg in res:
            c = 0.0
            for p, s, sg in CORN:
                ix, val = arr[(reg,p,s)]; ww = w[ix]
                c += sg*(ww*val).sum()/ww.sum()/4
            res[reg].append(c)
    return {r: np.percentile(v,[2.5,97.5]) for r,v in res.items()}
if __name__ == '__main__':
    d = pd.read_csv('/home/claude/p3pkg/source_data/x/MATCHED_SAMPLING_RETURN/matched_corner_structure_means.csv')
    c = contrasts(d); ci = bootstrap(d)
    for r in c: print(r, 'protein %.4f model %.4f residual %.4f CI %s' % (c[r]['observed_tau_deg'], c[r]['predicted_tau_deg'],
                     c[r]['observed_tau_deg']-c[r]['predicted_tau_deg'], np.round(ci[r],4)))
