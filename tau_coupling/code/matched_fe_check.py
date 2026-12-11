"""Composition check for the matched contrast: two-way fixed effects on PDB-corner means,
y_ij = a_i (PDB) + b_j (corner) + e; contrast = sum sign_j b_j / 4. Only within-PDB differences across corners
identify b, so a structure-level offset (refinement library, resolution, crystal) cannot enter the contrast.
PDB bootstrap (B = 2000, seed 20261130)."""
import sys, numpy as np, pandas as pd
from scipy.sparse import csr_matrix, hstack
from scipy.sparse.linalg import lsqr
CORN=[(10,10,1),(10,-10,-1),(-10,10,-1),(-10,-10,1)]
def fe(g, y):
    g=g.copy(); g['j']=[ [k for k,(p,s,_) in enumerate(CORN) if p==a and s==b][0] for a,b in zip(g.offset_phi,g.offset_psi)]
    ids,inv=np.unique(g.pdb_id,return_inverse=True); n=len(g)
    A=csr_matrix((np.ones(n),(np.arange(n),inv)),shape=(n,len(ids)))
    J=np.zeros((n,3)); 
    for k in range(1,4): J[:,k-1]=(g.j.values==k)
    X=hstack([A,csr_matrix(J)]).tocsr(); w=np.sqrt(g.wt.values) if 'wt' in g else None
    yy=g[y].values
    if w is not None: X=csr_matrix(X.multiply(w[:,None])); yy=yy*w
    sol=lsqr(X,yy,atol=1e-12,btol=1e-12)[0]; b=np.r_[0,sol[-3:]]
    return sum(sg*b[k] for k,(_,_,sg) in enumerate(CORN))/4
model=sys.argv[1] if len(sys.argv)>1 else 'ff14sb_vac'
d=pd.read_csv(f'results/matched_{model}_pdbmeans.csv'); d['res']=d.observed_tau_deg-d.predicted_tau_deg
rng=np.random.default_rng(20261130); B=int(sys.argv[2]) if len(sys.argv)>2 else 2000
for reg,g in d.groupby('region'):
    multi=g.groupby('pdb_id').apply(lambda h: h[['offset_phi','offset_psi']].drop_duplicates().shape[0]).pipe(lambda s:(s>=2).sum())
    est={y:fe(g,y) for y in ('observed_tau_deg','predicted_tau_deg','res')}
    ids=g.pdb_id.unique(); bs=[]
    grp={k:v for k,v in g.groupby('pdb_id')}
    for b in range(B):
        pick=rng.choice(ids,len(ids)); cnt=pd.Series(pick).value_counts()
        h=pd.concat([grp[i] for i in cnt.index]); h['wt']=h.pdb_id.map(cnt).values
        bs.append(fe(h,'res'))
    print(f"{model} {reg}: PDBs {len(ids)}, in >=2 corners {multi}; FE protein {est['observed_tau_deg']:+.4f} model {est['predicted_tau_deg']:+.4f} residual {est['res']:+.4f} [{np.percentile(bs,2.5):+.4f}, {np.percentile(bs,97.5):+.4f}]")
