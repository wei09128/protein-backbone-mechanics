import glob, pandas as pd
CORN = [(10,10,1),(10,-10,-1),(-10,10,-1),(-10,-10,1)]
rows=[]
for f in sorted(glob.glob('out/matched_nodes_*.csv')):
    d = pd.read_csv(f); m = f.split('matched_nodes_')[1][:-4]
    g = d[(d.kind=='grid')&(d.i==2)&(d.j==2)]
    for reg, h in g.groupby('region'):
        C = sum(s*h[(h.offset_phi==p)&(h.offset_psi==q)].tau.iloc[0] for p,q,s in CORN)/4
        rows.append(dict(model=m, region=reg, corner_contrast=round(C,4), max_frms=round(d.frms.max(),4), max_err=round(d.err.max(),4)))
print(pd.DataFrame(rows).pivot(index='model', columns='region', values='corner_contrast'))
print(pd.DataFrame(rows).groupby('model')[['max_frms','max_err']].max())
