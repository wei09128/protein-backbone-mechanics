import sys, json, numpy as np; sys.path.insert(0,'/home/claude/rev/scripts')
from pepcore import *
m = json.load(open(f'{X}/MANIFEST.json'))
nodes = m['nodes']
key = lambda n: f"{n['region']}_{n['offset_phi']}_{n['offset_psi']}_{n['kind']}_{n['i']}_{n['j']}"
M = Minimizer('vacuum')
rows=[]
# test 1: start from a *different* node's archived structure (center node of same window), all 492
import collections
for n in nodes[::4]:
    c = f"{n['region']}_{n['offset_phi']}_{n['offset_psi']}_grid_2_2"
    st = np.load(f'{X}/positions/{c}.npy')
    r = M.run(st, n['target_phi'], n['target_psi'])
    rows.append((r['tau']-n['tau_deg'], r['frms'], r['err']))
a = np.array(rows)
print('n', len(a), 'max|dtau|', np.abs(a[:,0]).max(), 'median|dtau|', np.median(np.abs(a[:,0])), 'max frms', a[:,1].max(), 'max err', a[:,2].max(), 'n frms>0.01', (a[:,1]>0.01).sum())
