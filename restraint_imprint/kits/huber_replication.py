"""EXPLORATORY Huber-vs-harmonic paired replication (shape screen amendment v0.2, 01 Dec 2026). Decides nothing in the
current paper. Rule fixed before any replication frame: run because the engagement diagnostic showed Huber's force deficit
> 1% (bond terms 4-10%, angles 0.5-1.6%). Same systems as the screen (gates passed), 4 NEW seeds, 20 ns each, paired
velocities (harmonic drawn first, Huber reuses them). Read-out: paired dMSE = MSE(harmonic) - MSE(Huber) per protein,
mean and 95% t interval (df 3). 'Reproducible Huber benefit' only if BOTH proteins have mean > 0 and BOTH intervals
exclude 0 (the M4 SUPPORTED rule); otherwise 'not reproduced'. GB3/UBQ remain exploratory systems for shape choice.
Usage: run --case M2-GB3|M2-UBQ  (pbm_md_gpu env)  |  analyse  (pbm_m2e_verify env)  |  status"""
import importlib.util, json, math, sys, time
from pathlib import Path
PBM = Path('/mnt/c/Wei/PBM'); OUT = Path.home() / 'pbm_md_shape'; M4OUT = Path.home() / 'pbm_md_m4'
SEEDS = [2026120101, 2026120102, 2026120103, 2026120104]; ARMS = ('V3_HARMONIC', 'V3_HUBER'); PROD_NS = 20.0
CASES = ('M2-GB3', 'M2-UBQ')


def load(p, name):
    s = importlib.util.spec_from_file_location(name, p); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m


def run(case):
    import openmm, openmm.app as app, openmm.unit as unit
    g = json.loads((OUT / 'GATES.json').read_text())
    if not all(g['results'][case][a]['PASS'] for a in ARMS): sys.exit('STOP: gates')
    M = load(PBM / 'PBM_MD_M4_v1' / 'pbm_md_m4.py', 'm4')
    lock = json.loads((M4OUT / 'M4_LOCK.json').read_text()); lock = {**lock, 'production_ns': PROD_NS, 'arms': list(ARMS), 'seeds': SEEDS}
    plat, props = openmm.Platform.getPlatformByName('CUDA'), {'Precision': 'mixed'}
    for seed in SEEDS:
        for arm in ARMS:
            pr = M.run_lineage(OUT, lock, case, arm, seed, plat, props, openmm, app, unit)
            print(time.strftime('%H:%M'), case, arm, seed, pr['stage'], flush=True)


def status():
    for c in CASES:
        for s in SEEDS:
            for a in ARMS:
                p = OUT / 'runs' / c / a / f'seed_{s}' / 'PROGRESS.json'
                print(c, a, s, json.loads(p.read_text()).get('stage') if p.exists() else 'not started')


def analyse():
    import csv, numpy as np, mdtraj as md
    S = load(PBM / 'PBM_MD_M4_v1' / 'pbm_md_m4_score.py', 'sc'); res = {}
    for case, (fn, expected) in S.CASES.items():
        top = md.load_pdb(str(OUT / 'build' / case / 'protein.pdb')); phi_idx, _ = md.compute_phi(top)
        mp = {top.topology.atom(int(q[2])).residue.resSeq: i for i, q in enumerate(phi_idx)}
        rows = [r for r in csv.DictReader(open(PBM / fn, newline=''), delimiter='\t') if r['primary_non_gly'] == 'YES']
        sel = [mp[int(r['residue_number'])] for r in rows]; obs = np.array([float(r['J_HN_Halpha_Hz']) for r in rows]); mse = {}
        for a in ARMS:
            for s in SEEDS:
                fs = sorted((OUT / 'runs' / case / a / f'seed_{s}').glob('prod_*.dcd'))
                tr = md.load([str(f) for f in fs], top=top); c = np.cos(md.compute_dihedrals(tr, phi_idx)[:, sel] - np.pi / 3)
                J = 6.7 * c * c - 1.3 * c + 1.5; t0 = int(0.2 * tr.n_frames); mse[(a, s)] = float(((J[t0:].mean(0) - obs) ** 2).mean())
        d = [mse[('V3_HARMONIC', s)] - mse[('V3_HUBER', s)] for s in SEEDS]; mu, sd = float(np.mean(d)), float(np.std(d, ddof=1))
        half = S.T95[len(d) - 1] * sd / math.sqrt(len(d))
        res[case] = dict(deltas=d, mean=mu, sd=sd, ci95=[mu - half, mu + half], mse={f'{a}|{s}': v for (a, s), v in mse.items()})
        print(f'{case}: harmonic - Huber dMSE per seed {[round(x, 3) for x in d]}; mean {mu:+.3f} [{mu - half:+.3f}, {mu + half:+.3f}] Hz2')
    ok = all(res[c]['mean'] > 0 and res[c]['ci95'][0] > 0 for c in CASES)
    res['verdict'] = 'reproducible Huber benefit (exploratory; needs new proteins)' if ok else 'not reproduced'
    (OUT / 'HUBER_REPLICATION.json').write_text(json.dumps(res, indent=1)); print('VERDICT:', res['verdict'])


if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'run': run(sys.argv[3] if len(sys.argv) > 3 else sys.argv[2])
    elif cmd == 'status': status()
    else: analyse()
