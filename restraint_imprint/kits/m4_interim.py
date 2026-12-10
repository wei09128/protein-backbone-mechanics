"""M4 descriptive interim (DECISIONS 16 Nov: seeds 1-4, first 50 ns of every arm). DECIDES NOTHING.
No M4 setting, stopping rule or analysis may change because of it; the frozen scorer is not touched (imported read-only for
its constants). Same mapping, Karplus relation and 20% discard as the scorer, applied to chunks 000-004 only.
Usage: ~/miniconda3/envs/pbm_md_gpu/bin/python -I m4_interim.py"""
import csv, importlib.util, json, math, sys, time
from pathlib import Path
import numpy as np, mdtraj as md
KIT = Path('/mnt/c/Wei/PBM/PBM_MD_M4_v1'); OUT = Path.home() / 'pbm_md_m4'; NMR = Path('/mnt/c/Wei/PBM')
sp = importlib.util.spec_from_file_location('m4s', KIT / 'pbm_md_m4_score.py'); S = importlib.util.module_from_spec(sp); sp.loader.exec_module(S)
lock = json.loads((OUT / 'M4_LOCK.json').read_text())
if list(lock['arms']) != list(S.ARMS): sys.exit('v3 arm not locked')
seeds = lock['seeds'][:4]; N_INT = 5   # chunks 000-004 = 50 ns
res_out = {'role': 'DESCRIPTIVE INTERIM, decides nothing; outcome categories deliberately not computed',
           'seeds': seeds, 'chunks': N_INT, 'lock_sha256': S.sha256(OUT / 'M4_LOCK.json'),
           'scorer_sha256_at_lock': lock['scorer_sha256'], 'time': time.strftime('%Y-%m-%dT%H:%M:%S'), 'lineages': {}, 'paired': {}}
for case, (fn, expected) in S.CASES.items():
    top = md.load_pdb(str(OUT / 'build' / case / 'protein.pdb')); phi_idx, _ = md.compute_phi(top)
    mapping = {top.topology.atom(int(q[2])).residue.resSeq: i for i, q in enumerate(phi_idx)}
    rows = [r for r in csv.DictReader(open(NMR / fn, newline=''), delimiter='\t') if r['primary_non_gly'] == 'YES']
    assert len(rows) == expected
    sel = [mapping[int(r['residue_number'])] for r in rows]; obs = np.array([float(r['J_HN_Halpha_Hz']) for r in rows])
    for arm in S.ARMS:
        for seed in seeds:
            d = OUT / 'runs' / case / arm / f'seed_{seed}'; files = [d / f'prod_{c:03d}.dcd' for c in range(N_INT)]
            if not all(f.exists() for f in files): sys.exit(f'not yet at 50 ns: {d}')
            tr = md.load([str(f) for f in files], top=top); phi = md.compute_dihedrals(tr, phi_idx)[:, sel]
            c = np.cos(phi - np.pi / 3); J = 6.7 * c * c - 1.3 * c + 1.5; t0 = int(0.2 * tr.n_frames)
            mse = float(((J[t0:].mean(0) - obs) ** 2).mean())
            res_out['lineages'][f'{case}|{arm}|{seed}'] = dict(frames=tr.n_frames, mse_drop20=mse)
            print(f'{case} {arm} {seed}: frames {tr.n_frames}, MSE {mse:.4f} Hz²', flush=True)
    for A, B in S.CONTRASTS:
        dd = [res_out['lineages'][f'{case}|{A}|{s}']['mse_drop20'] - res_out['lineages'][f'{case}|{B}|{s}']['mse_drop20'] for s in seeds]
        mu, sd = float(np.mean(dd)), float(np.std(dd, ddof=1)); half = S.T95[len(dd) - 1] * sd / math.sqrt(len(dd))
        res_out['paired'][f'{case}|{A}-{B}'] = dict(deltas=dd, mean=mu, sd=sd, t_interval_descriptive=[mu - half, mu + half])
(OUT / 'M4_INTERIM_SEEDS1-4_50ns.json').write_text(json.dumps(res_out, indent=1))
print('\nPaired MSE differences (A - B; positive = B closer to experiment). Descriptive only, 4 seeds, 50 ns:')
for k, v in res_out['paired'].items():
    print(f"  {k}: mean {v['mean']:+.4f}  sd {v['sd']:.4f}  [{v['t_interval_descriptive'][0]:+.4f}, {v['t_interval_descriptive'][1]:+.4f}]")
