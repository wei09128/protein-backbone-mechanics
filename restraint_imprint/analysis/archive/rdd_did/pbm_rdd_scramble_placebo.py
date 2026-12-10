#!/usr/bin/env python3
"""Placebo outcome for the PHENIX CDL-switch RDD/DiD.

Recompute the per-structure slope b against SCRAMBLED CDL tables: within each CDL
class, the 36x36 (phi, psi) cells are permuted (one permutation per class, applied
jointly to all terms). A scrambled table keeps CDL's values and class means but
destroys its phi/psi pattern.

Prediction if the jump is imprint of CDL's specific shape:
  real CDL      -> clear jump (RDD, DiD)
  scrambled CDL -> jumps centred on zero
If geometry merely became "better" or noisier after the switch, scrambled tables
would also tend to show jumps.

Reuses headers.tsv from the main run (no PDB re-reading). Read-only otherwise.
"""
import argparse, json, sys
from datetime import datetime
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import pbm_rdd_did as M  # noqa: E402


def prepare(features, mad_cut):
    need = ['pdb_id', 'chain', 'res_idx', 'res_name', 'phi_deg', 'psi_deg',
            'omega_measured_deg', 'is_pro_np1', *M.TERMS]
    df = pd.read_csv(features, usecols=need, low_memory=False,
                     dtype={'pdb_id': str, 'chain': str, 'res_name': str})
    df['pdb_id'] = df['pdb_id'].str.strip().str.upper()
    for c in need[4:]:
        df[c] = pd.to_numeric(df[c], errors='coerce')
    df = df[~df.duplicated(['pdb_id', 'chain', 'res_idx'], keep=False)]
    df = df[df['omega_measured_deg'].abs() > 150]
    df = df[np.isfinite(df['phi_deg']) & np.isfinite(df['psi_deg'])]
    for t in M.TERMS:
        med = df[t].median()
        mad = (df[t] - med).abs().median() * 1.4826
        df.loc[(df[t] - med).abs() > mad_cut * mad, t] = np.nan
    return df


def scramble(G, rng):
    out = {t: g.copy() for t, g in G.items()}
    n_groups = next(iter(G.values())).shape[0]
    for gi in range(n_groups):
        perm = rng.permutation(36 * 36)
        for t in G:
            flat = G[t][gi].reshape(-1)
            out[t][gi] = flat[perm].reshape(36, 36)
    return out


def estimates(s, H, cut, h, switch, window_years):
    d = s.join(H, how='inner')
    d['dep_date'] = pd.to_datetime(d['dep_date'], errors='coerce')
    y = 'b_composite'
    ph = d[(d['family'] == 'PHENIX') & d['phenix_build'].notna()
           & d['resolution'].notna() & d[y].notna()]
    w = ph[(ph['phenix_build'] - cut).abs() <= h]
    rdd = float(M.rdd_jump(w, y, cut, h, True))
    win = pd.Timedelta(days=int(365.25 * window_years))
    dd = d[d['family'].isin(['PHENIX', 'REFMAC']) & d['dep_date'].notna()
           & d['resolution'].notna() & d[y].notna()
           & (d['dep_date'] >= switch - win) & (d['dep_date'] < switch + win)].copy()
    dd['post'] = dd['dep_date'] >= switch
    did = float(M.did_effect(dd, y, True))
    return rdd, did, float(ph[y].mean())


def main(a):
    for p in (a.features, a.cdl_table, a.main_results / 'headers.tsv', a.main_results / 'RESULTS.json'):
        if not p.exists():
            sys.exit(f'Input not found: {p}  (nothing was written)')
    if a.out.exists():
        sys.exit(f'Output folder already exists: {a.out}')
    main_res = json.loads((a.main_results / 'RESULTS.json').read_text())
    switch = pd.Timestamp(main_res['results']['switch_date_used'])
    H = pd.read_csv(a.main_results / 'headers.tsv', sep='\t', dtype={'pdb_id': str}).set_index('pdb_id')
    print('Preparing features ...', flush=True)
    df = prepare(a.features, a.mad_cut)
    G, groups = M.load_cdl(a.cdl_table)

    real = estimates(M.structure_slopes(df, G, groups, a.min_residues), H,
                     a.cut, a.bandwidth, switch, a.window_years)
    print(f'REAL CDL      RDD {real[0]:+.3f}  DiD {real[1]:+.3f}  (mean b {real[2]:.3f})', flush=True)
    rng = np.random.default_rng(a.seed)
    rows = []
    for k in range(a.n_perm):
        Gs = scramble(G, rng)
        r = estimates(M.structure_slopes(df, Gs, groups, a.min_residues), H,
                      a.cut, a.bandwidth, switch, a.window_years)
        rows.append(dict(perm=k, rdd=r[0], did=r[1], mean_b=r[2]))
        print(f'scramble {k + 1:2d}/{a.n_perm}  RDD {r[0]:+.3f}  DiD {r[1]:+.3f}  (mean b {r[2]:.3f})', flush=True)
    P = pd.DataFrame(rows)
    a.out.mkdir(parents=True)
    P.to_csv(a.out / 'scramble_estimates.tsv', sep='\t', index=False)
    summary = dict(
        script_sha256=M.sha(__file__), main_script_sha256=M.sha(M.__file__),
        features_sha256=M.sha(a.features), cdl_sha256=M.sha(a.cdl_table),
        settings=dict(cut=a.cut, bandwidth=a.bandwidth, resolution_covariate=True,
                      switch_date=switch.date().isoformat(), window_years=a.window_years,
                      n_perm=a.n_perm, seed=a.seed),
        real=dict(rdd=real[0], did=real[1], mean_b=real[2]),
        scrambled=dict(
            rdd_mean=float(P['rdd'].mean()), rdd_range=[float(P['rdd'].min()), float(P['rdd'].max())],
            did_mean=float(P['did'].mean()), did_range=[float(P['did'].min()), float(P['did'].max())],
            mean_b_mean=float(P['mean_b'].mean())),
        permutation_p_one_sided=dict(
            rdd=float((1 + (P['rdd'] >= real[0]).sum()) / (1 + len(P))),
            did=float((1 + (P['did'] >= real[1]).sum()) / (1 + len(P)))),
        finished=datetime.now().isoformat(timespec='seconds'))
    (a.out / 'SCRAMBLE_SUMMARY.json').write_text(json.dumps(summary, indent=2) + '\n')
    print('\n=== SUMMARY ===')
    print(json.dumps({k: summary[k] for k in ('real', 'scrambled', 'permutation_p_one_sided')}, indent=2))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--features', type=Path, required=True)
    p.add_argument('--cdl-table', type=Path, required=True)
    p.add_argument('--main-results', type=Path, required=True, help='output folder of pbm_rdd_did.py')
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--cut', type=int, default=2155)
    p.add_argument('--bandwidth', type=int, default=700)
    p.add_argument('--window-years', type=float, default=3.0)
    p.add_argument('--n-perm', type=int, default=20)
    p.add_argument('--min-residues', type=int, default=40)
    p.add_argument('--mad-cut', type=float, default=8.0)
    p.add_argument('--seed', type=int, default=20261110)
    main(p.parse_args())
