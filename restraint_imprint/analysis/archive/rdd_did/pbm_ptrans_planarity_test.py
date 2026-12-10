#!/usr/bin/env python3
"""Planarity transmission test: does an UNCHANGED target move because coupled ones did?

PTRANS (2018) changed Ca-C-N and O-C-N but not Ca-C-O. The three angles at the
carbonyl C sum to 360 deg, so if deposits stay planar, deposited before-Pro Ca-C-O
must absorb the difference. Prediction recorded before running (project doc,
9 Nov 2026 13:49 CST), using the before-Pro minus non-Pro contrast of
pbm_ptrans_fixed_control.py, REFMAC Test 1 groups:
    5.8.0222-0267 vs <=5.8.0189 : Ca-C-O  +1.42 deg
    >=5.8.0352    vs <=5.8.0189 : Ca-C-O  +0.46 deg
    CDL-era PHENIX placebo (Test 2 windows): ~0
Also reports the closure: sum of the three angle contrasts per group (should be ~0).
Same inputs, reference surface and groups as the fixed-control run. Read-only.
"""
import argparse, json, sys
from datetime import datetime
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import pbm_rdd_did as M  # noqa: E402
import pbm_ptrans_natural_experiment as P  # noqa: E402
import pbm_ptrans_fixed_control as F  # noqa: E402

ANGLES = ['angle_CaCN', 'angle_O_C_N_next', 'angle_CA_C_O']
PRED = {'new_minus_old': 1.42, 'late_minus_old': 0.46}


def main(a):
    for p in (a.features, a.main_results / 'headers.tsv'):
        if not p.exists():
            sys.exit(f'Input not found: {p}  (nothing was written)')
    if a.out.exists():
        sys.exit(f'Output folder already exists: {a.out}')
    # use the shared loader/residual code with the three carbonyl-C angles
    P.TERMS = {t: 0.0 for t in ANGLES}
    print('Loading features ...', flush=True)
    df = P.load(a.features, a.mad_cut)
    H = pd.read_csv(a.main_results / 'headers.tsv', sep='\t',
                    dtype={'pdb_id': str, 'refmac_version': str}).set_index('pdb_id')
    dep = pd.to_datetime(H['dep_date'], errors='coerce')
    R = P.residuals(df, set(dep[dep < P.COMMIT].index), a.min_cell)
    S = P.per_structure(df, R, a.min_prepro, a.min_nonpro)
    S['d_sum3'] = S[['d_' + t for t in ANGLES]].sum(axis=1, skipna=False)
    d = S.join(H, how='inner')
    d['dep_date'] = pd.to_datetime(d['dep_date'], errors='coerce')
    d['vkey'] = d['refmac_version'].map(F.vkey)
    a.out.mkdir(parents=True)

    rf = d[(d['family'] == 'REFMAC') & d['vkey'].notna()].copy()
    rf['grp'] = np.select(
        [rf['vkey'].map(lambda k: k <= F.OLD_MAX) & (rf['dep_date'] >= pd.Timestamp('2012-01-01')),
         rf['vkey'].map(lambda k: F.NEW_MIN <= k <= F.NEW_MAX),
         rf['vkey'].map(lambda k: k >= F.LATE_MIN)], ['old', 'new', 'late'], default='')
    out = {}
    for later in ('new', 'late'):
        key = f'{later}_minus_old'
        sub = rf[rf['grp'].isin(['old', later])].copy()
        sub['is_later'] = sub['grp'] == later
        block = {}
        for y in ['d_' + t for t in ANGLES] + ['d_sum3']:
            s2 = sub[sub[y].notna()]
            block[y] = P.boot_mean_diff(lambda x: F.diff_means(x, y, 'is_later'), s2, a.n_boot, a.seed)
        block['predicted_d_angle_CA_C_O'] = PRED[key]
        block['closure_predicted_from_observed'] = -(block['d_angle_CaCN']['estimate']
                                                     + block['d_angle_O_C_N_next']['estimate'])
        out[key] = block
        print(f'{key:15s} Ca-C-O {block["d_angle_CA_C_O"]["estimate"]:+.3f} '
              f'CI {np.round(block["d_angle_CA_C_O"]["ci95"], 3)}  predicted {PRED[key]:+.2f}  | '
              f'Ca-C-N {block["d_angle_CaCN"]["estimate"]:+.3f}  O-C-N {block["d_angle_O_C_N_next"]["estimate"]:+.3f}  '
              f'sum of three {block["d_sum3"]["estimate"]:+.3f}', flush=True)

    w = d[d['family'].isin(['REFMAC', 'PHENIX'])].copy()
    w = w[(w['family'] == 'REFMAC') | (w['phenix_build'] >= 2155)]
    inpre = (w['dep_date'] >= F.PRE[0]) & (w['dep_date'] < F.PRE[1])
    inpost = (w['dep_date'] >= F.POST[0]) & (w['dep_date'] < F.POST[1])
    w = w[inpre | inpost].copy()
    w['post'] = w['dep_date'] >= F.POST[0]
    did = {}
    for y in ['d_angle_CA_C_O', 'd_sum3']:
        wy = w[w[y].notna()]
        r = P.boot_mean_diff(lambda x: F.did(x, y), wy, a.n_boot, a.seed)
        r['PHENIX_post_minus_pre'] = P.boot_mean_diff(
            lambda x: F.diff_means(x, y, 'post'), wy[wy['family'] == 'PHENIX'], a.n_boot, a.seed)
        did[y] = r
        print(f'DiD {y:15s} {r["estimate"]:+.3f} CI {np.round(r["ci95"], 3)}  '
              f'PHENIX-only {r["PHENIX_post_minus_pre"]["estimate"]:+.3f}', flush=True)

    res = dict(prediction_recorded='project doc RDD_DID_CDL_SWITCH_20261109.md, 2026-11-09 13:49 CST',
               test1_refmac_versions=out, test2_did_cdl_era_phenix_control=did,
               n_groups=rf['grp'].value_counts().to_dict(),
               settings=dict(min_cell=a.min_cell, min_prepro=a.min_prepro, min_nonpro=a.min_nonpro,
                             mad_cut=a.mad_cut, n_boot=a.n_boot, seed=a.seed),
               hashes=dict(script=M.sha(__file__), fixed_control=M.sha(F.__file__),
                           ptrans_module=M.sha(P.__file__), features=M.sha(a.features)),
               finished=datetime.now().isoformat(timespec='seconds'))
    (a.out / 'PLANARITY_TEST.json').write_text(json.dumps(res, indent=2, default=str) + '\n')
    print('Done ->', a.out)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--features', type=Path, required=True)
    p.add_argument('--main-results', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--min-cell', type=int, default=5)
    p.add_argument('--min-prepro', type=int, default=3)
    p.add_argument('--min-nonpro', type=int, default=20)
    p.add_argument('--mad-cut', type=float, default=8.0)
    p.add_argument('--n-boot', type=int, default=1000)
    p.add_argument('--seed', type=int, default=20261113)
    main(p.parse_args())
