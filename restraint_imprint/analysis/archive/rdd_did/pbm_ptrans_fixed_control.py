#!/usr/bin/env python3
"""PTRANS natural experiment, v2: clean control + within-REFMAC version test.

Fixes the v1 design flaw: the PHENIX control went through its own CDL switch
(late 2016) inside the "pre" window, which raises before-Pro Ca-C-N and cancelled
REFMAC's shift. Same outcome as v1 (before-Pro minus non-Pro residual vs a reference
surface built from pre-commit deposits). Settings fixed before running:

  Test 1  Within-REFMAC version contrast (no control group needed)
          old  = REFMAC <= 5.8.0189          (last release before the observed step)
          new  = REFMAC 5.8.0222 .. 5.8.0267 (2018-2022 releases)
          late = REFMAC >= 5.8.0352          (reported separately: a later dictionary
                                              change is suspected from the v1 table)
          old restricted to deposits from 2012 to limit long-term drift.
  Test 2  DiD with a clean control
          PHENIX restricted to CDL-era builds (>= 2155) in BOTH periods.
          pre  = deposited 2017-01-01 .. 2018-04-15
          post = deposited 2019-01-01 .. 2022-06-30 (before the suspected late change)
  Placebo PHENIX (CDL era) pre vs post alone should be ~0.
The v1 results remain on record; this is a disclosed design correction.
"""
import argparse, json, re, sys
from datetime import datetime
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import pbm_rdd_did as M  # noqa: E402
import pbm_ptrans_natural_experiment as P  # noqa: E402

OLD_MAX, NEW_MIN, NEW_MAX, LATE_MIN = (5, 8, 189), (5, 8, 222), (5, 8, 267), (5, 8, 352)
PRE = (pd.Timestamp('2017-01-01'), pd.Timestamp('2018-04-16'))
POST = (pd.Timestamp('2019-01-01'), pd.Timestamp('2022-07-01'))


def vkey(v):
    if not isinstance(v, str):
        return None
    parts = [int(x) for x in re.findall(r'\d+', v)][:3]
    return tuple(parts + [0] * (3 - len(parts))) if parts else None


def diff_means(x, y, flag):
    return x.loc[x[flag], y].mean() - x.loc[~x[flag], y].mean()


def did(x, y):
    m = x.groupby(['family', 'post'])[y].mean()
    return (m[('REFMAC', True)] - m[('REFMAC', False)]) - (m[('PHENIX', True)] - m[('PHENIX', False)])


def main(a):
    for p in (a.features, a.main_results / 'headers.tsv'):
        if not p.exists():
            sys.exit(f'Input not found: {p}  (nothing was written)')
    if a.out.exists():
        sys.exit(f'Output folder already exists: {a.out}')
    print('Loading features ...', flush=True)
    df = P.load(a.features, a.mad_cut)
    H = pd.read_csv(a.main_results / 'headers.tsv', sep='\t',
                    dtype={'pdb_id': str, 'refmac_version': str}).set_index('pdb_id')
    dep = pd.to_datetime(H['dep_date'], errors='coerce')
    ref_ids = set(dep[dep < P.COMMIT].index)
    R = P.residuals(df, ref_ids, a.min_cell)
    S = P.per_structure(df, R, a.min_prepro, a.min_nonpro)
    d = S.join(H, how='inner')
    d['dep_date'] = pd.to_datetime(d['dep_date'], errors='coerce')
    d['vkey'] = d['refmac_version'].map(vkey)
    a.out.mkdir(parents=True)
    res = dict(design=__doc__.split('\n\n')[1].strip(), documented_change=P.TERMS)

    # Test 1: within REFMAC by version
    rf = d[(d['family'] == 'REFMAC') & d['vkey'].notna()].copy()
    rf['grp'] = np.select(
        [rf['vkey'].map(lambda k: k <= OLD_MAX) & (rf['dep_date'] >= pd.Timestamp('2012-01-01')),
         rf['vkey'].map(lambda k: NEW_MIN <= k <= NEW_MAX),
         rf['vkey'].map(lambda k: k >= LATE_MIN)], ['old', 'new', 'late'], default='')
    T1 = {}
    for t, change in P.TERMS.items():
        y = 'd_' + t
        out = {}
        for later in ('new', 'late'):
            sub = rf[rf['grp'].isin(['old', later]) & rf[y].notna()].copy()
            sub['is_later'] = sub['grp'] == later
            r = P.boot_mean_diff(lambda x: diff_means(x, y, 'is_later'), sub, a.n_boot, a.seed)
            r['apparent_transmission'] = r['estimate'] / change
            r['n_old'], r[f'n_{later}'] = int((~sub['is_later']).sum()), int(sub['is_later'].sum())
            out[f'{later}_minus_old'] = r
        T1[t] = out
        print(f'T1 {t:18s} new-old {out["new_minus_old"]["estimate"]:+.4f} '
              f'CI {np.round(out["new_minus_old"]["ci95"], 4)}  '
              f'late-old {out["late_minus_old"]["estimate"]:+.4f}  documented {change:+.3f}', flush=True)
    res['test1_within_refmac_versions'] = T1

    # Test 2: DiD with CDL-era PHENIX control
    w = d[d['family'].isin(['REFMAC', 'PHENIX'])].copy()
    w = w[(w['family'] == 'REFMAC') | (w['phenix_build'] >= 2155)]
    inpre = (w['dep_date'] >= PRE[0]) & (w['dep_date'] < PRE[1])
    inpost = (w['dep_date'] >= POST[0]) & (w['dep_date'] < POST[1])
    w = w[inpre | inpost].copy()
    w['post'] = (w['dep_date'] >= POST[0])
    T2 = {}
    for t, change in P.TERMS.items():
        y = 'd_' + t
        wy = w[w[y].notna()]
        r = P.boot_mean_diff(lambda x: did(x, y), wy, a.n_boot, a.seed)
        r['apparent_transmission'] = r['estimate'] / change
        r['n'] = {f'{f}_{"post" if q else "pre"}': int(v) for (f, q), v in
                  wy.groupby(['family', 'post']).size().items()}
        for fam in ('REFMAC', 'PHENIX'):
            r[f'{fam}_post_minus_pre'] = P.boot_mean_diff(
                lambda x: diff_means(x, y, 'post'), wy[wy['family'] == fam], a.n_boot, a.seed)
        T2[t] = r
        print(f'T2 {t:18s} DiD {r["estimate"]:+.4f} CI {np.round(r["ci95"], 4)}  '
              f'PHENIX-only {r["PHENIX_post_minus_pre"]["estimate"]:+.4f}  documented {change:+.3f}', flush=True)
    res['test2_did_cdl_era_phenix_control'] = T2
    res['settings'] = dict(min_cell=a.min_cell, min_prepro=a.min_prepro, min_nonpro=a.min_nonpro,
                           mad_cut=a.mad_cut, n_boot=a.n_boot, seed=a.seed)
    res['hashes'] = dict(script=M.sha(__file__), ptrans_module=M.sha(P.__file__),
                         features=M.sha(a.features), headers=M.sha(a.main_results / 'headers.tsv'))
    res['finished'] = datetime.now().isoformat(timespec='seconds')
    (a.out / 'PTRANS_FIXED_CONTROL.json').write_text(json.dumps(res, indent=2, default=str) + '\n')
    rf.drop(columns=['vkey']).to_csv(a.out / 'refmac_version_groups.tsv', sep='\t')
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
    p.add_argument('--seed', type=int, default=20261112)
    main(p.parse_args())
