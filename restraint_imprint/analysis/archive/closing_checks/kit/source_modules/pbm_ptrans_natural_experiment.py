#!/usr/bin/env python3
"""Second natural experiment: CCP4 Monomer Library PTRANS revision (commit 16 Apr 2018).

PTRANS is the trans peptide link INTO proline (junction residue i -> PRO i+1).
Documented target changes (old -> new):
    Ca-C-N  116.900 -> 118.415 deg  (+1.515)
    O-C-N   123.000 -> 121.016 deg  (-1.984)
    C-N     1.341   -> 1.352  A     (+0.011)
(PRO reclassified as P-peptide 23 Jul 2018; first shipped CCP4 release unknown.)

Design (fixed before running)
  Outcome per structure, per term: mean residual at before-Pro junctions MINUS mean
  residual at ordinary (non-Pro) trans junctions of the same structure. Residual =
  observed - reference cell mean for (next-is-Pro, residue class, 10-deg phi/psi
  cell), reference built only from structures deposited before the commit (all
  programs); one fixed surface for all years, so it controls phi/psi and
  residue composition. Subtracting the structure's own non-Pro residual removes
  structure-level offsets (resolution, program-wide drift) -> a within-structure control.
  Prediction if PTRANS imprints: REFMAC after the change moves +, -, + for
  Ca-C-N, O-C-N, C-N. PHENIX (does not use the CCP4 PTRANS link) should not move.

Analyses
  A. DiD REFMAC vs PHENIX: pre = deposited before 2018-04-16, post = deposited from
     2019-01-01 (transition months excluded for adoption lag); window 2015-2022.
  B. Event study: half-year x program means (shows the ramp; no sharp jump assumed).
  C. By REFMAC executable version: which version first shows the new targets
     (exploratory: identifies the first shipped release empirically).
Bootstrap over structures. Reuses headers.tsv from pbm_rdd_did.py. Read-only.
"""
import argparse, json, sys
from datetime import datetime
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import pbm_rdd_did as M  # noqa: E402

TERMS = {'angle_CaCN': +1.515, 'angle_O_C_N_next': -1.984, 'bond_C_N_next': +0.011}
COMMIT = pd.Timestamp('2018-04-16')
POST_FROM = pd.Timestamp('2019-01-01')
WIN = (pd.Timestamp('2015-01-01'), pd.Timestamp('2023-01-01'))


def base_class(res):
    return np.where(np.isin(res, list(M.NONPGIV)), 'NonPGIV',
           np.where(np.isin(res, ['ILE', 'VAL']), 'IleVal',
           np.where(res == 'GLY', 'Gly', np.where(res == 'PRO', 'Pro', ''))))


def load(features, mad_cut):
    need = ['pdb_id', 'chain', 'res_idx', 'res_name', 'phi_deg', 'psi_deg',
            'omega_measured_deg', 'is_pro_np1', *TERMS]
    head = list(pd.read_csv(features, nrows=0).columns)
    miss = [c for c in need if c not in head]
    if miss:
        sys.exit(f'Feature file lacks {miss}. Available: {head}')
    df = pd.read_csv(features, usecols=need, low_memory=False,
                     dtype={'pdb_id': str, 'chain': str, 'res_name': str})
    df['pdb_id'] = df['pdb_id'].str.strip().str.upper()
    for c in need[4:]:
        df[c] = pd.to_numeric(df[c], errors='coerce')
    df = df[~df.duplicated(['pdb_id', 'chain', 'res_idx'], keep=False)]
    df = df[(df['omega_measured_deg'].abs() > 150) & df['is_pro_np1'].isin([0, 1])]
    df = df[np.isfinite(df['phi_deg']) & np.isfinite(df['psi_deg'])]
    df['cls'] = base_class(df['res_name'].to_numpy(str))
    df = df[df['cls'] != '']
    # outlier guard computed separately for before-Pro and non-Pro junctions
    for t in TERMS:
        for flag in (0, 1):
            m = df['is_pro_np1'] == flag
            med = df.loc[m, t].median()
            mad = (df.loc[m, t] - med).abs().median() * 1.4826
            df.loc[m & ((df[t] - med).abs() > mad_cut * mad), t] = np.nan
    df['pc'] = M.nearest_node(df['phi_deg'])
    df['qc'] = M.nearest_node(df['psi_deg'])
    return df


def residuals(df, ref_ids, min_cell):
    """Residual vs a fixed reference surface built ONLY from structures deposited before
    the PTRANS commit (all programs), so post-change data cannot absorb the shift."""
    out = {}
    key = ['is_pro_np1', 'cls', 'pc', 'qc']
    ref = df[df['pdb_id'].isin(ref_ids)]
    for t in TERMS:
        g = ref.groupby(key)[t].agg(['mean', 'count'])
        g = g[g['count'] >= min_cell]['mean'].rename('ref')
        m = df[key].join(g, on=key)['ref']
        out[t] = df[t] - m
    return pd.DataFrame(out, index=df.index)


def per_structure(df, R, min_prepro, min_nonpro):
    rows = {}
    for t in TERMS:
        tmp = pd.DataFrame({'pdb_id': df['pdb_id'], 'pro': df['is_pro_np1'], 'r': R[t]}).dropna()
        g = tmp.groupby(['pdb_id', 'pro'])['r'].agg(['mean', 'count']).unstack('pro')
        ok = (g[('count', 1)] >= min_prepro) & (g[('count', 0)] >= min_nonpro)
        g = g[ok]
        rows['d_' + t] = g[('mean', 1)] - g[('mean', 0)]
        rows['prepro_' + t] = g[('mean', 1)]
        rows['nonpro_' + t] = g[('mean', 0)]
        rows['n_prepro_' + t] = g[('count', 1)]
    return pd.DataFrame(rows)


def boot_mean_diff(fn, data, n_boot, seed):
    rng = np.random.default_rng(seed)
    est = fn(data)
    idx = np.arange(len(data))
    draws = np.array([fn(data.iloc[rng.choice(idx, len(idx))]) for _ in range(n_boot)])
    lo, hi = np.nanpercentile(draws, [2.5, 97.5])
    return dict(estimate=float(est), ci95=[float(lo), float(hi)],
                boot_p_two_sided=float(2 * min((draws <= 0).mean(), (draws >= 0).mean())))


def did(d, y):
    m = d.groupby(['family', 'post'])[y].mean()
    return (m[('REFMAC', True)] - m[('REFMAC', False)]) - (m[('PHENIX', True)] - m[('PHENIX', False)])


def main(a):
    for p in (a.features, a.main_results / 'headers.tsv'):
        if not p.exists():
            sys.exit(f'Input not found: {p}  (nothing was written)')
    if a.out.exists():
        sys.exit(f'Output folder already exists: {a.out}')
    print('Loading features ...', flush=True)
    df = load(a.features, a.mad_cut)
    H = pd.read_csv(a.main_results / 'headers.tsv', sep='\t', dtype={'pdb_id': str,
                    'refmac_version': str}).set_index('pdb_id')
    dep = pd.to_datetime(H['dep_date'], errors='coerce')
    ref_ids = set(dep[dep < COMMIT].index)
    print('Reference surface from %d structures deposited before %s' % (len(ref_ids), COMMIT.date()), flush=True)
    R = residuals(df, ref_ids, a.min_cell)
    S = per_structure(df, R, a.min_prepro, a.min_nonpro)
    d = S.join(H, how='inner')
    d['dep_date'] = pd.to_datetime(d['dep_date'], errors='coerce')
    d = d[d['family'].isin(['REFMAC', 'PHENIX']) & d['dep_date'].notna()]
    a.out.mkdir(parents=True)
    d.to_csv(a.out / 'structure_ptrans_scores.tsv', sep='\t')
    print('Structures with >= %d before-Pro junctions: REFMAC %d, PHENIX %d' % (
        a.min_prepro, (d['family'] == 'REFMAC').sum(), (d['family'] == 'PHENIX').sum()), flush=True)

    res = {'documented_change': TERMS, 'commit_date': COMMIT.date().isoformat(),
           'post_from': POST_FROM.date().isoformat(), 'window': [w.date().isoformat() for w in WIN]}
    # A. DiD
    w = d[(d['dep_date'] >= WIN[0]) & (d['dep_date'] < WIN[1])
          & ((d['dep_date'] < COMMIT) | (d['dep_date'] >= POST_FROM))].copy()
    w['post'] = w['dep_date'] >= POST_FROM
    A = {}
    for t, change in TERMS.items():
        y = 'd_' + t
        wy = w[w[y].notna()]
        r = boot_mean_diff(lambda x: did(x, y), wy, a.n_boot, a.seed)
        r['documented_change'] = change
        r['apparent_transmission'] = r['estimate'] / change
        r['sign_matches_prediction'] = bool(np.sign(r['estimate']) == np.sign(change))
        r['group_means'] = {f'{f}_{"post" if q else "pre"}': float(v) for (f, q), v in
                            wy.groupby(['family', 'post'])[y].mean().items()}
        r['n'] = {f'{f}_{"post" if q else "pre"}': int(v) for (f, q), v in
                  wy.groupby(['family', 'post']).size().items()}
        # within-family before/after (no control)
        for fam in ('REFMAC', 'PHENIX'):
            sub = wy[wy['family'] == fam]
            r[f'{fam}_post_minus_pre'] = boot_mean_diff(
                lambda x: x.loc[x['post'], y].mean() - x.loc[~x['post'], y].mean(), sub, a.n_boot, a.seed)
        A[t] = r
        print(f'DiD {t:18s} {r["estimate"]:+.4f} CI {np.round(r["ci95"], 4)}  documented {change:+.3f}'
              f'  apparent transmission {r["apparent_transmission"]:.2f}', flush=True)
    res['A_did_refmac_vs_phenix'] = A
    # B. Event study by half-year
    e = d[(d['dep_date'] >= pd.Timestamp('2012-01-01'))].copy()
    e['half'] = e['dep_date'].dt.year + (e['dep_date'].dt.month > 6) * 0.5
    ev = e.groupby(['half', 'family'])[['d_' + t for t in TERMS]].agg(['mean', 'count'])
    ev.to_csv(a.out / 'event_study_halfyear.tsv', sep='\t')
    # C. By REFMAC version
    rv = d[(d['family'] == 'REFMAC') & d['refmac_version'].notna()].copy()
    ver = rv.groupby('refmac_version').agg(
        n=('d_angle_CaCN', 'size'), median_dep=('dep_date', 'median'),
        d_angle_CaCN=('d_angle_CaCN', 'mean'), d_angle_O_C_N_next=('d_angle_O_C_N_next', 'mean'),
        d_bond_C_N_next=('d_bond_C_N_next', 'mean')).sort_values('median_dep')
    ver.to_csv(a.out / 'by_refmac_version.tsv', sep='\t')
    res['C_versions_with_n_ge_10'] = ver[ver['n'] >= 10].reset_index().astype(str).to_dict('records')
    res['settings'] = dict(min_cell=a.min_cell, min_prepro=a.min_prepro, min_nonpro=a.min_nonpro,
                           mad_cut=a.mad_cut, n_boot=a.n_boot, seed=a.seed)
    res['hashes'] = dict(script=M.sha(__file__), features=M.sha(a.features),
                         headers=M.sha(a.main_results / 'headers.tsv'))
    res['finished'] = datetime.now().isoformat(timespec='seconds')
    (a.out / 'PTRANS_RESULTS.json').write_text(json.dumps(res, indent=2, default=str) + '\n')

    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        fig, axes = plt.subplots(1, 3, figsize=(13, 3.8))
        for ax, (t, change) in zip(axes, TERMS.items()):
            for fam, col in (('REFMAC', '#B75D31'), ('PHENIX', '#24719C')):
                k = ('d_' + t, 'mean')
                if (k[0], 'mean') in ev.columns:
                    s = ev.xs(fam, level='family')
                    s = s[s[('d_' + t, 'count')] >= 10]
                    ax.plot(s.index, s[('d_' + t, 'mean')], marker='o', ms=3, color=col, label=fam)
            ax.axvline(2018 + 105 / 365, ls='--', color='gray')
            ax.set_title(f'{t}  (documented {change:+g})', loc='left', fontsize=10)
            ax.set_xlabel('Deposition (half-year)')
            ax.spines[['top', 'right']].set_visible(False)
        axes[0].set_ylabel('before-Pro minus non-Pro residual')
        axes[0].legend(frameon=False)
        fig.tight_layout()
        fig.savefig(a.out / 'ptrans_event_study.png', dpi=200)
    except Exception as ex:
        print('Figure skipped:', ex)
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
    p.add_argument('--seed', type=int, default=20261111)
    main(p.parse_args())
