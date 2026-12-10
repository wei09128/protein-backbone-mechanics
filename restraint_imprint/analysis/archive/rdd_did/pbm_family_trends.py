#!/usr/bin/env python3
"""Which group moved? Per-family yearly trends of each CDL-shape slope.

The event study gives PHENIX-minus-REFMAC differences. A late or noisy coefficient
(tau) could come from PHENIX changing OR from the REFMAC control changing. This
reports each family's own mean b per deposition year (bootstrap CIs), for every
term, plus REFMAC by version era (<=5.8.0189, 5.8.0222-0267, >=5.8.0352).
Hypotheses being checked (recorded in the project doc before running):
  H1  tau: REFMAC b_tau falls after the CCP4 AceDRG monomer updates (tighter N-CA-C esd),
      while PHENIX b_tau stays ~flat after 2016.
  H2  Ca-C-N / Ca-C-O: REFMAC b rises after the 2018 link revision (era 0222+).
Reads structure_scores.tsv from pbm_rdd_did.py. Read-only.
"""
import argparse, json, re, sys
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import pbm_rdd_did as M  # noqa: E402

OUTS = ['b_composite', 'b_tau_deg', 'b_angle_CaCN', 'b_angle_CA_C_O', 'b_angle_CNCa']


def vkey(v):
    if not isinstance(v, str):
        return None
    p = [int(x) for x in re.findall(r'\d+', v)][:3]
    return tuple(p + [0] * (3 - len(p))) if p else None


def mean_ci(x, rng, n_boot):
    x = np.asarray(x, float)
    if len(x) < 10:
        return dict(n=len(x), mean=float(np.mean(x)) if len(x) else None, ci95=None)
    bs = [x[rng.integers(0, len(x), len(x))].mean() for _ in range(n_boot)]
    return dict(n=len(x), mean=float(x.mean()), ci95=[float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))])


def main(a):
    src = a.main_results / 'structure_scores.tsv'
    if not src.exists():
        sys.exit(f'Input not found: {src}')
    if a.out.exists():
        sys.exit(f'Output folder already exists: {a.out}')
    d = pd.read_csv(src, sep='\t', dtype={'pdb_id': str, 'refmac_version': str})
    d['year'] = pd.to_datetime(d['dep_date'], errors='coerce').dt.year
    d = d[d['family'].isin(['PHENIX', 'REFMAC']) & d['year'].between(a.first_year, a.last_year)]
    rng = np.random.default_rng(a.seed)
    a.out.mkdir(parents=True)
    rows, res = [], {'source_sha256': M.sha(src), 'script_sha256': M.sha(__file__)}
    for y in OUTS:
        for (yr, fam), g in d.groupby(['year', 'family']):
            r = mean_ci(g[y].dropna(), rng, a.n_boot)
            rows.append(dict(term=y, year=int(yr), family=fam, n=r['n'], mean=r['mean'],
                             ci_low=r['ci95'][0] if r['ci95'] else None,
                             ci_high=r['ci95'][1] if r['ci95'] else None))
    T = pd.DataFrame(rows)
    T.to_csv(a.out / 'family_trends_by_year.tsv', sep='\t', index=False)
    rf = d[d['family'] == 'REFMAC'].copy()
    rf['vk'] = rf['refmac_version'].map(vkey)
    rf = rf[rf['vk'].notna()]
    rf['era'] = np.select([rf['vk'].map(lambda k: k <= (5, 8, 189)),
                           rf['vk'].map(lambda k: (5, 8, 222) <= k <= (5, 8, 267)),
                           rf['vk'].map(lambda k: k >= (5, 8, 352))],
                          ['<=5.8.0189', '5.8.0222-0267', '>=5.8.0352'], default='other')
    res['refmac_by_era'] = {y: {e: mean_ci(g[y].dropna(), rng, a.n_boot) for e, g in rf.groupby('era')}
                            for y in OUTS}
    (a.out / 'FAMILY_TRENDS.json').write_text(json.dumps(res, indent=2) + '\n')
    for y in OUTS:
        p = T[T.term == y].pivot(index='year', columns='family', values='mean').round(3)
        print(f'\n{y}\n' + p.to_string())
        print('REFMAC by era:', {e: (v['n'], round(v['mean'], 3)) for e, v in res['refmac_by_era'][y].items()
                                 if v['mean'] is not None})
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        fig, axes = plt.subplots(1, len(OUTS), figsize=(4 * len(OUTS), 3.6), sharex=True)
        for ax, y in zip(axes, OUTS):
            for fam, col in (('PHENIX', '#24719C'), ('REFMAC', '#B75D31')):
                s = T[(T.term == y) & (T.family == fam) & T.ci_low.notna()]
                ax.errorbar(s.year, s['mean'], yerr=[s['mean'] - s.ci_low, s.ci_high - s['mean']],
                            fmt='o-', ms=3, capsize=2, color=col, label=fam)
            ax.axvline(2015.77, ls='--', color='gray'); ax.axvline(2018.29, ls=':', color='gray')
            ax.set_title(y.replace('b_', ''), loc='left', fontsize=10)
            ax.spines[['top', 'right']].set_visible(False)
        axes[0].set_ylabel('mean CDL-shape slope b'); axes[0].legend(frameon=False, fontsize=8)
        fig.tight_layout(); fig.savefig(a.out / 'family_trends.png', dpi=200)
    except Exception as e:
        print('Figure skipped:', e)
    print('\nDone ->', a.out)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--main-results', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--first-year', type=int, default=2008)
    p.add_argument('--last-year', type=int, default=2025)
    p.add_argument('--n-boot', type=int, default=1000)
    p.add_argument('--seed', type=int, default=20261115)
    main(p.parse_args())
