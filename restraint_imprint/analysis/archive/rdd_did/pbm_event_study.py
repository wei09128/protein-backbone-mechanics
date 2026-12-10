#!/usr/bin/env python3
"""Event-study regressions for the PHENIX CDL-default transition (reviewer follow-up).

Reads structure_scores.tsv written by pbm_rdd_did.py (so it reruns unchanged on the
corrected coherent-altloc features: rerun pbm_rdd_did.py first, then this).

A. Date-based event study (PHENIX vs REFMAC):
     b_s = year FE + PHENIX + sum_{k != ref} gamma_k * PHENIX * 1[year = k] + resolution
   gamma_k for years BEFORE the release are leads (should be ~0 under parallel trends);
   years after are lags (expected to rise with adoption). Reference year = the last
   full calendar year before --release-date (build 1.10.1-2155 was announced on
   phenixbb on 2015-10-06, so reference 2014; 2015 is partially exposed). Structure bootstrap, plus an optional cluster
   bootstrap by --cluster-col if that column exists (e.g. sequence group).
   --release-date must be the documented PHENIX 1.10 release date (supply from source).
B. Build-based profile (PHENIX only): mean b per --build-bin builds relative to 2155,
   with bootstrap CIs, reference bin = last bin before the cutoff. No date assumption.
Primary outcome b_composite; per-term coefficients for the four angles also reported.
"""
import argparse, json, sys
from datetime import datetime
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import pbm_rdd_did as M  # noqa: E402

OUTS = ['b_composite', 'b_tau_deg', 'b_angle_CaCN', 'b_angle_CA_C_O', 'b_angle_CNCa']


def es_fit(d, y, years, ref):
    X = [np.ones(len(d))]
    names = ['const']
    for yr in years[1:]:
        X.append((d['year'] == yr).to_numpy(float)); names.append(f'year_{yr}')
    X.append(d['ph'].to_numpy(float)); names.append('phenix')
    for yr in years:
        if yr == ref:
            continue
        X.append((d['ph'] * (d['year'] == yr)).to_numpy(float)); names.append(f'g_{yr}')
    X.append(d['resolution'].to_numpy(float) - 1.8); names.append('resolution')
    beta, *_ = np.linalg.lstsq(np.column_stack(X), d[y].to_numpy(float), rcond=None)
    return dict(zip(names, beta))


def boot_es(d, y, years, ref, n_boot, seed, cluster=None):
    est = es_fit(d, y, years, ref)
    keys = [k for k in est if k.startswith('g_')]
    rng = np.random.default_rng(seed)
    if cluster:
        groups = d.groupby(cluster).indices
        glist = list(groups.values())
    draws = []
    for _ in range(n_boot):
        if cluster:
            pick = rng.integers(0, len(glist), len(glist))
            idx = np.concatenate([glist[i] for i in pick])
        else:
            idx = rng.integers(0, len(d), len(d))
        try:
            b = es_fit(d.iloc[idx], y, years, ref)
            draws.append([b.get(k, np.nan) for k in keys])
        except np.linalg.LinAlgError:
            continue
    D = np.array(draws)
    return {k: dict(estimate=float(est[k]), ci95=[float(np.nanpercentile(D[:, i], 2.5)),
                                                  float(np.nanpercentile(D[:, i], 97.5))])
            for i, k in enumerate(keys)}


def main(a):
    src = a.main_results / 'structure_scores.tsv'
    if not src.exists():
        sys.exit(f'Input not found: {src}')
    if a.out.exists():
        sys.exit(f'Output folder already exists: {a.out}')
    rel = pd.Timestamp(a.release_date)
    d = pd.read_csv(src, sep='\t', dtype={'pdb_id': str})
    d['dep_date'] = pd.to_datetime(d['dep_date'], errors='coerce')
    a.out.mkdir(parents=True)
    res = dict(source=str(src), source_sha256=M.sha(src), release_date=a.release_date,
               script_sha256=M.sha(__file__))

    # A. date-based event study
    w = d[d['family'].isin(['PHENIX', 'REFMAC']) & d['dep_date'].notna() & d['resolution'].notna()].copy()
    w['year'] = w['dep_date'].dt.year
    w = w[(w['year'] >= a.first_year) & (w['year'] <= a.last_year)]
    w['ph'] = (w['family'] == 'PHENIX').astype(float)
    ref = rel.year - 1  # last full calendar year before the release; the release year
    # itself gets its own (partially exposed) coefficient
    years = sorted(w['year'].unique())
    res['event_study_reference_year'] = int(ref)
    cluster = a.cluster_col if a.cluster_col and a.cluster_col in w.columns else None
    res['cluster'] = cluster or 'structure'
    A = {}
    for y in OUTS:
        wy = w[w[y].notna()]
        A[y] = boot_es(wy, y, years, ref, a.n_boot, a.seed, cluster)
        line = '  '.join(f"{k[2:]}:{v['estimate']:+.3f}" for k, v in A[y].items())
        print(f'ES {y:16s} ref {ref}  {line}', flush=True)
    res['A_event_study_gamma'] = A
    leads = {k: v for k, v in A['b_composite'].items() if int(k[2:]) < ref}
    res['A_leads_all_ci_include_zero'] = all(v['ci95'][0] <= 0 <= v['ci95'][1] for v in leads.values())
    res['n_by_year_family'] = {f'{k[0]}_{k[1]}': int(v) for k, v in w.groupby(['year', 'family']).size().items()}

    # B. build-based profile
    ph = d[(d['family'] == 'PHENIX') & d['phenix_build'].notna() & d['b_composite'].notna()].copy()
    ph['bin'] = np.floor((ph['phenix_build'] - a.cut) / a.build_bin).astype(int)
    rng = np.random.default_rng(a.seed)
    rows = []
    for bn, g in ph.groupby('bin'):
        if len(g) < 10:
            continue
        x = g['b_composite'].to_numpy()
        bs = [x[rng.integers(0, len(x), len(x))].mean() for _ in range(a.n_boot)]
        rows.append(dict(bin_start=int(a.cut + bn * a.build_bin), n=len(x), mean_b=float(x.mean()),
                         ci95_low=float(np.percentile(bs, 2.5)), ci95_high=float(np.percentile(bs, 97.5))))
    B = pd.DataFrame(rows)
    B.to_csv(a.out / 'build_profile.tsv', sep='\t', index=False)
    res['B_build_profile'] = B.to_dict('records')
    res['finished'] = datetime.now().isoformat(timespec='seconds')
    (a.out / 'EVENT_STUDY.json').write_text(json.dumps(res, indent=2, default=str) + '\n')

    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 2, figsize=(11, 4))
        g = A['b_composite']
        yrs = sorted(int(k[2:]) for k in g)
        est = [g[f'g_{k}']['estimate'] for k in yrs]
        lo = [g[f'g_{k}']['ci95'][0] for k in yrs]
        hi = [g[f'g_{k}']['ci95'][1] for k in yrs]
        ax[0].errorbar(yrs, est, yerr=[np.subtract(est, lo), np.subtract(hi, est)], fmt='o', color='#24719C', capsize=3)
        ax[0].scatter([ref], [0], color='gray', zorder=3)
        ax[0].axhline(0, color='gray', lw=0.8); ax[0].axvline(ref + 0.5, ls='--', color='gray')
        ax[0].set_title(f'A  PHENIX - REFMAC, relative to {ref}', loc='left'); ax[0].set_xlabel('Deposition year')
        ax[0].set_ylabel('Event-study coefficient (b_composite)')
        ax[1].errorbar(B['bin_start'] + a.build_bin / 2, B['mean_b'],
                       yerr=[B['mean_b'] - B['ci95_low'], B['ci95_high'] - B['mean_b']], fmt='o', color='#24719C', capsize=2)
        ax[1].axvline(a.cut, ls='--', color='gray')
        ax[1].set_title(f'B  PHENIX by build ({a.build_bin}-build bins)', loc='left'); ax[1].set_xlabel('PHENIX build')
        ax[1].set_ylabel('Mean b_composite')
        for x in ax:
            x.spines[['top', 'right']].set_visible(False)
        fig.tight_layout(); fig.savefig(a.out / 'event_study.png', dpi=200)
    except Exception as e:
        print('Figure skipped:', e)
    print('Leads all include zero:', res['A_leads_all_ci_include_zero'])
    print('Done ->', a.out)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--main-results', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--release-date', required=True, help='documented PHENIX 1.10 release date, YYYY-MM-DD')
    p.add_argument('--first-year', type=int, default=2011)
    p.add_argument('--last-year', type=int, default=2020)
    p.add_argument('--cut', type=int, default=2155)
    p.add_argument('--build-bin', type=int, default=200)
    p.add_argument('--cluster-col', default='')
    p.add_argument('--n-boot', type=int, default=1000)
    p.add_argument('--seed', type=int, default=20261114)
    main(p.parse_args())
