#!/usr/bin/env python3
"""PBM quasi-experimental test of restraint imprint at PDB scale.

Question
--------
When PHENIX made CDL its default (build threshold, default 2155), did deposited
backbone geometry jump toward the CDL shape exactly at that build, while REFMAC
deposits over the same dates (no CDL) did not change?

Per structure we compute the "CDL-shape slope" b for each angle term:
    within one structure, after removing each CDL residue-class mean,
    regress observed geometry on the CDL v1.2 target (nearest-node lookup).
    b = 1: the geometry follows the full CDL phi/psi shape; b = 0: flat.
Physics cannot jump at a software build number, so a discontinuity in b at the
switch is evidence of imprint (allowing for users who override the default).

Analyses (all bootstrap over structures):
  1. RDD   PHENIX entries, running variable = build - threshold, local linear
           fits each side, several bandwidths; with/without resolution covariate.
  2. Break scan  where along the build axis does a single break fit best?
           (no threshold assumed) + placebo cutoffs.
  3. DiD   PHENIX vs REFMAC (control), before/after the switch date,
           +/- window years; yearly event-study table for the parallel-trend check.
  4. Placebo  REFMAC alone across the same date: should show no jump.

Primary outcome (fixed before running): composite b = mean of the per-term b
over the four angle terms tau, Ca-C-N, Ca-C-O, C-N-Ca (structures need all four).
Per-term and bond results are reported as secondary.

Read-only: reads PDB headers and the feature CSV, writes only to --out.
"""
import argparse, gzip, hashlib, json, re, sys
from datetime import datetime
from pathlib import Path
import numpy as np
import pandas as pd

ANGLES = {'tau_deg': 'mNAC', 'angle_CaCN': 'mACN', 'angle_CA_C_O': 'mACO', 'angle_CNCa': 'mCNA'}
BONDS = {'bond_N_CA': 'mNA', 'bond_CA_C': 'mAC', 'bond_C_O': 'mCO'}
TERMS = {**ANGLES, **BONDS}
PRIMARY = list(ANGLES)
NONPGIV = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "HIS", "LEU", "LYS",
           "MET", "PHE", "SER", "THR", "TRP", "TYR"}
PROGRAMS = ['PHENIX', 'REFMAC', 'BUSTER', 'SHELX', 'CNS', 'X-PLOR', 'TNT', 'XPLOR-NIH']


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


# ------------------------------------------------------------------ headers
def find_pdb(pdb_dir, pdb):
    for name in (pdb.lower() + '.pdb', pdb.upper() + '.pdb', pdb.lower() + '.pdb.gz',
                 'pdb' + pdb.lower() + '.ent', 'pdb' + pdb.lower() + '.ent.gz'):
        p = pdb_dir / name
        if p.is_file():
            return p
    return None


def parse_header(path):
    opener = gzip.open if path.suffix == '.gz' else open
    dep, res, prog = None, None, []
    with opener(path, 'rt', encoding='ascii', errors='replace') as fh:
        for line in fh:
            if line.startswith(('ATOM  ', 'HETATM', 'MODEL ')):
                break
            if line.startswith('HEADER') and len(line) >= 59:
                try:
                    dep = datetime.strptime(line[50:59].strip(), '%d-%b-%y').date().isoformat()
                except ValueError:
                    pass
            elif line.startswith('REMARK   2 RESOLUTION.'):
                m = re.search(r'([\d.]+)\s*ANGSTROM', line)
                res = float(m.group(1)) if m else None
            elif line.startswith('REMARK   3'):
                body = line[10:].rstrip()
                if 'PROGRAM' in body and ':' in body:
                    prog.append(body.split(':', 1)[1].strip())
                elif prog and len(prog) == 1 and body.strip() and ':' not in body and \
                        body.startswith('             '):
                    prog[-1] += ' ' + body.strip()   # wrapped continuation
    text = ' '.join(prog).upper()
    fams = sorted({p for p in PROGRAMS if p in text})
    if 'XPLOR-NIH' in fams and 'X-PLOR' in fams:
        fams.remove('X-PLOR')
    family = fams[0] if len(fams) == 1 else ('MIXED' if fams else 'UNKNOWN')
    build = None
    if family == 'PHENIX':
        m = re.search(r'(\d+\.\d+(?:\.\d+)?(?:RC\d+)?)[_-](\d{3,5})', text) or \
            re.search(r'DEV[_-]?(\d{3,5})', text)
        if m:
            build = int(m.group(m.lastindex))
    refmac_ver = None
    if family == 'REFMAC':
        m = re.search(r'REFMAC\s*V?(\d+\.\d+(?:\.\d+)?)', text)
        refmac_ver = m.group(1) if m else None
    return dict(dep_date=dep, resolution=res, program_text=text[:200], family=family,
                phenix_build=build, refmac_version=refmac_ver)


# ------------------------------------------------------------------ CDL lookup
def nearest_node(x):
    t = (np.round(np.asarray(x, float) / 10.0) * 10).astype(int)
    t = np.where(t >= 180, t - 360, t)
    return ((t + 180) // 10) % 36


def cdl_class(res, next_is_pro):
    base = np.where(np.isin(res, list(NONPGIV)), 'NonPGIV',
           np.where(np.isin(res, ['ILE', 'VAL']), 'IleVal',
           np.where(res == 'GLY', 'Gly', np.where(res == 'PRO', 'Pro', ''))))
    suffix = np.where(next_is_pro, '_xpro', '_nonxpro')
    return np.where(base == '', '', np.char.add(base.astype(str), suffix))


def load_cdl(path):
    cdl = pd.read_csv(path)
    groups = sorted(cdl['cdl_group'].unique())
    gi = cdl['cdl_group'].map({g: k for k, g in enumerate(groups)}).to_numpy()
    pi = ((cdl['phi'] + 180) // 10).to_numpy(int)
    qi = ((cdl['psi'] + 180) // 10).to_numpy(int)
    G = {}
    for term, col in TERMS.items():
        g = np.full((len(groups), 36, 36), np.nan)
        g[gi, pi, qi] = cdl[col].to_numpy(float)
        G[term] = g
    return G, groups


# ------------------------------------------------------------------ per structure
def structure_slopes(df, G, groups, min_res):
    cls = cdl_class(df['res_name'].to_numpy(str), df['is_pro_np1'].to_numpy() == 1)
    gidx = {g: k for k, g in enumerate(groups)}
    gi = np.array([gidx.get(c, -1) for c in cls])
    ok = gi >= 0
    df = df.loc[ok].copy()
    gi = gi[ok]
    df['cls'] = cls[ok]
    pi, qi = nearest_node(df['phi_deg']), nearest_node(df['psi_deg'])
    out = {}
    for term in TERMS:
        df['t_' + term] = G[term][gi, pi, qi]
    for term in TERMS:
        sub = df[['pdb_id', 'cls', term, 't_' + term]].dropna()
        # remove each structure x class mean from both observed and target
        grp = sub.groupby(['pdb_id', 'cls'])
        do = sub[term] - grp[term].transform('mean')
        dc = sub['t_' + term] - grp['t_' + term].transform('mean')
        tmp = pd.DataFrame({'pdb_id': sub['pdb_id'], 'xy': do * dc, 'xx': dc * dc})
        agg = tmp.groupby('pdb_id').agg(xy=('xy', 'sum'), xx=('xx', 'sum'),
                                       n=('xx', 'size'))
        agg = agg[(agg['n'] >= min_res) & (agg['xx'] > 0)]
        out['b_' + term] = agg['xy'] / agg['xx']
        out['n_' + term] = agg['n']
    s = pd.DataFrame(out)
    s['b_composite'] = s[['b_' + t for t in PRIMARY]].mean(axis=1, skipna=False)
    return s


# ------------------------------------------------------------------ statistics
def ols(X, y):
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    return beta


def boot(fn, data, n_boot, seed):
    rng = np.random.default_rng(seed)
    est = fn(data)
    draws = []
    idx = np.arange(len(data))
    for _ in range(n_boot):
        try:
            draws.append(fn(data.iloc[rng.choice(idx, len(idx))]))
        except np.linalg.LinAlgError:
            continue
    draws = np.array(draws)
    lo, hi = np.nanpercentile(draws, [2.5, 97.5])
    p = 2 * min((draws <= 0).mean(), (draws >= 0).mean())
    return dict(estimate=float(est), ci95=[float(lo), float(hi)], boot_p_two_sided=float(p),
                n_boot=int(len(draws)))


def rdd_jump(d, y, cut, h, covar):
    w = d[(d['phenix_build'] - cut).abs() <= h]
    x = (w['phenix_build'] - cut).to_numpy(float)
    post = (x >= 0).astype(float)
    cols = [np.ones_like(x), post, x, x * post]
    if covar:
        cols.append(w['resolution'].to_numpy(float) - 1.8)
    return ols(np.column_stack(cols), w[y].to_numpy(float))[1]


def did_effect(d, y, covar):
    treat = (d['family'] == 'PHENIX').to_numpy(float)
    post = d['post'].to_numpy(float)
    cols = [np.ones_like(treat), treat, post, treat * post]
    if covar:
        cols.append(d['resolution'].to_numpy(float) - 1.8)
    return ols(np.column_stack(cols), d[y].to_numpy(float))[3]


def main(a):
    for path in (a.features, a.cdl_table, a.pdb_dir):
        if not path.exists():
            sys.exit(f'Input not found: {path}  (nothing was written)')
    if a.out.exists():
        sys.exit(f'Output folder already exists: {a.out}  (choose a new --out)')
    a.out.mkdir(parents=True)
    log = {'script_sha256': sha(__file__), 'args': {k: str(v) for k, v in vars(a).items()},
           'features_sha256': sha(a.features), 'cdl_sha256': sha(a.cdl_table),
           'primary_outcome': 'b_composite (mean of b over ' + ', '.join(PRIMARY) + ')',
           'started': datetime.now().isoformat(timespec='seconds')}
    print('Started; script', log['script_sha256'][:12], flush=True)

    need = ['pdb_id', 'chain', 'res_idx', 'res_name', 'phi_deg', 'psi_deg',
            'omega_measured_deg', 'is_pro_np1', *TERMS]
    head = list(pd.read_csv(a.features, nrows=0).columns)
    missing = [c for c in need if c not in head]
    if missing:
        sys.exit(f'Feature file lacks columns {missing}. Available: {head}')
    df = pd.read_csv(a.features, usecols=need, low_memory=False,
                     dtype={'pdb_id': str, 'chain': str, 'res_name': str})
    df['pdb_id'] = df['pdb_id'].str.strip().str.upper()
    for c in need[4:]:
        df[c] = pd.to_numeric(df[c], errors='coerce')
    n0 = len(df)
    dup = df.duplicated(['pdb_id', 'chain', 'res_idx'], keep=False)
    df = df[~dup]
    df = df[df['omega_measured_deg'].abs() > 150]
    df = df[np.isfinite(df['phi_deg']) & np.isfinite(df['psi_deg'])]
    # Robust per-term outlier guard (mixed-altloc rows reach ~40 deg off).
    for t in TERMS:
        med = df[t].median()
        mad = (df[t] - med).abs().median() * 1.4826
        df.loc[(df[t] - med).abs() > a.mad_cut * mad, t] = np.nan
    log['rows'] = dict(read=int(n0), duplicate_keys_dropped=int(dup.sum()), kept=int(len(df)))
    print('Rows', log['rows'], flush=True)

    G, groups = load_cdl(a.cdl_table)
    s = structure_slopes(df, G, groups, a.min_residues)
    print('Structures with slopes', len(s), flush=True)

    hdr_rows = []
    for i, pdb in enumerate(s.index):
        p = find_pdb(a.pdb_dir, pdb)
        h = dict(pdb_id=pdb, header_found=p is not None)
        if p is not None:
            h.update(parse_header(p))
        hdr_rows.append(h)
        if (i + 1) % 2000 == 0:
            print(f'  headers {i + 1}/{len(s)}', flush=True)
    H = pd.DataFrame(hdr_rows).set_index('pdb_id')
    H.to_csv(a.out / 'headers.tsv', sep='\t')
    d = s.join(H, how='inner')
    d['dep_date'] = pd.to_datetime(d['dep_date'], errors='coerce')
    d.to_csv(a.out / 'structure_scores.tsv', sep='\t')
    log['families'] = d['family'].value_counts(dropna=False).to_dict()
    log['phenix_with_build'] = int(d['phenix_build'].notna().sum())
    print('Families', log['families'], 'PHENIX with build', log['phenix_with_build'], flush=True)

    outcomes = ['b_composite'] + ['b_' + t for t in TERMS]
    res = {}

    # ---- 1. RDD on PHENIX build
    ph = d[(d['family'] == 'PHENIX') & d['phenix_build'].notna()
           & d['resolution'].notna()].copy()
    rdd = {}
    for y in outcomes:
        dy = ph[ph[y].notna()]
        for h in a.bandwidths:
            for covar in (False, True):
                w = dy[(dy['phenix_build'] - a.cut).abs() <= h]
                key = f'{y}|h={h}|resolution_covariate={covar}'
                nl, nr = int((w['phenix_build'] < a.cut).sum()), int((w['phenix_build'] >= a.cut).sum())
                if min(nl, nr) < 20:
                    rdd[key] = dict(skipped='fewer than 20 structures on one side', n_left=nl, n_right=nr)
                    continue
                r = boot(lambda x: rdd_jump(x, y, a.cut, h, covar), w, a.n_boot, a.seed)
                r.update(n_left=nl, n_right=nr)
                rdd[key] = r
        print('RDD done', y, flush=True)
    res['rdd_phenix_build'] = rdd

    # ---- 2. Break scan + placebo cutoffs (primary outcome only)
    y = 'b_composite'
    dy = ph[ph[y].notna()]
    scan = []
    lo_b, hi_b = np.percentile(dy['phenix_build'], [10, 90])
    for c in np.arange(int(lo_b), int(hi_b), a.scan_step):
        w = dy[(dy['phenix_build'] - c).abs() <= a.scan_bandwidth]
        if min((w['phenix_build'] < c).sum(), (w['phenix_build'] >= c).sum()) < 20:
            continue
        x = (w['phenix_build'] - c).to_numpy(float)
        post = (x >= 0).astype(float)
        X = np.column_stack([np.ones_like(x), post, x, x * post])
        beta = ols(X, w[y].to_numpy(float))
        rss1 = float(((w[y] - X @ beta) ** 2).sum())
        X0 = np.column_stack([np.ones_like(x), x])
        rss0 = float(((w[y] - X0 @ ols(X0, w[y].to_numpy(float))) ** 2).sum())
        scan.append(dict(cutoff=int(c), jump=float(beta[1]), rss_reduction=rss0 - rss1, n=len(w)))
    scan = pd.DataFrame(scan)
    scan.to_csv(a.out / 'break_scan.tsv', sep='\t', index=False)
    if len(scan):
        best = scan.loc[scan['rss_reduction'].idxmax()]
        res['break_scan'] = dict(best_cutoff=int(best['cutoff']), best_jump=float(best['jump']),
                                 prespecified_cutoff=a.cut, bandwidth=a.scan_bandwidth,
                                 note='Exploratory: location of the best single break; not a test.')
    placebo = {}
    for c in a.placebo_cuts:
        w = dy[(dy['phenix_build'] - c).abs() <= a.bandwidths[0]]
        if min((w['phenix_build'] < c).sum(), (w['phenix_build'] >= c).sum()) < 20:
            continue
        placebo[str(c)] = boot(lambda x: rdd_jump(x, y, c, a.bandwidths[0], True), w,
                               a.n_boot, a.seed)
    res['placebo_cutoffs'] = placebo

    # ---- 3. DiD: PHENIX vs REFMAC around the switch date
    first = ph[(ph['phenix_build'] >= a.cut) & ph['dep_date'].notna()]['dep_date']
    switch = first.quantile(0.05) if len(first) else pd.NaT
    res['switch_date_used'] = None if pd.isna(switch) else switch.date().isoformat()
    did, years = {}, None
    if not pd.isna(switch):
        win = pd.Timedelta(days=int(365.25 * a.window_years))
        dd = d[d['family'].isin(['PHENIX', 'REFMAC']) & d['dep_date'].notna()
               & d['resolution'].notna()
               & (d['dep_date'] >= switch - win) & (d['dep_date'] < switch + win)].copy()
        dd['post'] = dd['dep_date'] >= switch
        for y in outcomes:
            dy2 = dd[dd[y].notna()]
            for covar in (False, True):
                r = boot(lambda x: did_effect(x, y, covar), dy2, a.n_boot, a.seed)
                r.update(n={f'{f}_{"post" if q else "pre"}': int(v) for (f, q), v
                            in dy2.groupby(['family', 'post']).size().items()})
                did[f'{y}|resolution_covariate={covar}'] = r
        dd['year'] = dd['dep_date'].dt.year
        years = dd.groupby(['year', 'family'])['b_composite'].agg(['mean', 'count']).unstack('family')
        years.to_csv(a.out / 'event_study_by_year.tsv', sep='\t')
        # ---- 4. Placebo: REFMAC alone across the same date
        rf = dd[(dd['family'] == 'REFMAC') & dd['b_composite'].notna()].copy()
        rf['x'] = (rf['dep_date'] - switch).dt.days / 365.25

        def refmac_jump(x):
            post = (x['x'] >= 0).astype(float).to_numpy()
            xx = x['x'].to_numpy(float)
            X = np.column_stack([np.ones_like(xx), post, xx, xx * post,
                                 x['resolution'].to_numpy(float) - 1.8])
            return ols(X, x['b_composite'].to_numpy(float))[1]
        if len(rf) >= 40:
            res['placebo_refmac_same_date'] = boot(refmac_jump, rf, a.n_boot, a.seed)
    res['did_phenix_vs_refmac'] = did

    log['finished'] = datetime.now().isoformat(timespec='seconds')
    (a.out / 'RESULTS.json').write_text(json.dumps(dict(log=log, results=res), indent=2, default=str) + '\n')

    # ---- figure (optional)
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
        dy = ph[ph['b_composite'].notna()]
        bins = np.arange(dy['phenix_build'].min() // 100 * 100, dy['phenix_build'].max() + 100, 100)
        mid = dy.groupby(pd.cut(dy['phenix_build'], bins), observed=True)['b_composite'].agg(['mean', 'count'])
        mid = mid[mid['count'] >= 10]
        xs = [iv.mid for iv in mid.index]
        ax[0].scatter(xs, mid['mean'], s=np.clip(mid['count'], 10, 200), color='#24719C')
        ax[0].axvline(a.cut, ls='--', color='gray')
        ax[0].set_xlabel('PHENIX build'); ax[0].set_ylabel('CDL-shape slope b (composite)')
        ax[0].set_title('A  Deposits vs PHENIX build (100-build bins)', loc='left')
        if years is not None:
            for fam, col in (('PHENIX', '#24719C'), ('REFMAC', '#B75D31')):
                if ('mean', fam) in years.columns:
                    ax[1].plot(years.index, years[('mean', fam)], marker='o', color=col, label=fam)
            ax[1].axvline(switch.year + switch.dayofyear / 365.25, ls='--', color='gray')
            ax[1].legend(frameon=False); ax[1].set_xlabel('Deposition year')
            ax[1].set_title('B  PHENIX vs REFMAC by year', loc='left')
        for x in ax:
            x.spines[['top', 'right']].set_visible(False)
        fig.tight_layout()
        fig.savefig(a.out / 'rdd_did_overview.png', dpi=200)
    except Exception as e:  # figure is optional
        print('Figure skipped:', e)

    # ---- console summary
    print('\n=== PRIMARY (b_composite) ===')
    for k, v in rdd.items():
        if k.startswith('b_composite|'):
            print('RDD', k.split('|', 1)[1], {kk: v.get(kk) for kk in ('estimate', 'ci95', 'n_left', 'n_right', 'skipped')})
    for k, v in did.items():
        if k.startswith('b_composite|'):
            print('DiD', k.split('|', 1)[1], {kk: v.get(kk) for kk in ('estimate', 'ci95')})
    print('Switch date used', res['switch_date_used'])
    print('Break scan', res.get('break_scan'))
    print('REFMAC placebo', res.get('placebo_refmac_same_date'))
    print('Done ->', a.out)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--features', type=Path, required=True)
    p.add_argument('--cdl-table', type=Path, required=True)
    p.add_argument('--pdb-dir', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--cut', type=int, default=2155, help='PHENIX build where CDL became default')
    p.add_argument('--bandwidths', type=int, nargs='+', default=[400, 700, 1100])
    p.add_argument('--scan-bandwidth', type=int, default=500)
    p.add_argument('--scan-step', type=int, default=25)
    p.add_argument('--placebo-cuts', type=int, nargs='+', default=[1700, 2600, 3000])
    p.add_argument('--window-years', type=float, default=3.0)
    p.add_argument('--min-residues', type=int, default=40)
    p.add_argument('--mad-cut', type=float, default=8.0)
    p.add_argument('--n-boot', type=int, default=1000)
    p.add_argument('--seed', type=int, default=20261109)
    main(p.parse_args())
