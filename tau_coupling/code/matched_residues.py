"""
Sampling-matched contrasts for any peptide model, from per-residue alanine phi/psi/tau.

Predictors
  grid:<csv>  minimized model: matched_nodes_<model>.csv (5x5 nodes at 2.5 deg per corner) -> bilinear
  md:<dir>    umbrella MD: analyze_umbrella.py fit (local polynomial per corner) -> evaluated at residues

Usage
  python matched_residues.py --atlas atlas.csv.gz --model grid:out/matched_nodes_ff14sb_gbn2.csv --name ff14sb_gbn2
  python matched_residues.py --atlas atlas.csv.gz --model md:runs/ff14sb_tip3p/fit.json --name ff14sb_tip3p
Writes out/matched_<name>_pdbmeans.csv and out/matched_<name>_summary.csv with all sensitivity strata.
"""
import argparse, json, os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # -I drops the script dir; was a sandbox path
from matched_stats import contrasts, bootstrap

CENTERS = {'alpha': (-60.0, -40.0), 'beta': (-120.0, 130.0), 'ppii': (-75.0, 145.0)}
CORNERS = [(10, 10), (10, -10), (-10, 10), (-10, -10)]


def wrap(x):
    return (np.asarray(x) + 180.0) % 360.0 - 180.0


def grid_predictor(csv):
    n = pd.read_csv(csv)
    n = n[n.kind == 'grid']
    tab = {}
    for (reg, op, os_), g in n.groupby(['region', 'offset_phi', 'offset_psi']):
        T = np.full((5, 5), np.nan)
        for r in g.itertuples():
            T[r.i, r.j] = r.tau
        p0 = g.target_phi.min(); s0 = g.target_psi.min()
        tab[(reg, op, os_)] = (p0, s0, T)

    def f(reg, op, os_, phi, psi):
        p0, s0, T = tab[(reg, op, os_)]
        x = np.clip((wrap(phi - p0)) / 2.5, 0, 4 - 1e-9); y = np.clip((wrap(psi - s0)) / 2.5, 0, 4 - 1e-9)
        i = np.floor(x).astype(int); j = np.floor(y).astype(int); fx = x - i; fy = y - j
        return ((1 - fx) * (1 - fy) * T[i, j] + fx * (1 - fy) * T[i + 1, j]
                + (1 - fx) * fy * T[i, j + 1] + fx * fy * T[i + 1, j + 1])
    return f


def md_predictor(fitjson):
    F = json.load(open(fitjson))

    def f(reg, op, os_, phi, psi):
        e = F[f'{reg}_{op}_{os_}']
        dp = wrap(phi - e['phi_c']); ds = wrap(psi - e['psi_c'])
        X = np.column_stack([dp ** a * ds ** b for a, b in e['powers']])
        return X @ np.array(e['coef'])
    return f


def per_pdb(atlas, pred, half=5.0):
    rows = []
    for reg, (p0, s0) in CENTERS.items():
        for op, os_ in CORNERS:
            cp, cs = p0 + op, s0 + os_
            dp = wrap(atlas.phi.values - cp); ds = wrap(atlas.psi.values - cs)
            m = (dp >= -half) & (dp < half) & (ds >= -half) & (ds < half)
            w = atlas[m].copy()
            w['pred'] = pred(reg, op, os_, w.phi.values, w.psi.values)
            g = w.groupby('pdb_id').agg(observed_tau_deg=('tau', 'mean'), predicted_tau_deg=('pred', 'mean'),
                                        n=('tau', 'size'), resolution=('resolution', 'first'),
                                        software=('refinement_software', 'first')).reset_index()
            g['region'] = reg; g['offset_phi'] = op; g['offset_psi'] = os_
            g.attrs = {}
            rows.append((g, len(w), w.pdb_id.nunique()))
    support = {(g.region.iloc[0], g.offset_phi.iloc[0], g.offset_psi.iloc[0]): (n, k) for g, n, k in rows}
    return pd.concat([g for g, _, _ in rows], ignore_index=True), support


def summarize(d, label, B):
    c = contrasts(d); ci = bootstrap(d, B=B)
    return [dict(stratum=label, region=r, protein=c[r]['observed_tau_deg'], model_contrast=c[r]['predicted_tau_deg'],
                 residual=c[r]['observed_tau_deg'] - c[r]['predicted_tau_deg'],
                 lo=ci[r][0], hi=ci[r][1]) for r in c]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--atlas', required=True)
    ap.add_argument('--model', required=True)
    ap.add_argument('--name', required=True)
    ap.add_argument('--B', type=int, default=2000)
    ap.add_argument('--outdir', default='out')
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    at = pd.read_csv(a.atlas)
    at = at[at.resname == 'ALA'].copy() if 'resname' in at else at
    kind, path = a.model.split(':', 1)
    pred = grid_predictor(path) if kind == 'grid' else md_predictor(path)
    out = []
    d5, sup = per_pdb(at, pred, 5.0)
    bad = {k: v for k, v in sup.items() if v[0] < 50 or v[1] < 20}
    if bad:
        print('WARNING support rule failed:', bad)
    d5.to_csv(os.path.join(a.outdir, f'matched_{a.name}_pdbmeans.csv'), index=False)
    out += summarize(d5, 'All (+/-5)', a.B)
    sw = d5.software.astype(str).str.upper()
    out += summarize(d5[d5.resolution <= 1.5], '<=1.5 A', a.B)
    out += summarize(d5[(d5.resolution > 1.5) & (d5.resolution <= 2.0)], '>1.5-2.0 A', a.B)
    out += summarize(d5[sw.str.contains('PHENIX')], 'PHENIX', a.B)
    out += summarize(d5[sw.str.contains('REFMAC')], 'REFMAC', a.B)
    d3, _ = per_pdb(at, pred, 3.0)
    out += summarize(d3, '+/-3 window', a.B)
    s = pd.DataFrame(out); s.insert(0, 'model', a.name)
    s.to_csv(os.path.join(a.outdir, f'matched_{a.name}_summary.csv'), index=False)
    print(s.round(4).to_string(index=False))


if __name__ == '__main__':
    main()
