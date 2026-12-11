#!/usr/bin/env python3
"""TC-S15 analysis of an external cohort (R2.2), frozen models only; nothing refitted.
Input: residues.csv.gz from r22_cohorts.py (unit, entry, entity, chain, resnum, resname, phi, psi, tau, bval).
1. Gain: frozen additive (K = 12) and joint (K = 6) Fourier models (D011, Table_S_Fourier_coefficients.csv) on every
   residue; per-residue gain = (tau - additive)^2 - (tau - joint)^2; mean per unit, units weighted equally;
   unit bootstrap (B = 2000) percentile interval. Atlas reference: equal-PDB test gain 0.10605 deg^2 (D035).
2. Matched alanine contrasts vs ff14SB vacuum (D012 nodes, bilinear), +/-5 half-open windows, per-unit means then
   equal-unit average; residual = cohort - model; unit bootstrap (B = 2000). Only regions whose four corners all
   have >= 50 residues and >= 20 units; others reported as unsupported.
Options: --plddt CUT keeps residues with bval > CUT (AFDB); --validate-atlas reproduces the atlas test gain.
Usage: python -I r22_analyze.py residues.csv.gz --name em [--plddt 90] [--B 2000]"""
import argparse, os, re, sys, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, '..', 'results')
sys.path.insert(0, HERE)
from matched_stats import contrasts, bootstrap
from matched_residues import grid_predictor, CENTERS, CORNERS, wrap

TERM = re.compile(r'(sin|cos)\((\d+)(phi|psi)\)')


def fourier(model):
    t = pd.read_csv(os.path.join(RES, 'Table_S_Fourier_coefficients.csv'))
    t = t[t.model == model]
    b0 = float(t[t.term == 'intercept'].coefficient_deg.iloc[0])
    terms = [([(f, int(k), v) for f, k, v in TERM.findall(r.term)], r.coefficient_deg) for r in t.itertuples() if r.term != 'intercept']

    def f(phi, psi):
        p, s = np.radians(phi), np.radians(psi); y = np.full(len(p), b0)
        for facs, c in terms:
            v = np.ones(len(p))
            for fn, k, var in facs:
                x = k * (p if var == 'phi' else s)
                v = v * (np.sin(x) if fn == 'sin' else np.cos(x))
            y += c * v
        return y
    return f


def gain(df, unit, B, rng):
    add, joi = fourier('additive'), fourier('joint')
    g = (df.tau - add(df.phi.values, df.psi.values)) ** 2 - (df.tau - joi(df.phi.values, df.psi.values)) ** 2
    pu = pd.Series(g.values).groupby(df[unit].values).mean()
    boots = [pu.values[rng.integers(0, len(pu), len(pu))].mean() for _ in range(B)]
    return pu.mean(), np.percentile(boots, [2.5, 97.5]), len(pu), len(df)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('residues'); ap.add_argument('--name', required=True)
    ap.add_argument('--plddt', type=float); ap.add_argument('--B', type=int, default=2000)
    ap.add_argument('--validate-atlas', action='store_true')
    ap.add_argument('--out', default='.')
    a = ap.parse_args()
    rng = np.random.default_rng(20261203)
    df = pd.read_csv(a.residues)
    if a.validate_atlas:
        part = pd.read_csv(os.path.join(RES, 'partition_v1_60_20_20.csv'))
        df = df[df.pdb_id.isin(part[part.split == 'test'].pdb_id)].rename(columns={'pdb_id': 'unit'})
    if a.plddt is not None:
        df = df[df.bval > a.plddt]
    df = df.dropna(subset=['phi', 'psi', 'tau'])
    G, ci, nu, nr = gain(df, 'unit', a.B, rng)
    print(f'{a.name}: gain (joint vs additive, equal-unit) {G:.4f} deg^2 [{ci[0]:.4f}, {ci[1]:.4f}]  units {nu}  residues {nr}'
          f'   (atlas test: 0.10605)')
    if a.validate_atlas:
        return
    ala = df[df.resname == 'ALA'].copy()
    pred = grid_predictor(os.path.join(RES, 'matched_nodes_ff14sb_vac.csv'))
    rows, sup = [], {}
    for reg, (p0, s0) in CENTERS.items():
        for op, os_ in CORNERS:
            dp = wrap(ala.phi.values - (p0 + op)); ds = wrap(ala.psi.values - (s0 + os_))
            w = ala[(dp >= -5) & (dp < 5) & (ds >= -5) & (ds < 5)].copy()
            sup[(reg, op, os_)] = (len(w), w.unit.nunique())
            if len(w):
                w['pred'] = pred(reg, op, os_, w.phi.values, w.psi.values)
                g = w.groupby('unit').agg(observed_tau_deg=('tau', 'mean'), predicted_tau_deg=('pred', 'mean'), n=('tau', 'size')).reset_index()
                g['region'] = reg; g['offset_phi'] = op; g['offset_psi'] = os_
                rows.append(g)
    d = pd.concat(rows, ignore_index=True).rename(columns={'unit': 'pdb_id'})
    out = []
    for reg in CENTERS:
        cells = [sup[(reg, op, os_)] for op, os_ in CORNERS]
        ok = all(n >= 50 and u >= 20 for n, u in cells)
        rec = dict(cohort=a.name, region=reg, corners_res_units=str(cells), supported=ok)
        if ok:
            dr = d[d.region == reg]
            c = contrasts(dr)[reg]; ci_r = bootstrap(dr, B=a.B)[reg]
            rec.update(cohort_contrast=c['observed_tau_deg'], model_contrast=c['predicted_tau_deg'],
                       residual=c['observed_tau_deg'] - c['predicted_tau_deg'], lo=ci_r[0], hi=ci_r[1])
        out.append(rec)
    s = pd.DataFrame(out)
    s.insert(1, 'gain', G); s.insert(2, 'gain_lo', ci[0]); s.insert(3, 'gain_hi', ci[1])
    fn = os.path.join(a.out, f'r22_{a.name}_summary.csv'); s.to_csv(fn, index=False)
    d.to_csv(os.path.join(a.out, f'r22_{a.name}_unitmeans.csv'), index=False)
    pd.set_option('display.width', 220)
    print(s.round(4).to_string(index=False)); print('->', fn)


if __name__ == '__main__':
    main()
