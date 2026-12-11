"""Descriptive follow-up to the G1 failure (LOG 2026-12-03): for each fit variant (degree 2/3/4 x half-width 5/8)
report C with its own block-bootstrap SE, frames in the box, phi/psi coverage, design conditioning, and the
per-corner tau at the exact corner. G1 stays FAILED whatever this shows; the primary estimate stays deg 3 / half 8.
Question: is the deg-4 / half-5 departure within that variant's own noise (sparse support) or a stable shift
(local curvature the cubic over +/-8 misses)?
Usage: python -I umbrella_variant_support.py runs/ff14sb_tip3p --region alpha --out diag_ff14sb_tip3p_interim"""
import argparse, os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # -I drops the script dir
import umbrella_diagnostics as U


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('run'); ap.add_argument('--region', default='alpha'); ap.add_argument('--out', required=True)
    ap.add_argument('--B', type=int, default=200); ap.add_argument('--block_ps', type=float, default=50.0)
    a = ap.parse_args()
    rng = np.random.default_rng(20261203)
    W = U.load(a.run); p0, s0 = U.CENTERS[a.region]
    groups = [(cp, cs, sg, [w for w in W if str(w['region']) == a.region and int(w['corner_phi']) == cp
                            and int(w['corner_psi']) == cs]) for cp, cs, sg in U.CORNERS]
    assert all(len(g[3]) == U.NWIN for g in groups), [len(g[3]) for g in groups]
    bl = max(1, int(round(a.block_ps / float(groups[0][3][0]['save_ps']))))
    allidx = lambda w: np.arange(len(w['tau']))
    rows, crows = [], []
    for deg in (2, 3, 4):
        for half in (5.0, 8.0):
            C, Cb, cov, cond, n = 0.0, np.zeros(a.B), [], [], 0
            for cp, cs, sg, ws in groups:
                pc, sc = p0 + cp, s0 + cs
                c, (dp, ds, t, P) = U.corner_fit([(w, allidx(w)) for w in ws], pc, sc, deg, half)
                b = U.boot_corner(ws, allidx, pc, sc, deg, half, bl, a.B, rng)
                C += sg * c[0] / 4; Cb += sg * b / 4; n += len(t)
                H, _, _ = np.histogram2d(dp, ds, bins=int(2 * half), range=[[-half, half], [-half, half]])
                cov.append(np.mean(H >= 50)); cond.append(np.linalg.cond(U.design(dp / half, ds / half, P)))
                near = (np.abs(dp) <= 1) & (np.abs(ds) <= 1)
                crows.append(dict(deg=deg, half=half, corner=f'{cp}_{cs}', tau_corner=c[0], se=np.std(b),
                                  n_box=len(t), n_within_1deg=int(near.sum())))
            rows.append(dict(deg=deg, half=half, n_params=len(P), C=C, se_own=np.std(Cb), n_frames=n,
                             coverage_1deg_cells_ge50=np.mean(cov), max_cond_scaled=max(cond)))
    df = pd.DataFrame(rows)
    base = df[(df.deg == 3) & (df.half == 8.0)].iloc[0]
    df['dC'] = df.C - base.C
    df['z_vs_base'] = df.dC / np.sqrt(df.se_own ** 2 + base.se_own ** 2)   # ignores the positive covariance: conservative
    df.to_csv(os.path.join(a.out, 'variant_support.csv'), index=False)
    pd.DataFrame(crows).to_csv(os.path.join(a.out, 'variant_corners.csv'), index=False)
    pd.set_option('display.width', 200)
    print(df.round(4).to_string(index=False))
    print('\nper-corner tau at the exact corner (deg 3/half 8 vs deg 4/half 5):')
    cr = pd.DataFrame(crows)
    print(cr[((cr.deg == 3) & (cr.half == 8)) | ((cr.deg == 4) & (cr.half == 5))].round(4).to_string(index=False))


if __name__ == '__main__':
    main()
