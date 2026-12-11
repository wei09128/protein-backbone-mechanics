"""
Diagnostics for the umbrella corner contrast C (TC-S12 / TC-P12). Reads win_*.npz from gpu_umbrella.py;
does not write into the run folder. Works on a run in progress (only complete corners are used).

For each region with all 4 corners complete:
  base       : cubic fit over +/-8 deg (same estimator as analyze_umbrella.py), C and block-bootstrap SE
  sensitivity: C for fit degree {2,3,4} x half-width {5,8}
  half-split : C from the first vs second half of every window
  overlap    : per-window mean residual from the pooled fit, z = mean / batch-means SE
  projection : SE of C at 5 ns per window = SE(10 ns) * sqrt(2)
Gates (frozen before the first run; LOG 2026-12-03):
  G1 sensitivity  max |C(deg,half) - C(base)| <= max(2*SE, 0.01 deg)
  G2 half-split   |C1 - C2| <= 2*sqrt(SE1^2 + SE2^2)
  G3 overlap      all |z| <= 3 and mean z^2 <= 2
  G4 run length   if G1-G3 pass and projected SE(5 ns) <= 0.01 deg, remaining systems may use 5 ns
Usage: python -I umbrella_diagnostics.py runs/ff14sb_tip3p --out diag_ff14sb_tip3p
"""
import argparse, glob, os, numpy as np, pandas as pd

CENTERS = {'alpha': (-60.0, -40.0), 'beta': (-120.0, 130.0), 'ppii': (-75.0, 145.0)}
CORNERS = [(10, 10, +1), (10, -10, -1), (-10, 10, -1), (-10, -10, +1)]
NWIN = 9


def wrap(x):
    return (np.asarray(x) + 180.0) % 360.0 - 180.0


def powers(deg):
    return [(a, b) for t in range(deg + 1) for a in range(t + 1) for b in [t - a]]


def design(dp, ds, P):
    return np.column_stack([dp ** a * ds ** b for a, b in P])


def pooled(sel, pc, sc, half):
    dp = np.concatenate([wrap(w['phi'][i] - pc) for w, i in sel])
    ds = np.concatenate([wrap(w['psi'][i] - sc) for w, i in sel])
    t = np.concatenate([w['tau'][i] for w, i in sel])
    m = (np.abs(dp) <= half) & (np.abs(ds) <= half)
    return dp[m], ds[m], t[m]


def corner_fit(sel, pc, sc, deg, half):
    P = powers(deg)
    dp, ds, t = pooled(sel, pc, sc, half)
    c, *_ = np.linalg.lstsq(design(dp, ds, P), t, rcond=None)
    return c, (dp, ds, t, P)


def boot_corner(ws, idx_of, pc, sc, deg, half, bl, B, rng):
    out = np.empty(B)
    for b in range(B):
        sel = []
        for w in ws:
            idx = idx_of(w)
            n = len(idx); nb = max(1, n // bl)
            st = rng.integers(0, max(1, n - bl + 1), nb)
            sel.append((w, idx[np.concatenate([np.arange(s, min(s + bl, n)) for s in st])]))
        out[b] = corner_fit(sel, pc, sc, deg, half)[0][0]
    return out


def load(run):
    W = []
    for f in sorted(glob.glob(os.path.join(run, 'win_*.npz'))):
        try:
            d = dict(np.load(f))
            if len(d['tau']) > 0:
                W.append(d)
        except Exception as e:          # a window still being written
            print(f'skip {os.path.basename(f)}: {e}')
    return W


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('run')
    ap.add_argument('--out', required=True)
    ap.add_argument('--B', type=int, default=300)
    ap.add_argument('--block_ps', type=float, default=50.0)
    ap.add_argument('--seed', type=int, default=20261203)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    rng = np.random.default_rng(a.seed)
    W = load(a.run)
    print(f'{len(W)} complete windows in {a.run}')
    summ, sens_rows, ov_rows = [], [], []
    for reg, (p0, s0) in CENTERS.items():
        groups = []
        for cp, cs, sg in CORNERS:
            ws = [w for w in W if str(w['region']) == reg and int(w['corner_phi']) == cp and int(w['corner_psi']) == cs]
            groups.append((cp, cs, sg, ws))
        nwin = [len(g[3]) for g in groups]
        if min(nwin) < NWIN:
            print(f'{reg}: windows per corner {nwin} -> skipped (needs {NWIN} each)')
            continue
        bl = max(1, int(round(a.block_ps / float(groups[0][3][0]['save_ps']))))
        ns = len(groups[0][3][0]['tau']) * float(groups[0][3][0]['save_ps']) / 1000
        allidx = lambda w: np.arange(len(w['tau']))
        firsth = lambda w: np.arange(len(w['tau']) // 2)
        secondh = lambda w: np.arange(len(w['tau']) // 2, len(w['tau']))

        def contrast(idx_of, deg=3, half=8.0, B=a.B):
            C, Cb, ntot = 0.0, np.zeros(B), 0
            for cp, cs, sg, ws in groups:
                pc, sc = p0 + cp, s0 + cs
                c, (dp, ds, t, P) = corner_fit([(w, idx_of(w)) for w in ws], pc, sc, deg, half)
                C += sg * c[0] / 4; ntot += len(t)
                if B:
                    Cb += sg * boot_corner(ws, idx_of, pc, sc, deg, half, bl, B, rng) / 4
            return C, (np.std(Cb) if B else np.nan), ntot

        C0, se0, n0 = contrast(allidx)
        # G1 sensitivity
        dmax = 0.0
        for deg in (2, 3, 4):
            for half in (5.0, 8.0):
                C, _, n = contrast(allidx, deg, half, B=0)
                sens_rows.append(dict(region=reg, deg=deg, half=half, C=C, dC=C - C0, n=n))
                dmax = max(dmax, abs(C - C0))
        g1 = dmax <= max(2 * se0, 0.01)
        # G2 half-split
        C1, se1, _ = contrast(firsth, B=a.B // 2)
        C2, se2, _ = contrast(secondh, B=a.B // 2)
        g2 = abs(C1 - C2) <= 2 * np.hypot(se1, se2)
        # G3 overlap: per-window mean residual from the pooled base fit
        zs = []
        for cp, cs, sg, ws in groups:
            pc, sc = p0 + cp, s0 + cs
            c, (_, _, _, P) = corner_fit([(w, allidx(w)) for w in ws], pc, sc, 3, 8.0)
            for w in ws:
                dp = wrap(w['phi'] - pc); ds = wrap(w['psi'] - sc)
                m = (np.abs(dp) <= 8.0) & (np.abs(ds) <= 8.0)
                r = w['tau'] - design(dp, ds, P) @ c
                r = np.where(m, r, np.nan)
                nb = len(r) // bl
                bm = np.array([np.nanmean(r[i * bl:(i + 1) * bl]) for i in range(nb)])
                bm = bm[np.isfinite(bm)]
                se = np.std(bm, ddof=1) / np.sqrt(len(bm)) if len(bm) > 2 else np.nan
                z = np.nanmean(r) / se if se > 0 else np.nan
                zs.append(z)
                ov_rows.append(dict(region=reg, corner=f'{cp}_{cs}', dphi=float(w['dphi']), dpsi=float(w['dpsi']),
                                    in_box=int(m.sum()), mean_resid=np.nanmean(r), se=se, z=z,
                                    phi_mean=float(np.mean(w['phi'])), phi_sd=float(np.std(w['phi'])),
                                    psi_mean=float(np.mean(w['psi'])), psi_sd=float(np.std(w['psi']))))
        zs = np.array(zs)
        g3 = bool(np.nanmax(np.abs(zs)) <= 3 and np.nanmean(zs ** 2) <= 2)
        se5 = se0 * np.sqrt(ns / 5.0)          # SE at 5 ns per window, from block-bootstrap SE at ns
        g4 = bool(g1 and g2 and g3 and se5 <= 0.01)
        summ.append(dict(region=reg, ns_per_window=ns, n_frames=n0, C=C0, se=se0,
                         G1_max_dC=dmax, G1=g1, C_first=C1, se_first=se1, C_second=C2, se_second=se2, G2=g2,
                         G3_max_absz=float(np.nanmax(np.abs(zs))), G3_mean_z2=float(np.nanmean(zs ** 2)), G3=g3,
                         se_proj_5ns=se5, G4_cut_to_5ns=g4))
    pd.DataFrame(summ).to_csv(os.path.join(a.out, 'summary.csv'), index=False)
    pd.DataFrame(sens_rows).to_csv(os.path.join(a.out, 'sensitivity.csv'), index=False)
    pd.DataFrame(ov_rows).to_csv(os.path.join(a.out, 'overlap_windows.csv'), index=False)
    if summ:
        pd.set_option('display.width', 200)
        print(pd.DataFrame(summ).round(4).T.to_string(header=False))
        print('\nsensitivity (dC vs deg3/half8):')
        print(pd.DataFrame(sens_rows).pivot_table(index=['region', 'deg'], columns='half', values='dC').round(4).to_string())
        ov = pd.DataFrame(ov_rows)
        print('\nworst 5 windows by |z|:')
        print(ov.reindex(ov.z.abs().sort_values(ascending=False).index).head(5).round(3).to_string(index=False))
    print(f'\nwrote {a.out}/summary.csv, sensitivity.csv, overlap_windows.csv')


if __name__ == '__main__':
    main()
