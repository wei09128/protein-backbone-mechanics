"""
Conditional mean <tau | phi, psi> from umbrella windows (gpu_umbrella.py output).

The bias acts only on (phi, psi), so p(tau | phi, psi) is unbiased in every window and samples can be
pooled without reweighting. For each matched corner, samples from its windows inside +/-HALF deg of the
corner are fitted with a polynomial in (dphi, dpsi) of total degree DEG by least squares.
Uncertainty: moving-block bootstrap within each window (blocks of --block_ps), refitting each time.
Optional: --pmf writes an MBAR free-energy surface per corner (needs pymbar).

Writes <run>/fit.json (consumed by matched_residues.py md:<run>/fit.json),
<run>/corner_contrasts.csv (model contrast at the exact corners, with bootstrap SE).
"""
import argparse, glob, json, os, numpy as np, pandas as pd

CENTERS = {'alpha': (-60.0, -40.0), 'beta': (-120.0, 130.0), 'ppii': (-75.0, 145.0)}
CORNERS = [(10, 10, +1), (10, -10, -1), (-10, 10, -1), (-10, -10, +1)]


def wrap(x):
    return (np.asarray(x) + 180.0) % 360.0 - 180.0


def powers(deg):
    return [(a, b) for t in range(deg + 1) for a in range(t + 1) for b in [t - a]]


def fit(dp, ds, tau, P):
    X = np.column_stack([dp ** a * ds ** b for a, b in P])
    c, *_ = np.linalg.lstsq(X, tau, rcond=None)
    return c


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('run')
    ap.add_argument('--deg', type=int, default=3)
    ap.add_argument('--half', type=float, default=8.0)
    ap.add_argument('--B', type=int, default=500)
    ap.add_argument('--block_ps', type=float, default=50.0)
    ap.add_argument('--pmf', action='store_true')
    a = ap.parse_args()
    files = sorted(glob.glob(os.path.join(a.run, 'win_*.npz')))
    W = [dict(np.load(f)) for f in files]
    P = powers(a.deg)
    rng = np.random.default_rng(20261201)
    fits, rows, boot = {}, [], {}
    for reg, (p0, s0) in CENTERS.items():
        for cp, cs, _ in CORNERS:
            key = f'{reg}_{cp}_{cs}'
            pc, sc = p0 + cp, s0 + cs
            ws = [w for w in W if str(w['region']) == reg and int(w['corner_phi']) == cp and int(w['corner_psi']) == cs]
            if not ws:
                continue
            def pooled(sel):
                dp = np.concatenate([wrap(w['phi'][i] - pc) for w, i in sel])
                ds = np.concatenate([wrap(w['psi'][i] - sc) for w, i in sel])
                t = np.concatenate([w['tau'][i] for w, i in sel])
                m = (np.abs(dp) <= a.half) & (np.abs(ds) <= a.half)
                return dp[m], ds[m], t[m]
            full = [(w, np.arange(len(w['tau']))) for w in ws]
            dp, ds, t = pooled(full)
            c = fit(dp, ds, t, P)
            fits[key] = dict(phi_c=pc, psi_c=sc, powers=P, coef=c.tolist(), n=int(len(t)),
                             n_windows=len(ws), rmse=float(np.sqrt(np.mean((t - np.column_stack(
                                 [dp ** i * ds ** j for i, j in P]) @ c) ** 2))))
            bl = max(1, int(round(a.block_ps / float(ws[0]['save_ps']))))
            bc = []
            for _ in range(a.B):
                sel = []
                for w in ws:
                    n = len(w['tau']); nb = max(1, n // bl)
                    starts = rng.integers(0, n - bl + 1, nb)
                    sel.append((w, np.concatenate([np.arange(s, s + bl) for s in starts])))
                bc.append(fit(*pooled(sel), P)[0])        # coefficient 0 = tau at the exact corner
            boot[key] = np.array(bc)
            rows.append(dict(corner=key, tau_corner=c[0], se=np.std(bc), n=len(t), windows=len(ws)))
    json.dump(fits, open(os.path.join(a.run, 'fit.json'), 'w'), indent=1)
    cc = []
    for reg in CENTERS:
        ks = [f'{reg}_{cp}_{cs}' for cp, cs, _ in CORNERS]
        if not all(k in fits for k in ks):
            continue
        sg = np.array([s for _, _, s in CORNERS])
        C = sum(sg[i] * fits[k]['coef'][0] for i, k in enumerate(ks)) / 4
        Cb = sum(sg[i] * boot[k] for i, k in enumerate(ks)) / 4
        cc.append(dict(region=reg, corner_contrast=C, se=np.std(Cb), lo=np.percentile(Cb, 2.5), hi=np.percentile(Cb, 97.5)))
    pd.DataFrame(rows).to_csv(os.path.join(a.run, 'corner_tau.csv'), index=False)
    pd.DataFrame(cc).to_csv(os.path.join(a.run, 'corner_contrasts.csv'), index=False)
    print(pd.DataFrame(cc).round(4).to_string(index=False))
    if a.pmf:
        from pymbar import MBAR
        kT = 0.0083144626 * 300.0
        for reg, (p0, s0) in CENTERS.items():
            ws = [w for w in W if str(w['region']) == reg]
            if not ws:
                continue
            phi = np.concatenate([w['phi'] for w in ws]); psi = np.concatenate([w['psi'] for w in ws])
            N = np.array([len(w['phi']) for w in ws])
            u = np.array([w['k'] * (2 - np.cos(np.radians(phi - w['phi0'])) - np.cos(np.radians(psi - w['psi0']))) / kT for w in ws])
            mb = MBAR(u, N)
            edges_p = np.arange(phi.min(), phi.max() + 1, 1.0); edges_s = np.arange(psi.min(), psi.max() + 1, 1.0)
            ip = np.digitize(phi, edges_p); is_ = np.digitize(psi, edges_s)
            bins = ip * 10000 + is_
            res = mb.compute_free_energy_surface if hasattr(mb, 'compute_free_energy_surface') else None
            w0 = mb.weights()[:, 0] if hasattr(mb, 'weights') else mb.W_nk[:, 0]
            df = pd.DataFrame(dict(bin=bins, w=w0)).groupby('bin').w.sum()
            F = -kT * np.log(df / df.sum())
            F.to_csv(os.path.join(a.run, f'pmf_{reg}.csv'))


if __name__ == '__main__':
    main()
