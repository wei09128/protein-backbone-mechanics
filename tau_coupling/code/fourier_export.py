import numpy as np, pandas as pd
R = "/home/claude/p3pkg/source_data/x/RETURN_TO_CHAT(20261007-182254)"
def basis(phi, psi, K, joint):
    p, s = np.radians(phi), np.radians(psi); cols, names = [], []
    for k in range(1, K+1):
        for f, fn in ((np.sin,'sin'), (np.cos,'cos')):
            cols.append(f(k*p)); names.append(f'{fn}({k}phi)')
    for k in range(1, K+1):
        for f, fn in ((np.sin,'sin'), (np.cos,'cos')):
            cols.append(f(k*s)); names.append(f'{fn}({k}psi)')
    if joint:
        for i in range(1, K+1):
            for fi, ni in ((np.sin,'sin'), (np.cos,'cos')):
                for j in range(1, K+1):
                    for fj, nj in ((np.sin,'sin'), (np.cos,'cos')):
                        cols.append(fi(i*p)*fj(j*s)); names.append(f'{ni}({i}phi)*{nj}({j}psi)')
    return np.column_stack(cols), names
out = []
if __name__ == '__main__':
    m = pd.read_csv(f'{R}/maps.csv'); m = m[m.additive.notna() & m.joint.notna()]
    for model, K, joint in (('additive', 12, False), ('joint', 6, True)):
        B, names = basis(m.phi.values, m.psi.values, K, joint)
        A = np.column_stack([np.ones(len(B)), B])
        x, *_ = np.linalg.lstsq(A, m[model].values, rcond=None)
        res = m[model].values - A @ x
        z = np.load(f'{R}/{model}_model.npz')
        print(model, 'n_coef', B.shape[1], 'rank', np.linalg.matrix_rank(A), 'n_points', len(A),
              'max |residual| deg', np.abs(res).max(), 'archived intercept', float(z['intercept']), 'recovered', x[0],
              '| sorted-abs coef match', np.allclose(np.sort(np.abs(x[1:])), np.sort(np.abs(z['coef'])), atol=1e-6))
        out.append(pd.DataFrame(dict(model=model, harmonic_order=K, ridge_lambda=float(z['alpha']),
                                     term=['intercept']+names, coefficient_deg=x)))
    pd.concat(out).to_csv('out/Table_S_Fourier_coefficients.csv', index=False)
