"""ALA-2 residual-gradient diagnostic (numerical only; no library is read, no endpoint is computed).
Questions: (1) has the WHOLE geometry stopped moving, not just the measured angles?
(2) is the residual gradient a real force (energy falls along it) or numerical inconsistency?
Usage: python -I qm_gradcheck.py ALA-2 [--threads 4] [--frames-only]
Writes ~/pbm_qm_gradcheck/<case>/ ; never touches ~/pbm_qm_confirm."""
import argparse, importlib.util, json, os, subprocess, time
from pathlib import Path
import numpy as np
KIT = Path('/mnt/c/Wei/PBM/PBM_QM_CONFIRM_v1/qmc.py'); OUT = Path.home() / 'pbm_qm_confirm'
BOHR = 0.529177210903  # Angstrom per bohr
sp = importlib.util.spec_from_file_location('qmc', KIT); q = importlib.util.module_from_spec(sp); sp.loader.exec_module(q)


def frames(p):
    L = Path(p).read_text().splitlines(); i = 0; F = []
    while i < len(L):
        n = int(L[i]); F.append(np.array([[float(t) for t in l.split()[1:4]] for l in L[i + 2:i + 2 + n]])); i += n + 2
    return F


def kabsch_rmsd(a, b, w):
    a0 = a - a.mean(0); b0 = b - b.mean(0)
    u, s, vt = np.linalg.svd(a0.T @ b0); d = np.sign(np.linalg.det(u @ vt))
    r = u @ np.diag([1, 1, d]) @ vt; diff = np.linalg.norm(a0 @ r - b0, axis=1)
    return float(diff[w].max()), float(np.sqrt((diff[w] ** 2).mean()))


def dihedral_grad(x, idx, h=1e-5):
    g = np.zeros_like(x)
    for a in idx:
        for k in range(3):
            xp = x.copy(); xm = x.copy(); xp[a, k] += h; xm[a, k] -= h
            d = (q.dihedral(xp, *idx) - q.dihedral(xm, *idx) + 180) % 360 - 180
            g[a, k] = d / (2 * h)
    return g


def projector_basis(x, cons):
    """Orthonormal basis of translations, rotations and constrained-dihedral gradients (Cartesian, flattened)."""
    n = len(x); c = x - x.mean(0); B = []
    for k in range(3):
        t = np.zeros((n, 3)); t[:, k] = 1; B.append(t.ravel())
    for k in range(3):
        e = np.zeros(3); e[k] = 1; B.append(np.cross(e, c).ravel())
    for idx in cons: B.append(dihedral_grad(x, idx).ravel())
    Q, _ = np.linalg.qr(np.array(B).T); return Q


def psi4_run(d, sym, x, charge, basis, ddx, kind, threads, env):
    d.mkdir(parents=True, exist_ok=True)
    txt = q.psi4_input(sym, x, charge, basis, ddx or {})
    if ddx is None:  # vacuum: drop the ddX block
        txt = txt.split("set {\n    ddx")[0] + "\n"
    else:
        txt = txt.replace("\n\ngradient('wb97x-d')\n", "\n\n")
    txt = txt.replace("\ngradient('wb97x-d')\n", "\n")
    txt += ("import numpy as np\ng = gradient('wb97x-d')\nnp.save('grad.npy', g.np)\nopen('energy.txt','w').write(repr(variable('CURRENT ENERGY')))\n"
            if kind == 'gradient' else "e = energy('wb97x-d')\nopen('energy.txt','w').write(repr(e))\n")
    (d / 'input.dat').write_text(txt); t = time.time()
    if not (d / 'energy.txt').exists():
        subprocess.run(['nice', '-n', '19', 'psi4', '-n', str(threads), 'input.dat', 'output.dat'], cwd=d, env=env, check=True)
    e = float((d / 'energy.txt').read_text())
    g = np.load(d / 'grad.npy') if kind == 'gradient' else None
    return e, g, time.time() - t


def main(a):
    cid = a.case; res, order = cid.split('-')[:2]
    b = json.loads((OUT / 'build' / f'{res}-{order}' / 'build.json').read_text()); m, charge, sym = b['atom_map'], b['charge'], b['elements']
    pf = json.loads((OUT / 'PREFLIGHT.json').read_text()); ddx = pf['ddx'] or {}
    traj = OUT / 'cases' / f'{cid}-def2-tzvp' / 'dft' / 'psi4_opt_optim.xyz'
    F = frames(traj); x0 = F[-1]; heavy = np.array([s != 'H' for s in sym])
    wd = Path.home() / 'pbm_qm_gradcheck' / cid; wd.mkdir(parents=True, exist_ok=True)
    q.write_xyz(wd / 'frame_last.xyz', sym, x0, f'{cid} frame {len(F)} (read-only copy)')
    R = dict(case=cid, frames=len(F), basis='def2-tzvp', ddx=ddx)
    # (1) whole-geometry movement
    R['whole_geometry'] = {f'last_{w}': dict(zip(('heavy_max_A', 'heavy_rms_A'), kabsch_rmsd(F[-w - 1], x0, heavy))) |
                           dict(zip(('all_max_A', 'all_rms_A'), kabsch_rmsd(F[-w - 1], x0, np.ones(len(sym), bool))))
                           for w in (10, 20, 40) if len(F) > w}
    print(json.dumps(R['whole_geometry'], indent=1))
    if a.frames_only: (wd / 'GRADCHECK.json').write_text(json.dumps(R, indent=2)); return
    env = dict(os.environ); env['PATH'] = str(Path.home() / 'miniconda3/envs/mechlib_qm_solv/bin') + ':' + env['PATH']
    # (2) residual gradient at the last frame, constraint and rigid-body directions projected out
    dd = q.dihedrals(m); cons = [dd[k] for k in ('phi_X', 'psi_X', 'phi_A', 'psi_A')]
    Q = projector_basis(x0, cons)
    E0, G, t = psi4_run(wd / 'water_gradient', sym, x0, charge, 'def2-tzvp', ddx, 'gradient', a.threads, env)
    g = G.ravel(); gp = g - Q @ (Q.T @ g); gpa = gp.reshape(-1, 3)
    R['water'] = dict(E0=E0, grad_full_rms=float(np.sqrt((g ** 2).mean())), grad_full_max=float(np.abs(g).max()),
                      grad_projected_rms=float(np.sqrt((gp ** 2).mean())), grad_projected_max=float(np.abs(gp).max()), seconds_gradient=round(t))
    inv = {v: k for k, v in m.items()}; per = np.linalg.norm(gpa, axis=1); top = np.argsort(per)[::-1][:6]
    R['water']['top_atoms'] = [dict(atom=int(i + 1), element=sym[i], name=inv.get(int(i), ''), norm=float(per[i])) for i in top]
    u = gp / np.linalg.norm(gp); analytic = float(g @ u)  # Eh/bohr along u (u in bohr-space; coordinates in Angstrom)
    fd = {}
    for h in (0.005, 0.01):  # bohr
        dx = (h * BOHR) * u.reshape(-1, 3)
        ep, _, _ = psi4_run(wd / f'water_plus_{h}', sym, x0 + dx, charge, 'def2-tzvp', ddx, 'energy', a.threads, env)
        em, _, _ = psi4_run(wd / f'water_minus_{h}', sym, x0 - dx, charge, 'def2-tzvp', ddx, 'energy', a.threads, env)
        fd[str(h)] = dict(E_plus=ep, E_minus=em, fd_derivative=(ep - em) / (2 * h), ratio_fd_to_analytic=(ep - em) / (2 * h) / analytic,
                          curvature=(ep + em - 2 * E0) / h ** 2)
    R['water'].update(analytic_directional=analytic, finite_difference=fd)
    # (3) same direction in vacuum: is any inconsistency specific to the ddX solvent?
    Ev, Gv, _ = psi4_run(wd / 'vac_gradient', sym, x0, charge, 'def2-tzvp', None, 'gradient', a.threads, env)
    av = float(Gv.ravel() @ u); h = 0.005; dx = (h * BOHR) * u.reshape(-1, 3)
    ep, _, _ = psi4_run(wd / 'vac_plus', sym, x0 + dx, charge, 'def2-tzvp', None, 'energy', a.threads, env)
    em, _, _ = psi4_run(wd / 'vac_minus', sym, x0 - dx, charge, 'def2-tzvp', None, 'energy', a.threads, env)
    R['vacuum'] = dict(analytic_directional=av, fd_derivative=(ep - em) / (2 * h), ratio_fd_to_analytic=(ep - em) / (2 * h) / av)
    (wd / 'GRADCHECK.json').write_text(json.dumps(R, indent=2) + '\n'); print(json.dumps({k: R[k] for k in ('water', 'vacuum')}, indent=1))


def selftest():
    # projection removes rigid-body and dihedral directions exactly
    x = np.array([[0, 0, 0], [1.5, 0, 0], [2.0, 1.4, 0], [3.5, 1.5, 0.4], [4.0, 2.9, 0.5]], float)
    Q = projector_basis(x, [(0, 1, 2, 3), (1, 2, 3, 4)])
    for v in Q.T: assert abs(np.linalg.norm(v) - 1) < 1e-9
    d = dihedral_grad(x, (0, 1, 2, 3)).ravel(); assert np.linalg.norm(d - Q @ (Q.T @ d)) < 1e-6
    t = np.tile([1.0, 0, 0], 5); assert np.linalg.norm(t - Q @ (Q.T @ t)) < 1e-9
    a, r = kabsch_rmsd(x, x @ np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]]) + 3.0, np.ones(5, bool)); assert a < 1e-9
    print('selftest PASS')


if __name__ == '__main__':
    p = argparse.ArgumentParser(); p.add_argument('case', nargs='?'); p.add_argument('--threads', type=int, default=4)
    p.add_argument('--frames-only', action='store_true'); p.add_argument('--selftest', action='store_true'); a = p.parse_args()
    selftest() if a.selftest else main(a)
