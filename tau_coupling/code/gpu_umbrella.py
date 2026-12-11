#!/usr/bin/env python
"""
Umbrella-sampling MD of ACE-ALA-NME for the PROT-26-00595 revision (R1.3b, R1.5, R2.4).

Each window restrains phi and psi with k*(1 - cos(theta - theta0)) (tau free) and records
(phi, psi, tau) every --save_ps. Because the bias depends only on (phi, psi), the conditional
distribution p(tau | phi, psi) is unbiased in every window, so <tau | phi, psi> can be estimated
from pooled samples without reweighting (see analyze_umbrella.py). MBAR is used only for the PMF.

Windows: for each matched-analysis corner (3 regions x 4 corners at +/-10 deg) a 3x3 grid at
offsets {-5, 0, +5} deg  -> 108 windows per model (option --grid5 gives the 5x5 / 2.5-deg grid, 300 windows).

Usage (GPU):
  python gpu_umbrella.py --model ff14sb_tip3p --ns 5 --out runs/ff14sb_tip3p
  python gpu_umbrella.py --model ff19sb_opc   --ns 5 --out runs/ff19sb_opc
  python gpu_umbrella.py --model ff14sb_gbn2  --ns 5 --out runs/ff14sb_gbn2     # 300 K implicit
  python gpu_umbrella.py --model ff14sb_vac   --ns 5 --out runs/ff14sb_vac      # 300 K vacuum
  python gpu_umbrella.py --model c36m_tip3p   --ns 5 --out runs/c36m_tip3p      # optional
Resumable: finished windows (npz present) are skipped. Split across GPUs with --shard i/n.
"""
import argparse, json, os, sys, time, hashlib
import numpy as np
import openmm as mm, openmm.unit as u
from openmm import app

MODELS = {
    #  name           force-field files                                   solvent      water model
    'ff14sb_vac':   (['amber14-all.xml'],                                  'vacuum',    None),
    'ff14sb_gbn2':  (['amber14-all.xml', 'implicit/gbn2.xml'],             'implicit',  None),
    'ff14sb_tip3p': (['amber14-all.xml', 'amber14/tip3p.xml'],             'explicit',  'tip3p'),
    'ff14sb_opc':   (['amber14-all.xml', 'amber14/opc.xml'],               'explicit',  'opc'),
    'ff19sb_gbn2':  (['amber19-all.xml', 'implicit/gbn2.xml'],             'implicit',  None),
    'ff19sb_opc':   (['amber19-all.xml', 'amber19/opc.xml'],               'explicit',  'opc'),
    'c36m_tip3p':   (['charmm36_2024.xml', 'charmm36_2024/water.xml'],     'explicit',  'tip3p'),
}
CENTERS = {'alpha': (-60.0, -40.0), 'beta': (-120.0, 130.0), 'ppii': (-75.0, 145.0)}
PHI_NAMES = [('ACE', 'C'), ('ALA', 'N'), ('ALA', 'CA'), ('ALA', 'C')]
PSI_NAMES = [('ALA', 'N'), ('ALA', 'CA'), ('ALA', 'C'), ('NME', 'N')]


def find_atoms(top):
    idx = {}
    for a in top.atoms():
        idx.setdefault((a.residue.name, a.name), a.index)
    phi = [idx[k] for k in PHI_NAMES]; psi = [idx[k] for k in PSI_NAMES]
    return phi, psi, [psi[0], psi[1], psi[2]]


def dihedral(p, i):
    b0 = p[:, i[0]] - p[:, i[1]]; b1 = p[:, i[2]] - p[:, i[1]]; b2 = p[:, i[3]] - p[:, i[2]]
    b1 /= np.linalg.norm(b1, axis=1)[:, None]
    v = b0 - (b0 * b1).sum(1)[:, None] * b1; w = b2 - (b2 * b1).sum(1)[:, None] * b1
    return np.degrees(np.arctan2((np.cross(b1, v) * w).sum(1), (v * w).sum(1)))


def angle(p, i):
    a = p[:, i[0]] - p[:, i[1]]; c = p[:, i[2]] - p[:, i[1]]
    return np.degrees(np.arccos((a * c).sum(1) / np.linalg.norm(a, axis=1) / np.linalg.norm(c, axis=1)))


def windows(grid5=False):
    offs = [-5.0, -2.5, 0.0, 2.5, 5.0] if grid5 else [-5.0, 0.0, 5.0]
    out = []
    for reg, (p0, s0) in CENTERS.items():
        for cp in (10, -10):
            for cs in (10, -10):
                for dp in offs:
                    for ds in offs:
                        out.append(dict(region=reg, corner_phi=cp, corner_psi=cs, dphi=dp, dpsi=ds,
                                        phi0=p0 + cp + dp, psi0=s0 + cs + ds))
    # de-duplicate identical targets (none overlap at +/-10 corners with +/-5 offsets, but be safe)
    seen, uniq = set(), []
    for w in out:
        key = (w['region'], round(w['phi0'], 3), round(w['psi0'], 3))
        if key not in seen:
            seen.add(key); uniq.append(w)
    return uniq


def pick_platform(name):
    names = [mm.Platform.getPlatform(i).getName() for i in range(mm.Platform.getNumPlatforms())]
    order = [name] if name else ['CUDA', 'HIP', 'OpenCL', 'CPU']
    for n in order:
        if n in names:
            plat = mm.Platform.getPlatformByName(n)
            prop = {'Precision': 'mixed'} if n in ('CUDA', 'HIP', 'OpenCL') else {}
            return plat, prop
    raise RuntimeError(f'no platform among {order}; available {names}')


def build(model, prmtop, start_pos, pad_nm):
    files, solv, water = MODELS[model]
    ff = app.ForceField(*files)
    top = app.AmberPrmtopFile(prmtop).topology
    mod = app.Modeller(top, start_pos * u.nanometer)
    if solv == 'explicit':
        # Modeller cannot place OPC directly: place 4-site TIP4P-Ew geometry, OPC templates assign parameters
        place = 'tip4pew' if water == 'opc' else water
        mod.addSolvent(ff, model=place, padding=pad_nm * u.nanometer, neutralize=False)
        system = ff.createSystem(mod.topology, nonbondedMethod=app.PME, nonbondedCutoff=0.9 * u.nanometer,
                                 constraints=app.HBonds, rigidWater=True, removeCMMotion=True)
        system.addForce(mm.MonteCarloBarostat(1.0 * u.bar, 300 * u.kelvin, 25))
    else:
        system = ff.createSystem(mod.topology, nonbondedMethod=app.NoCutoff, constraints=app.HBonds,
                                 removeCMMotion=True)
    return mod, system


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--model', required=True, choices=sorted(MODELS))
    ap.add_argument('--prmtop', default='system.prmtop')
    ap.add_argument('--start', default='alpha_10_10_grid_2_2.npy', help='22x3 nm start (archived positions)')
    ap.add_argument('--out', required=True)
    ap.add_argument('--ns', type=float, default=5.0, help='production per window (ns)')
    ap.add_argument('--equil_ps', type=float, default=200.0)
    ap.add_argument('--save_ps', type=float, default=0.5)
    ap.add_argument('--k', type=float, default=1000.0, help='restraint k, kJ/mol (k*(1-cos))')
    ap.add_argument('--dt_fs', type=float, default=2.0)
    ap.add_argument('--pad_nm', type=float, default=1.2)
    ap.add_argument('--grid5', action='store_true')
    ap.add_argument('--shard', default='0/1')
    ap.add_argument('--platform', default=None)
    ap.add_argument('--seed', type=int, default=20261201)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    start = np.load(a.start)
    mod, system = build(a.model, a.prmtop, start, a.pad_nm)
    phi_i, psi_i, tau_i = find_atoms(mod.topology)
    rf = mm.CustomTorsionForce('k*(1-cos(theta-t0))')
    rf.addGlobalParameter('k', a.k); rf.addPerTorsionParameter('t0')
    rf.addTorsion(*phi_i, [0.0]); rf.addTorsion(*psi_i, [0.0])
    system.addForce(rf)
    T = 300 * u.kelvin
    integ = mm.LangevinMiddleIntegrator(T, 1.0 / u.picosecond, a.dt_fs * u.femtosecond)
    integ.setRandomNumberSeed(a.seed)
    plat, prop = pick_platform(a.platform)
    sim = app.Simulation(mod.topology, system, integ, plat, prop)
    pep = np.array(sorted(set(phi_i + psi_i)))
    with open(os.path.join(a.out, 'RUN_INFO.json'), 'w') as fh:
        json.dump(dict(model=a.model, files=MODELS[a.model][0], n_atoms=system.getNumParticles(),
                       platform=plat.getName(), openmm=mm.__version__, args=vars(a),
                       script_sha256=hashlib.sha256(open(__file__, 'rb').read()).hexdigest()), fh, indent=1)

    W = windows(a.grid5)
    si, sn = map(int, a.shard.split('/'))
    W = [w for n, w in enumerate(W) if n % sn == si]
    steps_save = max(1, int(round(a.save_ps * 1000 / a.dt_fs)))
    n_save = int(round(a.ns * 1000 / a.save_ps))
    n_eq = int(round(a.equil_ps * 1000 / a.dt_fs))
    prev_state = None
    print(f'{a.model}: {system.getNumParticles()} atoms, {len(W)} windows on {plat.getName()}', flush=True)
    for n, w in enumerate(W):
        tag = f"{w['region']}_{w['corner_phi']}_{w['corner_psi']}_{w['dphi']:+.1f}_{w['dpsi']:+.1f}"
        fn = os.path.join(a.out, f'win_{tag}.npz')
        if os.path.exists(fn):
            continue
        t0 = time.time()
        rf.setTorsionParameters(0, *phi_i, [np.radians(w['phi0'])])
        rf.setTorsionParameters(1, *psi_i, [np.radians(w['psi0'])])
        rf.updateParametersInContext(sim.context)
        if prev_state is None:
            sim.context.setPositions(mod.positions)
            sim.minimizeEnergy(maxIterations=2000)
            sim.context.setVelocitiesToTemperature(T, a.seed + n)
        # windows within a corner are visited in order, so the previous window is a close start
        sim.step(n_eq)
        P = np.empty((n_save, len(pep), 3))
        for s in range(n_save):
            sim.step(steps_save)
            x = sim.context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(u.nanometer)
            P[s] = x[pep]
        full = np.zeros((n_save, max(pep) + 1, 3))
        full[:, pep] = P
        phi = dihedral(full, phi_i); psi = dihedral(full, psi_i); tau = angle(full, tau_i)
        np.savez_compressed(fn, phi=phi, psi=psi, tau=tau, phi0=w['phi0'], psi0=w['psi0'], k=a.k,
                            region=w['region'], corner_phi=w['corner_phi'], corner_psi=w['corner_psi'],
                            dphi=w['dphi'], dpsi=w['dpsi'], save_ps=a.save_ps, T=300.0)
        prev_state = True
        print(f'[{n + 1}/{len(W)}] {tag}: <tau>={tau.mean():.3f} sd={tau.std():.2f} '
              f'<phi>={phi.mean():.1f} <psi>={psi.mean():.1f}  {time.time() - t0:.0f}s', flush=True)


if __name__ == '__main__':
    main()
