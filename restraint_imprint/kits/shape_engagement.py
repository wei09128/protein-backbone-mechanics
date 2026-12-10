"""Did the non-harmonic shapes engage? Trajectory diagnostics for the shape screen (read-only; no new simulation).
Step 1 (env with mdtraj):  python shape_engagement.py dump      -> ~/pbm_md_shape/engagement/<case>_<arm>.npy (protein xyz, nm, after 20% discard)
Step 2 (env with openmm):  python shape_engagement.py analyse   -> ENGAGEMENT.json + table
Per term (11 M4 correction terms) and lineage, with d = q - q_M(phi, psi) and delta = 2 sqrt(RT/k):
  fraction of bond-frames with |d| > 0.5, 1, 1.5, 2 delta; mean |d|/delta;
  share of the harmonic correction energy (0.5 k d^2) carried by bond-frames with |d| > delta;
  Huber force deficit sum k max(0, |d|-delta) / sum k |d|  (how much Huber's force differs from harmonic);
  saturating force deficit sum |k d - k d exp(-k d^2/(2 Emax))| / sum k|d|  (evaluated on every trajectory, incl. harmonic)."""
import json, re, sys
from pathlib import Path
import numpy as np
OUT = Path.home() / 'pbm_md_shape'; E = OUT / 'engagement'; SEED = 2026113001
CASES = ('M2-GB3', 'M2-UBQ'); ARMS = ('V3_HARMONIC', 'V3_HUBER', 'V3_FLATBOTTOM')
BUILDER = Path('/mnt/c/Wei/PBM/PBM_MD_M4_v1/build_m4_systems.py')
DIAG = {'n_bonds': '1',
        'gt_0.5': 'step(abs(d)-0.5*delta)', 'gt_1': 'step(abs(d)-delta)', 'gt_1.5': 'step(abs(d)-1.5*delta)', 'gt_2': 'step(abs(d)-2*delta)',
        'abs_d_over_delta': 'abs(d)/delta',
        'harm_E': '0.5*k*d^2', 'harm_E_out': 'step(abs(d)-delta)*0.5*k*d^2',
        'harm_F': 'k*abs(d)', 'huber_dF': 'k*max(0,abs(d)-delta)',
        'sat_dF': 'abs(k*d-k*d*exp(-k*d^2/(2*emax)))'}


def term_names():
    txt = BUILDER.read_text(); m = re.search(r'COORD\s*=\s*\{(.*?)\}', txt, re.S)
    return re.findall(r'"([^"]+)"\s*:', m.group(1))


def dump():
    import mdtraj as md
    E.mkdir(parents=True, exist_ok=True)
    for case in CASES:
        top = md.load_pdb(str(OUT / 'build' / case / 'protein.pdb'))
        for arm in ARMS:
            fs = sorted((OUT / 'runs' / case / arm / f'seed_{SEED}').glob('prod_*.dcd'))
            tr = md.load([str(f) for f in fs], top=top); x = tr.xyz[int(0.2 * tr.n_frames):].astype(np.float64)
            np.save(E / f'{case}_{arm}.npy', x); print(case, arm, x.shape, flush=True)


def analyse():
    import openmm
    names = term_names(); res = {}
    for case in CASES:
        src = openmm.XmlSerializer.deserialize((OUT / 'build' / case / 'V3_HARMONIC_system.xml').read_text())
        fs = sorted([src.getForce(i) for i in range(src.getNumForces())
                     if isinstance(src.getForce(i), openmm.CustomCompoundBondForce) and 1 <= src.getForce(i).getForceGroup() <= 11],
                    key=lambda f: f.getForceGroup())
        assert len(fs) == 11
        trajs = {arm: np.load(E / f'{case}_{arm}.npy') for arm in ARMS}
        nprot = trajs[ARMS[0]].shape[1]
        acc = {arm: {t: {k: 0.0 for k in DIAG} for t in names} for arm in ARMS}
        for key, expr in DIAG.items():
            s = openmm.System()
            for _ in range(nprot): s.addParticle(1.0)
            for gi, f in enumerate(fs):
                body = f.getEnergyFunction().split(';', 1)[1]
                g = openmm.CustomCompoundBondForce(f.getNumParticlesPerBond(), expr + ';' + body)
                for j in range(f.getNumGlobalParameters()): g.addGlobalParameter(f.getGlobalParameterName(j), f.getGlobalParameterDefaultValue(j))
                for j in range(f.getNumPerBondParameters()): g.addPerBondParameter(f.getPerBondParameterName(j))
                for j in range(f.getNumTabulatedFunctions()):
                    g.addTabulatedFunction(f.getTabulatedFunctionName(j), openmm.XmlSerializer.deserialize(openmm.XmlSerializer.serialize(f.getTabulatedFunction(j))))
                for b in range(f.getNumBonds()):
                    p, par = f.getBondParameters(b)
                    if max(p) >= nprot: sys.exit('STOP: correction bond outside the saved protein atoms')
                    g.addBond(p, par)
                g.setForceGroup(gi); s.addForce(g)
            ctx = openmm.Context(s, openmm.VerletIntegrator(0.001), openmm.Platform.getPlatformByName('CPU'))
            for arm, X in trajs.items():
                for x in X:
                    ctx.setPositions(x)
                    for gi, t in enumerate(names):
                        acc[arm][t][key] += ctx.getState(getEnergy=True, groups=1 << gi).getPotentialEnergy()._value
            del ctx
            print(case, key, 'done', flush=True)
        res[case] = {}
        for arm in ARMS:
            res[case][arm] = {}
            for t in names:
                a = acc[arm][t]; nb = a['n_bonds']
                res[case][arm][t] = {'frac_gt_0.5delta': a['gt_0.5'] / nb, 'frac_gt_delta': a['gt_1'] / nb, 'frac_gt_1.5delta': a['gt_1.5'] / nb,
                                     'frac_gt_2delta': a['gt_2'] / nb, 'mean_abs_d_over_delta': a['abs_d_over_delta'] / nb,
                                     'harmonic_energy_share_outside_delta': a['harm_E_out'] / max(a['harm_E'], 1e-30),
                                     'huber_force_deficit': a['huber_dF'] / max(a['harm_F'], 1e-30),
                                     'saturating_force_deficit': a['sat_dF'] / max(a['harm_F'], 1e-30)}
    (OUT / 'ENGAGEMENT.json').write_text(json.dumps(res, indent=1))
    for case in CASES:
        for arm in ARMS:
            print(f'\n{case} {arm}: term | frac|d|>0.5d  >d  >2d | mean|d|/d | E-share>d | Huber dF | Sat dF')
            for t, v in res[case][arm].items():
                print(f"  {t:16s} {v['frac_gt_0.5delta']:.3f} {v['frac_gt_delta']:.4f} {v['frac_gt_2delta']:.5f} | {v['mean_abs_d_over_delta']:.3f} | "
                      f"{v['harmonic_energy_share_outside_delta']:.3f} | {v['huber_force_deficit']:.4f} | {v['saturating_force_deficit']:.3f}")


if __name__ == '__main__':
    {'dump': dump, 'analyse': analyse}[sys.argv[1]]()
