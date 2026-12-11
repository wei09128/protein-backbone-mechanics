"""Core: ACE-ALA-NME restrained minimization reproducing the Paper III protocol."""
import numpy as np, openmm as mm, openmm.unit as u
from openmm import app
X = '/home/claude/p3pkg/source_data/x/MATCHED_SAMPLING_RETURN'
PHI, PSI, TAU = [4,6,8,14], [6,8,14,16], [6,8,14]

def dih(p, idx):
    b0 = p[idx[0]]-p[idx[1]]; b1 = p[idx[2]]-p[idx[1]]; b2 = p[idx[3]]-p[idx[2]]
    b1n = b1/np.linalg.norm(b1)
    v = b0-np.dot(b0,b1n)*b1n; w = b2-np.dot(b2,b1n)*b1n
    return np.degrees(np.arctan2(np.dot(np.cross(b1n,v),w), np.dot(v,w)))
def ang(p, idx):
    a = p[idx[0]]-p[idx[1]]; c = p[idx[2]]-p[idx[1]]
    return np.degrees(np.arccos(np.dot(a,c)/np.linalg.norm(a)/np.linalg.norm(c)))
def wrap(x): return (x+180.0)%360.0-180.0

FFX = {'ff14sb': ['amber14-all.xml'], 'ff19sb': ['amber19-all.xml'], 'c36m': ['charmm36_2024.xml']}
GBX = {'gbn2': 'implicit/gbn2.xml', 'obc2': 'implicit/obc2.xml'}
def topology():
    return app.AmberPrmtopFile(f'{X}/system.prmtop').topology
def ff_system(ff='ff14sb', env='vacuum'):
    files = list(FFX[ff]) + ([GBX[env]] if env in GBX else [])
    F = app.ForceField(*files)
    return F.createSystem(topology(), nonbondedMethod=app.NoCutoff, constraints=None,
                          rigidWater=False, removeCMMotion=False)

def base_system(env='vacuum', ff=None):
    if ff is not None: return ff_system(ff, env)
    if env == 'vacuum':
        return mm.XmlSerializer.deserialize(open(f'{X}/baseline_system.xml').read())
    prm = app.AmberPrmtopFile(f'{X}/system.prmtop')
    if env == 'gbn2':
        return prm.createSystem(nonbondedMethod=app.NoCutoff, constraints=None,
                                implicitSolvent=app.GBn2, removeCMMotion=False)
    if env == 'obc2':
        return prm.createSystem(nonbondedMethod=app.NoCutoff, constraints=None,
                                implicitSolvent=app.OBC2, removeCMMotion=False)
    raise ValueError(env)

class Minimizer:
    def __init__(self, env='vacuum', k=1e5, platform='Reference', ff=None):
        self.sys = base_system(env, ff)
        f = mm.CustomTorsionForce('k*(1-cos(theta-t0))')
        f.addGlobalParameter('k', k); f.addPerTorsionParameter('t0')
        f.addTorsion(*PHI, [0.0]); f.addTorsion(*PSI, [0.0])
        self.f = f; self.k = k; self.fi = self.sys.addForce(f)
        plat = mm.Platform.getPlatformByName(platform)
        self.ctx = mm.Context(self.sys, mm.VerletIntegrator(0.001), plat)        # double precision, final
        self.fast = mm.Context(self.sys, mm.VerletIntegrator(0.001),             # coarse stages
                               mm.Platform.getPlatformByName('CPU'), {'Threads': '1'}) if platform=='Reference' else self.ctx
    def set_k(self, k): self.ctx.setParameter('k', k); self.fast.setParameter('k', k)
    def run(self, pos, phi, psi, tols=(0.05, 0.005), maxit=100000, k=None,
            ramp=(1e2, 1e3, 1e4), frms_max=0.01, max_rounds=30):
        k = self.k if k is None else k
        self.f.setTorsionParameters(0, *PHI, [np.radians(phi)])
        self.f.setTorsionParameters(1, *PSI, [np.radians(psi)])
        self.f.updateParametersInContext(self.ctx); self.f.updateParametersInContext(self.fast)
        self.fast.setPositions(pos)
        for kr in [x for x in ramp if x < k]:          # soft-to-stiff ramp
            self.fast.setParameter('k', kr)
            mm.LocalEnergyMinimizer.minimize(self.fast, 1.0, 5000)
        self.fast.setParameter('k', k)
        mm.LocalEnergyMinimizer.minimize(self.fast, tols[0], 5000)
        self.ctx.setParameter('k', k)
        self.ctx.setPositions(self.fast.getState(getPositions=True).getPositions())
        mm.LocalEnergyMinimizer.minimize(self.ctx, tols[-1], 2000)
        F = self.ctx.getState(getForces=True).getForces(asNumpy=True).value_in_unit(u.kilojoule_per_mole/u.nanometer)
        if np.sqrt(np.mean(F**2)) > frms_max: self.polish(frms_max)
        st = self.ctx.getState(getPositions=True, getForces=True, getEnergy=True)
        p = st.getPositions(asNumpy=True).value_in_unit(u.nanometer)
        F = st.getForces(asNumpy=True).value_in_unit(u.kilojoule_per_mole/u.nanometer)
        return dict(pos=p, tau=ang(p,TAU), phi=dih(p,PHI), psi=dih(p,PSI),
                    frms=float(np.sqrt(np.mean(F**2))),
                    err=max(abs(wrap(dih(p,PHI)-phi)), abs(wrap(dih(p,PSI)-psi))),
                    E=st.getPotentialEnergy().value_in_unit(u.kilojoule_per_mole))

    def polish(self, frms_max=0.01):
        from scipy.optimize import minimize
        x0 = self.ctx.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(u.nanometer).ravel()
        def fg(x):
            self.ctx.setPositions(x.reshape(-1,3))
            s = self.ctx.getState(getEnergy=True, getForces=True)
            return (s.getPotentialEnergy().value_in_unit(u.kilojoule_per_mole),
                    -s.getForces(asNumpy=True).value_in_unit(u.kilojoule_per_mole/u.nanometer).ravel())
        r = minimize(fg, x0, jac=True, method='L-BFGS-B',
                     options=dict(maxiter=20000, maxcor=50, gtol=frms_max/20, ftol=1e-15))
        self.ctx.setPositions(r.x.reshape(-1,3))
