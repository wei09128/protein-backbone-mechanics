#!/usr/bin/env python3
"""Exploratory continuation removing ordinary heavy-pair LJ repulsion only."""
import argparse,json,zipfile,io,itertools
from pathlib import Path
import numpy as np
from geometry import sha,dih,angle,wrap
LAMBDAS=[0.,.1,.25,.5,.75,1.]

def analytic(q,pairs,lam):
 e=0.;f=np.zeros_like(q)
 for p in pairs:
  i,j=p['i'],p['j'];d=q[i]-q[j];r=np.linalg.norm(d);v=-lam*p['A']/r**12;e+=v
  fi=12*v*d/r**2;f[i]+=fi;f[j]-=fi
 return e,f

def main():
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args()
 if a.output.exists():ap.error('Choose a NEW output directory')
 with zipfile.ZipFile(a.input) as z:
  old=json.loads(z.read('MANIFEST.json'))
  if old.get('scope')!='EXPLORATORY_NUMERICAL_PRECISION_CHECK' or len(old['cases'])!=81 or not all(c['passed'] for c in old['cases']):raise ValueError('Requires accepted precision run')
  xml=z.read('baseline_system.xml');prmtop=z.read('system.prmtop');coords={c['case_id']:np.load(io.BytesIO(z.read('positions/'+c['case_id']+'.npy')),allow_pickle=False) for c in old['cases']}
 import hashlib,openmm as mm
 from openmm import app,unit
 if hashlib.sha256(xml).hexdigest()!='1053bcaeb97236cccf1f4520531c71e0575e4a2672b189867cb6e5d9d65c147f':raise ValueError('Unexpected assigned potential')
 out=a.output.resolve();out.mkdir(parents=True);(out/'positions').mkdir();(out/'system.prmtop').write_bytes(prmtop);(out/'baseline_system.xml').write_bytes(xml)
 pr=app.AmberPrmtopFile(str(out/'system.prmtop'));atoms=list(pr.topology.atoms());base=mm.XmlSerializer.deserialize(xml.decode());nb=next(f for f in base.getForces() if isinstance(f,mm.NonbondedForce))
 if nb.getNonbondedMethod()!=mm.NonbondedForce.NoCutoff:raise ValueError('Requires NoCutoff')
 exceptions={tuple(sorted(nb.getExceptionParameters(i)[:2])) for i in range(nb.getNumExceptions())}
 pairs=[]
 for i,j in itertools.combinations(range(len(atoms)),2):
  if (i,j) in exceptions or atoms[i].element.symbol=='H' or atoms[j].element.symbol=='H':continue
  _,si,ei=nb.getParticleParameters(i);_,sj,ej=nb.getParticleParameters(j)
  sigma=(si.value_in_unit(unit.nanometer)+sj.value_in_unit(unit.nanometer))/2;epsilon=np.sqrt(ei.value_in_unit(unit.kilojoule_per_mole)*ej.value_in_unit(unit.kilojoule_per_mole))
  if epsilon>0:pairs.append(dict(i=i,j=j,atom_i=f'{atoms[i].residue.name}:{atoms[i].name}',atom_j=f'{atoms[j].residue.name}:{atoms[j].name}',sigma_nm=sigma,epsilon_kj_mol=float(epsilon),A=float(4*epsilon*sigma**12)))
 if not pairs:raise ValueError('No selected pairs')
 (out/'pairs.json').write_text(json.dumps(pairs,indent=2)+'\n')
 bonds=[(b[0].index,b[1].index) for b in pr.topology.bonds()];phi=old['mapping']['phi'];psi=old['mapping']['psi'];tau=old['mapping']['tau'];cb=next(x.index for x in atoms if x.residue.name=='ALA' and x.name=='CB')
 def chir(q):return float(np.dot(np.cross(q[phi[1]]-q[phi[2]],q[phi[3]]-q[phi[2]]),q[cb]-q[phi[2]]))
 def correction(s):
  f=mm.CustomBondForce('-removed*A/r^12');f.addGlobalParameter('removed',0.);f.addPerBondParameter('A');f.setForceGroup(30)
  for p in pairs:f.addBond(p['i'],p['j'],[p['A']])
  s.addForce(f)
 report={'status':'AUDITING','scope':'EXPLORATORY_ORDINARY_HEAVY_PAIR_REPULSION_CONTINUATION','runner_sha256':sha(__file__),'helper_sha256':sha(Path(__file__).with_name('geometry.py')),'input_zip_sha256':sha(a.input),'openmm':mm.__version__,'platform':'Reference','lambdas_removed':LAMBDAS,'pair_count':len(pairs),'pair_rule':'All ordinary non-exception heavy-atom pairs of ACE-ALA-NME; all exceptions including 1-4 preserved; hydrogen pairs preserved.','collapse_screen_min_selected_distance_nm':.15,'mapping':old['mapping'],'cases':[]}
 def save():(out/'MANIFEST.json').write_text(json.dumps(report,indent=2)+'\n')
 def bundle():
  with zipfile.ZipFile(out/'TAU_REPULSION_RETURN.zip','w',zipfile.ZIP_DEFLATED) as z:
   for p in sorted(out.rglob('*')):
    if p.is_file() and p.suffix!='.zip':z.write(p,str(p.relative_to(out)))
 save()
 try:
  # Audit zero correction and analytic energies/forces at fixed coordinates.
  s=mm.XmlSerializer.deserialize(xml.decode());correction(s);integ=mm.VerletIntegrator(.001*unit.picoseconds);ctx=mm.Context(s,integ,mm.Platform.getPlatformByName('Reference'));audits=[]
  for c in old['cases']:
   q=coords[c['case_id']];ctx.setPositions(q*unit.nanometer)
   for lam in [0.,.5,1.]:
    ctx.setParameter('removed',lam);st=ctx.getState(getEnergy=True,getForces=True,groups=1<<30);ae,af=analytic(q,pairs,lam);oe=float(st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole));of=np.asarray(st.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer));de=abs(ae-oe);df=float(np.max(np.abs(af-of)))
    if de>1e-7*max(1,abs(ae)) or df>1e-7*max(1,float(np.max(np.abs(af)))):raise ValueError('Correction energy/force audit failed')
    audits.append(dict(case_id=c['case_id'],removed=lam,energy_abs_error=de,force_max_abs_error=df))
  del ctx,integ;report['audit']=dict(passed=True,tests=len(audits),max_energy_error=max(x['energy_abs_error'] for x in audits),max_force_error=max(x['force_max_abs_error'] for x in audits));report['status']='RUNNING';save()
  for c in old['cases']:
   s=mm.XmlSerializer.deserialize(xml.decode());correction(s);f=mm.CustomTorsionForce('k*(1-cos(theta-target))');f.addGlobalParameter('k',100000.);f.addPerTorsionParameter('target');f.addTorsion(*phi,[np.deg2rad(c['target_phi'])]);f.addTorsion(*psi,[np.deg2rad(c['target_psi'])]);f.setForceGroup(31);s.addForce(f)
   integ=mm.VerletIntegrator(.001*unit.picoseconds);ctx=mm.Context(s,integ,mm.Platform.getPlatformByName('Reference'));ctx.setPositions(coords[c['case_id']]*unit.nanometer);ch0=chir(coords[c['case_id']])
   for lam in LAMBDAS:
    ctx.setParameter('removed',lam);mm.LocalEnergyMinimizer.minimize(ctx,.005,100000);st=ctx.getState(getPositions=True,getForces=True,getEnergy=True);q=np.asarray(st.getPositions(asNumpy=True).value_in_unit(unit.nanometer));fr=np.asarray(st.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer));e=float(st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole));rms=float(np.sqrt(np.mean(fr**2)));err=max(abs(wrap(dih(q[phi])-c['target_phi'])),abs(wrap(dih(q[psi])-c['target_psi'])));mind=min(float(np.linalg.norm(q[p['i']]-q[p['j']])) for p in pairs);finite=bool(np.isfinite(q).all() and np.isfinite(fr).all() and np.isfinite(e));bi=all(.05<np.linalg.norm(q[i]-q[j])<.20 for i,j in bonds);ch=chir(q);screen=bool(mind>=.15 and ch*ch0>0 and abs(ch)>=.1*abs(ch0))
    row={k:c[k] for k in ['case_id','region','start','offset_phi','offset_psi','target_phi','target_psi']};row.update(removed=lam,tau_deg=angle(q[tau]),tau_change_from_full_deg=angle(q[tau])-c['tau_deg'],energy_kj_mol=e,force_component_rms=rms,max_target_error_deg=err,min_selected_pair_distance_nm=mind,chirality_volume_nm3=ch,finite=finite,bond_integrity=bool(bi),collapse_screen_pass=screen,passed=bool(finite and bi and screen and rms<=.01 and err<=1.))
    report['cases'].append(row);np.save(out/'positions'/f"{c['case_id']}_lambda{lam:g}.npy",q);save()
    if not row['passed']:break
   print(f"path {c['case_id']} last_removed={lam:g} pass={row['passed']}",flush=True);del ctx,integ
  contrasts={}
  for lam in LAMBDAS:
   contrasts[str(lam)]={}
   for region in ['alpha','beta','ppii']:
    corners=[]
    for dp,dv in [(10,10),(10,-10),(-10,10),(-10,-10)]:
     rows=[r for r in report['cases'] if r['removed']==lam and r['region']==region and r['offset_phi']==dp and r['offset_psi']==dv]
     corners.append(min(rows,key=lambda r:r['energy_kj_mol'])['tau_deg'] if len(rows)==3 and all(r['passed'] for r in rows) else None)
    contrasts[str(lam)][region]=(corners[0]-corners[1]-corners[2]+corners[3])/4 if all(v is not None for v in corners) else None
  report['summary']={'contrasts_deg':contrasts,'passed_by_lambda':{str(l):sum(r['passed'] for r in report['cases'] if r['removed']==l) for l in LAMBDAS},'interpretation':'Local model perturbation only. Failed or collapsed endpoints cannot support mechanism attribution. Full removal preserves attraction and can yield an unbounded potential; no claim of equilibrium.'};report['status']='COMPLETE_REVIEW_REQUIRED';save();bundle();print(out/'TAU_REPULSION_RETURN.zip')
 except Exception as e:report.update(status='FAIL',error=str(e));save();bundle();raise
if __name__=='__main__':main()
