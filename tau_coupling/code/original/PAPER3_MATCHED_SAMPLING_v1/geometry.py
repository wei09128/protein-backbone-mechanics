#!/usr/bin/env python3
"""Tighter minimization of all accepted v2 endpoints; no ablation."""
import argparse,zipfile,json,hashlib,io,csv,sys
from pathlib import Path
import numpy as np

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dih(q):
 a,b,c,d=q;v=c-b;v=v/np.linalg.norm(v);u=a-b;w=d-c;u-=np.dot(u,v)*v;w-=np.dot(w,v)*v
 return float(np.degrees(np.arctan2(np.dot(np.cross(v,u),w),np.dot(u,w))))
def angle(q):
 a,b,c=q;u=a-b;v=c-b
 return float(np.degrees(np.arccos(np.clip(np.dot(u,v)/np.linalg.norm(u)/np.linalg.norm(v),-1,1))))
def wrap(x):return (x+180)%360-180

def main():
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args()
 if a.output.exists():ap.error('Choose a NEW output directory')
 with zipfile.ZipFile(a.input) as z:
  old=json.loads(z.read('MANIFEST.json'))
  if len(old['cases'])!=81 or not all(c['passed'] for c in old['cases']):raise ValueError('Requires passing 81-case v2 input')
  xml=z.read('baseline_system.xml');prmtop=z.read('system.prmtop')
  if hashlib.sha256(xml).hexdigest()!='1053bcaeb97236cccf1f4520531c71e0575e4a2672b189867cb6e5d9d65c147f':raise ValueError('Unexpected assigned force field')
  coords={c['case_id']:np.load(io.BytesIO(z.read('positions/'+c['case_id']+'.npy')),allow_pickle=False) for c in old['cases']}
 import openmm as mm
 from openmm import app,unit
 out=a.output.resolve();out.mkdir(parents=True);(out/'positions').mkdir();(out/'system.prmtop').write_bytes(prmtop);(out/'baseline_system.xml').write_bytes(xml)
 topology=app.AmberPrmtopFile(str(out/'system.prmtop')).topology;bonds=[(b[0].index,b[1].index) for b in topology.bonds()]
 phi=old['mapping']['phi'];psi=old['mapping']['psi'];tau=old['mapping']['tau']
 report={'status':'RUNNING','scope':'EXPLORATORY_NUMERICAL_PRECISION_CHECK','runner_sha256':sha(__file__),'input_zip_sha256':sha(a.input),'openmm':mm.__version__,'platform':'Reference','mapping':old['mapping'],'tolerances':[.05,.005],'max_iterations_per_level':100000,'acceptance_force_component_rms':.01,'cases':[]}
 def save():(out/'MANIFEST.json').write_text(json.dumps(report,indent=2)+'\n')
 def bundle():
  with zipfile.ZipFile(out/'TAU_PRECISION_RETURN.zip','w',zipfile.ZIP_DEFLATED) as z:
   for p in sorted(out.rglob('*')):
    if p.is_file() and p.suffix!='.zip':z.write(p,str(p.relative_to(out)))
 save()
 try:
  for c in old['cases']:
   s=mm.XmlSerializer.deserialize(xml.decode());f=mm.CustomTorsionForce('k*(1-cos(theta-target))');f.addGlobalParameter('k',100000.);f.addPerTorsionParameter('target');f.addTorsion(*phi,[np.deg2rad(c['target_phi'])]);f.addTorsion(*psi,[np.deg2rad(c['target_psi'])]);f.setForceGroup(31);s.addForce(f)
   integ=mm.VerletIntegrator(.001*unit.picoseconds);ctx=mm.Context(s,integ,mm.Platform.getPlatformByName('Reference'));ctx.setPositions(coords[c['case_id']]*unit.nanometer)
   levels=[]
   for tol in [.05,.005]:
    mm.LocalEnergyMinimizer.minimize(ctx,tol,100000);st=ctx.getState(getPositions=True,getForces=True,getEnergy=True)
    q=np.asarray(st.getPositions(asNumpy=True).value_in_unit(unit.nanometer));fr=np.asarray(st.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer));energy=float(st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole));rms=float(np.sqrt(np.mean(fr**2)))
    finite=bool(np.isfinite(q).all() and np.isfinite(fr).all() and np.isfinite(energy));bi=all(.05<np.linalg.norm(q[i]-q[j])<.20 for i,j in bonds);err=max(abs(wrap(dih(q[phi])-c['target_phi'])),abs(wrap(dih(q[psi])-c['target_psi'])))
    levels.append(dict(tolerance=tol,tau_deg=angle(q[tau]),force_component_rms=rms,energy_kj_mol=energy,finite=finite,bond_integrity=bool(bi),max_target_error_deg=err))
   last=levels[-1];row={k:c[k] for k in ['case_id','region','start','offset_phi','offset_psi','target_phi','target_psi']};row.update(last);row.update(levels=levels,tau_change_from_v2_deg=last['tau_deg']-c['tau_deg'],tau_change_last_level_deg=last['tau_deg']-levels[0]['tau_deg'],passed=bool(finite and bi and err<=1. and rms<=.01))
   report['cases'].append(row);np.save(out/'positions'/(c['case_id']+'.npy'),q);save();print(f"{len(report['cases'])}/81 pass={row['passed']} rms={rms:.6g}",flush=True);del ctx,integ
  contrasts={};ranges={}
  for region in ['alpha','beta','ppii']:
   pts={}
   ranges[region]=[]
   for dp in [-10,0,10]:
    for dv in [-10,0,10]:
     rows=[c for c in report['cases'] if c['region']==region and c['offset_phi']==dp and c['offset_psi']==dv]
     pts[dp,dv]=min(rows,key=lambda c:c['energy_kj_mol'])['tau_deg'] if all(c['passed'] for c in rows) else None
     ranges[region].append(max(c['tau_deg'] for c in rows)-min(c['tau_deg'] for c in rows))
   corners=[pts[10,10],pts[10,-10],pts[-10,10],pts[-10,-10]]
   contrasts[region]=(corners[0]-corners[1]-corners[2]+corners[3])/4 if all(v is not None for v in corners) else None
  report['summary']={'passed':sum(c['passed'] for c in report['cases']),'mixed_finite_contrast_deg':contrasts,'v2_contrasts_deg':old['summary']['mixed_finite_contrast_deg'],'maximum_start_range_deg':{r:max(v) for r,v in ranges.items()},'max_abs_tau_change_from_v2_deg':max(abs(c['tau_change_from_v2_deg']) for c in report['cases']),'max_abs_tau_change_last_level_deg':max(abs(c['tau_change_last_level_deg']) for c in report['cases']),'interpretation':'Numerical sensitivity only; no experimental or causal inference.'}
  report['status']='COMPLETE_REVIEW_REQUIRED' if all(c['passed'] for c in report['cases']) else 'COMPLETE_WITH_FAILED_CHECKS';save();bundle();print(out/'TAU_PRECISION_RETURN.zip')
 except Exception as e:report.update(status='FAIL',error=str(e));save();bundle();raise
if __name__=='__main__':main()
