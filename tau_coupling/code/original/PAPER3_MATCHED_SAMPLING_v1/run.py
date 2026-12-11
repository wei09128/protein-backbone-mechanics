#!/usr/bin/env python3
"""Exploratory distribution-matched full-potential model/ALA atlas comparison."""
import argparse,json,zipfile,io,itertools
from pathlib import Path
import numpy as np
import pandas as pd
from geometry import sha,dih,angle,wrap
HASH='8171d49b54b7efdcda303365a0d32fb439076925f0278f8d865785d4e9d6f2b8'
CENTERS={'alpha':(-60.,-40.),'beta':(-120.,130.),'ppii':(-75.,145.)}
AXIS=np.linspace(-5,5,5)
def interp(grid,x,y):
 x=np.asarray(x);y=np.asarray(y);i=np.clip(np.floor((x+5)/2.5).astype(int),0,3);j=np.clip(np.floor((y+5)/2.5).astype(int),0,3);u=(x-AXIS[i])/2.5;v=(y-AXIS[j])/2.5
 return (1-u)*(1-v)*grid[i,j]+u*(1-v)*grid[i+1,j]+(1-u)*v*grid[i,j+1]+u*v*grid[i+1,j+1]

def main():
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--csv',type=Path,required=True);ap.add_argument('--model',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args()
 if a.output.exists():ap.error('Choose NEW output')
 if sha(a.csv)!=HASH:raise ValueError('Final atlas hash mismatch')
 d=pd.read_csv(a.csv,usecols=['pdb_id','chain','res_idx','res_name','phi_deg','psi_deg','tau_deg'],dtype={'pdb_id':str,'chain':str})
 if len(d)!=1636322 or d.pdb_id.nunique()!=7938 or d.duplicated(['pdb_id','chain','res_idx']).any():raise ValueError('Cohort audit failed')
 ala=d[d.res_name.eq('ALA')].copy()
 if not np.isfinite(ala[['phi_deg','psi_deg','tau_deg']].to_numpy()).all():raise ValueError('Nonfinite ALA data')
 with zipfile.ZipFile(a.model) as z:
  m=json.loads(z.read('MANIFEST.json'))
  if m.get('scope')!='EXPLORATORY_NUMERICAL_PRECISION_CHECK' or len(m['cases'])!=81 or not all(c['passed'] for c in m['cases']):raise ValueError('Requires accepted precision model')
  xml=z.read('baseline_system.xml');prmtop=z.read('system.prmtop');coords={c['case_id']:np.load(io.BytesIO(z.read('positions/'+c['case_id']+'.npy')),allow_pickle=False) for c in m['cases']}
 import hashlib,openmm as mm
 from openmm import app,unit
 if hashlib.sha256(xml).hexdigest()!='1053bcaeb97236cccf1f4520531c71e0575e4a2672b189867cb6e5d9d65c147f':raise ValueError('Assigned potential mismatch')
 out=a.output.resolve();out.mkdir(parents=True);(out/'positions').mkdir();(out/'system.prmtop').write_bytes(prmtop);(out/'baseline_system.xml').write_bytes(xml)
 top=app.AmberPrmtopFile(str(out/'system.prmtop')).topology;bonds=[(b[0].index,b[1].index) for b in top.bonds()];phi=m['mapping']['phi'];psi=m['mapping']['psi'];tau=m['mapping']['tau']
 report={'status':'RUNNING','scope':'POST_HOC_EXPLORATORY_DISTRIBUTION_MATCHED_ALA','runner_sha256':sha(__file__),'helper_sha256':sha(Path(__file__).with_name('geometry.py')),'atlas_sha256':HASH,'model_zip_sha256':sha(a.model),'openmm':mm.__version__,'platform':'Reference','grid_spacing_deg':2.5,'validation_points_per_bin':16,'planned_minimizations':492,'restraint_k':100000.,'minimizer_tolerance':.005,'force_rms_max':.01,'target_error_max_deg':.05,'interpolation_review_threshold_deg':.01,'nodes':[],'regions':{}}
 def save():(out/'MANIFEST.json').write_text(json.dumps(report,indent=2)+'\n')
 def bundle():
  with zipfile.ZipFile(out/'MATCHED_SAMPLING_RETURN.zip','w',zipfile.ZIP_DEFLATED) as z:
   for f in sorted(out.rglob('*')):
    if f.is_file() and f.suffix!='.zip':z.write(f,str(f.relative_to(out)))
 save();records=[];rng=np.random.default_rng(20261006)
 try:
  for region,(pc,vc) in CENTERS.items():
   corner_reports=[]
   for dp,dv in [(10,10),(10,-10),(-10,10),(-10,-10)]:
    rows=[c for c in m['cases'] if c['region']==region and c['offset_phi']==dp and c['offset_psi']==dv];start=min(rows,key=lambda c:c['energy_kj_mol']);q0=coords[start['case_id']]
    p=pc+dp;v=vc+dv;s=mm.XmlSerializer.deserialize(xml.decode());f=mm.CustomTorsionForce('k*(1-cos(theta-target))');f.addGlobalParameter('k',100000.);f.addPerTorsionParameter('target');f.addTorsion(*phi,[np.deg2rad(p)]);f.addTorsion(*psi,[np.deg2rad(v)]);f.setForceGroup(31);s.addForce(f);integ=mm.VerletIntegrator(.001*unit.picoseconds);ctx=mm.Context(s,integ,mm.Platform.getPlatformByName('Reference'))
    grid=np.empty((5,5));validation=[];all_pass=True
    targets=[('grid',i,j,float(x),float(y)) for i,x in enumerate(AXIS) for j,y in enumerate(AXIS)]+[('check',i,j,float(x),float(y)) for i,x in enumerate((AXIS[:-1]+AXIS[1:])/2) for j,y in enumerate((AXIS[:-1]+AXIS[1:])/2)]
    for kind,i,j,x,y in targets:
     ctx.setPositions(q0*unit.nanometer);f.setTorsionParameters(0,*phi,[np.deg2rad(p+x)]);f.setTorsionParameters(1,*psi,[np.deg2rad(v+y)]);f.updateParametersInContext(ctx);mm.LocalEnergyMinimizer.minimize(ctx,.005,100000)
     st=ctx.getState(getPositions=True,getForces=True,getEnergy=True);q=np.asarray(st.getPositions(asNumpy=True).value_in_unit(unit.nanometer));fr=np.asarray(st.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer));e=float(st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole));rms=float(np.sqrt(np.mean(fr**2)));err=max(abs(wrap(dih(q[phi])-(p+x))),abs(wrap(dih(q[psi])-(v+y))));bi=all(.05<np.linalg.norm(q[ii]-q[jj])<.20 for ii,jj in bonds);finite=bool(np.isfinite(q).all() and np.isfinite(fr).all() and np.isfinite(e));passed=bool(finite and bi and rms<=.01 and err<=.05);value=angle(q[tau]);all_pass=all_pass and passed
     node=dict(region=region,offset_phi=dp,offset_psi=dv,kind=kind,i=i,j=j,target_phi=p+x,target_psi=v+y,tau_deg=value,force_component_rms=rms,max_target_error_deg=err,energy_kj_mol=e,passed=passed);report['nodes'].append(node)
     np.save(out/'positions'/f'{region}_{dp}_{dv}_{kind}_{i}_{j}.npy',q)
     if kind=='grid':grid[i,j]=value
     else:validation.append(abs(float(interp(grid,x,y))-value))
     save()
    del ctx,integ
    maxerr=max(validation);dx=(ala.phi_deg-p+180)%360-180;dy=(ala.psi_deg-v+180)%360-180;b=ala[(dx>=-5)&(dx<5)&(dy>=-5)&(dy<5)].copy();b['model_tau_deg']=interp(grid,dx.loc[b.index].to_numpy(),dy.loc[b.index].to_numpy());g=b.groupby('pdb_id')[['tau_deg','model_tau_deg']].mean();g['residual_deg']=g.tau_deg-g.model_tau_deg
    for pdb,row in g.iterrows():records.append(dict(region=region,offset_phi=dp,offset_psi=dv,pdb_id=pdb,observed_tau_deg=row.tau_deg,predicted_tau_deg=row.model_tau_deg,residual_deg=row.residual_deg))
    corner_reports.append(dict(offset_phi=dp,offset_psi=dv,residues=len(b),structures=len(g),all_nodes_pass=all_pass,max_midpoint_interpolation_error_deg=maxerr,observed_tau_deg=float(g.tau_deg.mean()),matched_model_tau_deg=float(g.model_tau_deg.mean()),exact_corner_model_tau_deg=start['tau_deg']))
    print(f'{region} {dp:+d},{dv:+d}: nodes_pass={all_pass} interpolation_error={maxerr:.6g}',flush=True)
   signs=np.array([1,-1,-1,1])/4;obs=float(signs@np.array([c['observed_tau_deg'] for c in corner_reports]));pred=float(signs@np.array([c['matched_model_tau_deg'] for c in corner_reports]));enough=all(c['residues']>=50 and c['structures']>=20 for c in corner_reports);modelok=all(c['all_nodes_pass'] and c['max_midpoint_interpolation_error_deg']<=.01 for c in corner_reports)
   rr=pd.DataFrame([r for r in records if r['region']==region]);ids=sorted(rr.pdb_id.unique());matrix=np.stack([rr[(rr.offset_phi==c['offset_phi'])&(rr.offset_psi==c['offset_psi'])].set_index('pdb_id').residual_deg.reindex(ids).to_numpy() for c in corner_reports],axis=1);valid=np.isfinite(matrix);values=np.nan_to_num(matrix);boots=[]
   if enough and modelok:
    for _ in range(2000):
     weights=np.bincount(rng.integers(0,len(ids),len(ids)),minlength=len(ids));den=weights@valid
     if np.all(den>0):boots.append(float(signs@((weights@values)/den)))
   report['regions'][region]=dict(corners=corner_reports,support_screen_pass=enough,model_interpolation_screen_pass=modelok,observed_contrast_deg=obs,matched_model_contrast_deg=pred if modelok else None,observed_minus_model_contrast_deg=obs-pred if modelok else None,residual_pdb_bootstrap_95_interval_deg=np.quantile(boots,[.025,.975]).tolist() if len(boots)>=1900 else None,midpoint_error_summary_deg=float(sum(c['max_midpoint_interpolation_error_deg'] for c in corner_reports)/4),midpoint_error_note='Measured check-point errors only; not a rigorous bound between validation points.');save()
  pd.DataFrame(records).to_csv(out/'matched_corner_structure_means.csv',index=False);report['status']='COMPLETE_REVIEW_REQUIRED';report['interpretation']='Approximate distribution-matched predictions using validated bilinear grids and identical within-PDB then across-PDB weighting. Observational composition, refinement and homology remain unresolved. No new model fitting or force-field tuning.';save();bundle();print(out/'MATCHED_SAMPLING_RETURN.zip')
 except Exception as e:report.update(status='FAIL',error=str(e));save();bundle();raise
if __name__=='__main__':main()
