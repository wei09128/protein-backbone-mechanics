#!/usr/bin/env python3
import os
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[k]='2'
import argparse,json,zipfile
from pathlib import Path
import numpy as np,pandas as pd
from fourier import basis,sha
HERE=Path(__file__).resolve().parent;E=HERE/'evidence'
def classify(p):
 text=''
 with p.open(errors='replace') as f:
  for line in f:
   if line.startswith('REMARK   3   PROGRAM'):text+=' '+line.upper()
   if line.startswith('CRYST1'):break
 hits=[x for x in ['PHENIX','REFMAC','CNS','X-PLOR','BUSTER','SHELXL','TNT'] if x in text]
 return hits[0] if len(hits)==1 else 'MULTIPLE' if hits else 'UNKNOWN'
def bootmean(v,rng):
 v=np.asarray(v);b=[rng.choice(v,len(v)).mean() for _ in range(2000)];return [float(v.mean()),*np.quantile(b,[.025,.975]).tolist()]
def contrasts(q,rng):
 keys=[(10,10),(10,-10),(-10,10),(-10,-10)];ids=np.array(sorted(q.pdb_id.unique()));arr=[];counts=[]
 for a,b in keys:
  v=q[(q.offset_phi==a)&(q.offset_psi==b)].set_index('pdb_id');counts.append(len(v));arr.append(v[['observed_tau_deg','predicted_tau_deg','residual_deg']].reindex(ids).to_numpy())
 if min(counts)<20:return {'status':'INSUFFICIENT_SUPPORT','corner_PDB_counts':counts}
 a=np.stack(arr,axis=1);valid=np.isfinite(a);vals=np.nan_to_num(a);sign=np.array([1,-1,-1,1])/4;point=sign@np.nanmean(a,axis=0);bb=[]
 for _ in range(2000):
  w=np.bincount(rng.integers(0,len(ids),len(ids)),minlength=len(ids));den=np.einsum('i,ijk->jk',w,valid)
  if np.all(den>0):bb.append(sign@(np.einsum('i,ijk->jk',w,vals)/den))
 interval=np.quantile(bb,[.025,.975],axis=0)
 return {'status':'COMPLETE','corner_PDB_counts':counts,'PDBs_union':len(ids),'observed_contrast_deg':float(point[0]),'matched_model_contrast_deg':float(point[1]),'residual_contrast_deg':float(point[2]),'residual_95CI':interval[:,2].tolist(),'valid_bootstraps':len(bb)}
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--csv',type=Path,required=True);ap.add_argument('--pdb-dir',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args()
 if a.output.exists():ap.error('Choose new output')
 assert sha(a.csv)==json.loads((E/'SUMMARY.json').read_text())['atlas_sha256'],'Atlas hash mismatch'
 df=pd.read_csv(a.csv,usecols=['pdb_id','phi_deg','psi_deg','tau_deg'],dtype={'pdb_id':str});df.pdb_id=df.pdb_id.str.upper();assert len(df)==1636322 and df.pdb_id.nunique()==7938
 resolution=pd.read_csv(E/'resolutions.csv',dtype={'pdb_id':str});resolution.pdb_id=resolution.pdb_id.str.upper();assert not resolution.pdb_id.duplicated().any()
 files={}
 for p in a.pdb_dir.rglob('*'):
  if p.is_file() and p.suffix.lower()=='.pdb':
   key=p.stem.upper()
   if key in files:raise ValueError('Ambiguous duplicate PDB cache key '+key)
   files[key]=p
 rows=[]
 for i,pdb in enumerate(sorted(df.pdb_id.unique())):
  p=files.get(pdb);rows.append({'pdb_id':pdb,'software':classify(p) if p else 'MISSING','pdb_sha256':sha(p) if p else None})
  if i%2000==0:print('METADATA',i,flush=True)
 md=pd.DataFrame(rows).merge(resolution,on='pdb_id',how='left',validate='one_to_one');md['resolution_stratum']=np.select([md.resolution.le(1.5),md.resolution.gt(1.5)&md.resolution.le(2)],['<=1.5A','>1.5-2.0A'],default='OTHER_OR_MISSING');out=a.output;out.mkdir(parents=True);md.to_csv(out/'metadata.csv',index=False)
 masks={'ALL':np.ones(len(md),bool),'resolution:<=1.5A':md.resolution_stratum.eq('<=1.5A'),'resolution:>1.5-2.0A':md.resolution_stratum.eq('>1.5-2.0A'),'software:PHENIX':md.software.eq('PHENIX'),'software:REFMAC':md.software.eq('REFMAC')};rng=np.random.default_rng(20261007)
 corners=pd.read_csv(E/'matched_corner_structure_means.csv',dtype={'pdb_id':str});corners.pdb_id=corners.pdb_id.str.upper();matched=[]
 for label,mask in masks.items():
  ids=set(md.loc[mask,'pdb_id'])
  for reg in ['alpha','beta','ppii']:
   q=corners[(corners.region==reg)&corners.pdb_id.isin(ids)];matched.append({'stratum':label,'region':reg,**contrasts(q,rng)})
 (out/'matched_contrasts.json').write_text(json.dumps(matched,indent=2))
 part=pd.read_csv(E/'partition.csv',dtype=str);part.pdb_id=part.pdb_id.str.upper();assert set(part.pdb_id)==set(df.pdb_id);test=df[df.pdb_id.isin(part.loc[part['split']=='test','pdb_id'])].copy()
 for l,j in [('additive',False),('joint',True)]:
  m=np.load(E/(l+'_model.npz'));pred=[]
  for start in range(0,len(test),10000):
   q=test.iloc[start:start+10000];pred.extend(basis(q.phi_deg,q.psi_deg,int(m['harmonics']),j)@m['coef']+m['intercept'])
  test[l+'_se']=(test.tau_deg-np.array(pred))**2
 g=test.groupby('pdb_id')[['additive_se','joint_se']].mean();g['gain']=g.additive_se-g.joint_se;g.to_csv(out/'test_PDB_errors.csv');gains=[]
 for label,mask in masks.items():
  v=g[g.index.isin(md.loc[mask,'pdb_id'])]
  if len(v)<20:gains.append({'stratum':label,'status':'INSUFFICIENT_SUPPORT','PDBs':len(v)});continue
  point,lo,hi=bootmean(v.gain,rng);gains.append({'stratum':label,'status':'COMPLETE','PDBs':len(v),'additive_MSE_deg2':float(v.additive_se.mean()),'joint_MSE_deg2':float(v.joint_se.mean()),'gain_deg2':point,'conditional_95CI':[lo,hi]})
 assert abs(g.gain.mean()-.10605072015378307)<1e-8,'Saved-model reproduction failed'
 report={'status':'COMPLETE_REVIEW_REQUIRED','runner_sha256':sha(__file__),'atlas_sha256':sha(a.csv),'resolution_source_sha256':sha(E/'resolutions.csv'),'gain_results':gains,'metadata_counts':md.software.value_counts().to_dict(),'resolution_counts':md.resolution_stratum.value_counts().to_dict(),'homology_status':'PENDING_NO_AUDITED_GROUP_MAP','limitations':['Strata use frozen global models; no stratum-specific fitting','Matched predictions use same saved within-PDB corner averages as original','Header software does not establish restraint library used','PDB-disjoint, not homology-disjoint','Post hoc exploratory; bootstrap conditional on predictions; no multiplicity adjustment','Resolution bins exclude values outside bounds; missing and multiple software labels excluded from named software strata','Stratification cannot eliminate refinement bias or identify environment causality']}
 (out/'SUMMARY.json').write_text(json.dumps(report,indent=2))
 with zipfile.ZipFile(out/'RETURN_TO_CHAT.zip','w',zipfile.ZIP_DEFLATED) as z:
  for f in out.iterdir():
   if f.suffix in ['.csv','.json']:z.write(f,f.name)
 print('UPLOAD',out/'RETURN_TO_CHAT.zip',flush=True)
if __name__=='__main__':main()
