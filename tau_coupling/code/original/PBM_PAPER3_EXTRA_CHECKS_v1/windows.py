import argparse,json,zipfile
from pathlib import Path
import numpy as np,pandas as pd
from fourier import sha
from stratify import contrasts
p=argparse.ArgumentParser();p.add_argument('--csv',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();assert sha(a.csv)=='8171d49b54b7efdcda303365a0d32fb439076925f0278f8d865785d4e9d6f2b8';a.output.mkdir(parents=True,exist_ok=False)
m=json.loads((Path(__file__).parent/'evidence/matched_grid.json').read_text());assert len(m['nodes'])==492 and all(n['passed'] for n in m['nodes']);d=pd.read_csv(a.csv,usecols=['pdb_id','res_name','phi_deg','psi_deg','tau_deg'],dtype={'pdb_id':str});d=d[d.res_name.eq('ALA')];records=[];summ=[];rng=np.random.default_rng(20261007)
for h in [3,5]:
 for reg,(pc,sc) in {'alpha':(-60,-40),'beta':(-120,130),'ppii':(-75,145)}.items():
  counts=[]
  for dp,ds in [(10,10),(10,-10),(-10,10),(-10,-10)]:
   nodes=[n for n in m['nodes'] if n['region']==reg and n['offset_phi']==dp and n['offset_psi']==ds];checks=[n for n in nodes if n['kind']=='check'];grid=np.empty((5,5))
   for n in nodes:
    if n['kind']=='grid':grid[n['i'],n['j']]=n['tau_deg']
   dx=(d.phi_deg-pc-dp+180)%360-180;dy=(d.psi_deg-sc-ds+180)%360-180;q=d[(dx>=-h)&(dx<h)&(dy>=-h)&(dy<h)].copy();x=dx.loc[q.index].to_numpy();y=dy.loc[q.index].to_numpy();assert np.all(abs(x)<=5)&np.all(abs(y)<=5)
   i=np.clip(np.floor((x+5)/2.5).astype(int),0,3);j=np.clip(np.floor((y+5)/2.5).astype(int),0,3);u=(x-(-5+2.5*i))/2.5;v=(y-(-5+2.5*j))/2.5;q['predicted_tau_deg']=(1-u)*(1-v)*grid[i,j]+u*(1-v)*grid[i+1,j]+(1-u)*v*grid[i,j+1]+u*v*grid[i+1,j+1];g=q.groupby('pdb_id')[['tau_deg','predicted_tau_deg']].mean().rename(columns={'tau_deg':'observed_tau_deg'});g['residual_deg']=g.observed_tau_deg-g.predicted_tau_deg;counts.append(len(q))
   for pdb,row in g.iterrows():records.append({'half_width_deg':h,'region':reg,'offset_phi':dp,'offset_psi':ds,'pdb_id':pdb,**row.to_dict()})
  rr=pd.DataFrame([r for r in records if r['half_width_deg']==h and r['region']==reg]);r=contrasts(rr,rng);r['corner_residue_counts']=counts
  if min(counts)<50:r['status']='INSUFFICIENT_RESIDUE_SUPPORT';r['residual_95CI']=None
  if h==5:assert abs(r['residual_contrast_deg']-m['regions'][reg]['observed_minus_model_contrast_deg'])<1e-9
  summ.append({'half_width_deg':h,'region':reg,**r})
(a.output/'SUMMARY.json').write_text(json.dumps({'status':'COMPLETE_REVIEW_REQUIRED','atlas_sha256':sha(a.csv),'grid_sha256':sha(Path(__file__).parent/'evidence/matched_grid.json'),'results':summ,'limitations':['Exploratory window sensitivity','No extrapolation; +/-7 not evaluated','Interpolation checks inherited; no new minimizations','Composition and refinement limitations remain']},indent=2));pd.DataFrame(records).to_csv(a.output/'corner_means.csv',index=False)
with zipfile.ZipFile(a.output/'RETURN_TO_CHAT.zip','w',zipfile.ZIP_DEFLATED) as z:
 for f in a.output.iterdir():
  if f.suffix in ['.json','.csv']:z.write(f,f.name)
print(a.output/'RETURN_TO_CHAT.zip')
