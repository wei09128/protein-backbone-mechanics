"""Exploratory resolution interaction at the fixed PHENIX build cutoff."""
import argparse,hashlib,json,sys
from pathlib import Path
import numpy as np,pandas as pd
sys.path.insert(0,str(Path(__file__).parent/'source_modules'))
from group_audit import fit_boot
BANDS=['le1.0','gt1.0_le1.5','gt1.5_le2.0'];YCOLS=['b_composite','b_tau_deg','b_angle_CaCN','b_angle_CA_C_O','b_angle_CNCa']
def bands(x):return pd.cut(x,[0,1,1.5,2],labels=BANDS)
def main(a):
 d=pd.read_csv(a.scores,sep='\t');w=d[(d.family=='PHENIX')&d.phenix_build.between(1455,2855)&d.resolution.notna()&d.b_composite.notna()].copy();w['band']=bands(w.resolution);w=w[w.band.notna()];assert np.isfinite(w[YCOLS]).all().all()
 x=(w.phenix_build.to_numpy()-2155)/700;p=(x>=0).astype(float);X=[];names=[];idx=[]
 for band in BANDS:
  flag=w.band.eq(band).to_numpy(float);left=int(((p==0)&(flag==1)).sum());right=int(((p==1)&(flag==1)).sum());assert min(left,right)>=10,('Too few structures',band,left,right)
  for label,v in [('intercept',flag),('jump',flag*p),('left_slope',flag*x),('slope_change',flag*x*p),('resolution',flag*(w.resolution.to_numpy()-w.loc[w.band==band,'resolution'].mean()))]:
   if label=='jump':idx.append(len(X))
   X.append(v);names.append(band+':'+label)
 X=np.column_stack(X);info,b,draw=fit_boot(X,w[YCOLS],w.sequence_group,a.draws,20261110,idx[0]);out={}
 for j,y in enumerate(YCOLS):
  out[y]={}
  for band,k in zip(BANDS,idx):out[y][band]={'estimate':float(b[k,j]),'ci95':np.quantile(draw[:,k,j],[.025,.975]).tolist(),'n_structures':int(w.band.eq(band).sum()),'n_groups':int(w.loc[w.band.eq(band),'sequence_group'].nunique()),'n_left':int((w.band.eq(band)&w.phenix_build.lt(2155)).sum()),'n_right':int((w.band.eq(band)&w.phenix_build.ge(2155)).sum())}
  k=idx[2];l=idx[0];out[y]['lower_resolution_minus_atomic']={'estimate':float(b[k,j]-b[l,j]),'ci95':np.quantile(draw[:,k,j]-draw[:,l,j],[.025,.975]).tolist()}
 result={'status':'EXPLORATORY_RESOLUTION_INTERACTION_COMPLETED','cutoff_build':2155,'bandwidth':700,'sample':info,'terms':out,'source_sha256':hashlib.sha256(a.scores.read_bytes()).hexdigest(),'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'scope':['Common complete-composite mask','Structure-weighted regression with sequence-group bootstrap; all band parameters fitted jointly','Interactions compare effects directly; significance differences are not effect differences','Archive effects do not independently estimate controlled transmission','Small atomic-resolution sample and observational confounding remain']}
 a.out.mkdir(parents=True,exist_ok=False);(a.out/'RESOLUTION_RDD.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(out['b_composite'],indent=2))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--scores',type=Path,default=Path(__file__).parent/'inputs/grouped_structure_scores.tsv');p.add_argument('--out',type=Path,required=True);p.add_argument('--draws',type=int,default=1000);main(p.parse_args())
