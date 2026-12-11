#!/usr/bin/env python3
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[key]='2'
import argparse,json,zipfile
from pathlib import Path
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from sklearn.linear_model import Ridge
from fourier import basis,sha,structure_errors
HERE=Path(__file__).resolve().parent
# Disjoint diagnostic regions: not established mechanistic boundaries.
def region(p,s):
 r=np.full(len(p),'other',dtype=object)
 r[(p>=-180)&(p<-90)&((s>=90)|(s<-150))]='beta_box'
 r[(p>=-90)&(p<-30)&(s>=-80)&(s<20)]='alphaR_outer'
 r[(p>=-75)&(p<-45)&(s>=-60)&(s<-20)]='alphaR_core'
 r[(p>=60)&(p<110)]='positive_phi_band'
 return r

def ci(v,rng):
 v=np.asarray(v);b=np.array([rng.choice(v,len(v),replace=True).mean() for _ in range(2000)])
 return float(v.mean()),*np.quantile(b,[.025,.975]).tolist()

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--csv',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args()
 if a.output.exists():ap.error('Choose a new output directory')
 meta=json.loads((HERE/'evidence/MANIFEST.json').read_text());assert sha(a.csv)==meta['csv_sha256'],'Atlas hash differs'
 cols=['pdb_id','chain','res_idx','res_name','phi_deg','psi_deg','tau_deg'];df=pd.read_csv(a.csv,usecols=cols,dtype={'pdb_id':str,'chain':str});assert len(df)==1636322 and df.pdb_id.nunique()==7938
 assert not df.duplicated(['pdb_id','chain','res_idx']).any();assert np.isfinite(df[['phi_deg','psi_deg','tau_deg']]).all().all()
 part=pd.read_csv(HERE/'evidence/partition.csv',dtype=str);assert sha(HERE/'evidence/partition.csv')==meta['partition_sha256'];assert set(part.pdb_id)==set(df.pdb_id);df['split']=df.pdb_id.map(part.set_index('pdb_id')['split']);out=a.output;out.mkdir(parents=True)
 train=df[df.split=='train'].sample(n=100000,random_state=20261006);test=df[df.split=='test'].copy();mods={};errors={}
 for label,joint in [('additive',False),('joint',True)]:
  spec=meta['selected'][label];k=spec['harmonics'];m=Ridge(alpha=spec['alpha']).fit(basis(train.phi_deg,train.psi_deg,k,joint),train.tau_deg);mods[label]=(m,k,joint);errors[label]=structure_errors(m,test,k,joint,'tau_deg');pred=[]
  for start in range(0,len(test),10000):
   q=test.iloc[start:start+10000];pred.extend(m.predict(basis(q.phi_deg,q.psi_deg,k,joint)))
  test[label]=pred
  np.savez(out/(label+'_model.npz'),coef=m.coef_,intercept=m.intercept_,harmonics=k,alpha=spec['alpha'])
 old=pd.read_csv(HERE/'evidence/test_structure_errors.csv',dtype={'pdb_id':str}).set_index('pdb_id');err=max(float(np.max(np.abs(errors[l].mse.reindex(old.index)-old[l+'_mse']))) for l in mods)
 report={'status':'RUNNING','atlas_sha256':sha(a.csv),'partition_sha256':sha(HERE/'evidence/partition.csv'),'runner_sha256':sha(__file__),'selected':meta['selected'],'max_reproduced_structure_MSE_error':err,'software':{'numpy':np.__version__,'pandas':pd.__version__},'regions':'Disjoint exploratory boxes: alphaR core [-75,-45)x[-60,-20); outer [-90,-30)x[-80,20) minus core; beta [-180,-90)x([90,180) or [-180,-150)); positive phi [60,110); other. No wall mechanism assumed.','residue_groups':'GLY; PRO; ILE/VAL beta-branched; OTHER includes THR','limitations':['PDB split is not homology disjoint','Post hoc on previously inspected test set','Fourier benchmark, not historical GAM replication','Bootstrap conditional on fitted models; no training uncertainty','Map amplitude is not held-out predictive gain','No causal or oxygen-led mechanism conclusion']}
 if err>1e-5:
  report['status']='STOP_REPRODUCTION_MISMATCH';(out/'SUMMARY.json').write_text(json.dumps(report,indent=2));raise ValueError('Held-out predictions differ from saved run; inspect before plotting')
 print('REPRODUCTION_PASS',err,flush=True)
 edges=np.arange(-180,181,10);cent=(edges[:-1]+edges[1:])/2;P,S=np.meshgrid(cent,cent);grid=pd.DataFrame({'phi':P.ravel(),'psi':S.ravel()});maps={}
 for l,(m,k,j) in mods.items():maps[l]=m.predict(basis(grid.phi,grid.psi,k,j)).reshape(P.shape)
 maps['difference']=maps['joint']-maps['additive'];support=df[df.split=='train'].copy();support['pb']=np.minimum(((support.phi_deg+180)%360//10).astype(int),35);support['sb']=np.minimum(((support.psi_deg+180)%360//10).astype(int),35)
 stats=support.groupby(['sb','pb']).agg(n=('tau_deg','size'),pdbs=('pdb_id','nunique'),mean_tau=('tau_deg','mean'));n=np.zeros(P.shape);npdb=n.copy();mean=np.full(P.shape,np.nan)
 for (s,p),v in stats.iterrows():n[s,p]=v['n'];npdb[s,p]=v.pdbs;mean[s,p]=v.mean_tau
 mask=(n>=50)&(npdb>=20);grid['train_n']=n.ravel();grid['train_pdbs']=npdb.ravel();grid['supported']=mask.ravel();grid['mean_tau']=mean.ravel()
 for l,v in maps.items():grid[l]=v.ravel()
 grid.to_csv(out/'maps.csv',index=False)
 def mapplot(ax,v,title,div=False):
  masked=np.where(mask,v,np.nan);lim=np.nanmax(np.abs(masked)) if div else None
  im=ax.pcolormesh(edges,edges,masked,cmap='coolwarm' if div else 'viridis',vmin=-lim if div else None,vmax=lim if div else None);ax.contour(P,S,np.log1p(n),levels=[np.log1p(x) for x in [50,200,1000]],colors='k',linewidths=.45);ax.set(xlabel='phi (deg)',ylabel='psi (deg)',title=title);ax.set_aspect('equal');plt.colorbar(im,ax=ax,label='deg')
 fig,ax=plt.subplots(figsize=(5,4));mapplot(ax,mean,'C: training atlas mean tau');fig.tight_layout();fig.savefig(out/'panel_C.png',dpi=220);plt.close(fig)
 fig,axs=plt.subplots(1,3,figsize=(14,4))
 for ax,l,title in zip(axs,['additive','joint','difference'],['Additive','Joint','Joint minus additive']):mapplot(ax,maps[l],title,l=='difference')
 fig.tight_layout();fig.savefig(out/'panel_D.png',dpi=220);plt.close(fig)
 test['difference']=test.joint-test.additive;test['gain']=(test.tau_deg-test.additive)**2-(test.tau_deg-test.joint)**2;test['region']=region(test.phi_deg.to_numpy(),test.psi_deg.to_numpy());test['residue_group']=np.select([test.res_name.eq('GLY'),test.res_name.eq('PRO'),test.res_name.isin(['ILE','VAL'])],['GLY','PRO','ILE_VAL'],default='OTHER')
 test['pb']=((test.phi_deg+180)%360//10).astype(int);test['sb']=((test.psi_deg+180)%360//10).astype(int);test['supported']=mask[test.sb.to_numpy(),test.pb.to_numpy()];test['abs_difference']=abs(test.difference);records=[];rng=np.random.default_rng(20261007)
 for category in ['region','residue_group']:
  for label,q in test.groupby(category):
   # Gain uses all subgroup test rows; amplitude uses only training-supported bins.
   g=q.groupby('pdb_id').gain.mean();amp=q[q.supported].groupby('pdb_id')[['difference','abs_difference']].mean();row={'category':category,'label':label,'residues':len(q),'pdbs':len(g),'supported_residues':int(q.supported.sum()),'amplitude_pdbs':len(amp)}
   for name,v in [('gain_deg2',g),('signed_difference_deg',amp.difference),('mean_abs_difference_deg',amp.abs_difference)]:
    if len(v)>=20:row[name],row[name+'_lo'],row[name+'_hi']=ci(v,rng)
    else:row[name]=row[name+'_lo']=row[name+'_hi']=None
   records.append(row)
 summaries=pd.DataFrame(records);summaries.to_csv(out/'subgroups.csv',index=False)
 for panel,cat in [('G','region'),('H','residue_group')]:
  q=summaries[summaries.category==cat];fig,axs=plt.subplots(1,2,figsize=(11,4))
  for ax,col,title in zip(axs,['mean_abs_difference_deg','gain_deg2'],['Supported map difference amplitude (deg)','Held-out equal-PDB MSE gain (deg²)']):
   vals=q[col].to_numpy(float);lo=q[col+'_lo'].to_numpy(float);hi=q[col+'_hi'].to_numpy(float);ax.errorbar(np.arange(len(q)),vals,yerr=[vals-lo,hi-vals],fmt='o',capsize=3);ax.set_xticks(np.arange(len(q)),q.label,rotation=25,ha='right');ax.axhline(0,color='gray',lw=.7);ax.set_title(title)
  fig.tight_layout();fig.savefig(out/('panel_'+panel+'.png'),dpi=220);plt.close(fig)
 tuning=pd.read_csv(HERE/'evidence/tuning.csv');fig,ax=plt.subplots(figsize=(6,4))
 for l,q in tuning.groupby('model'):
  v=q.groupby('harmonics').validation_structure_mse.min();ax.plot(v.index,v.values,'o-',label=l)
 ax.set(xlabel='Harmonics',ylabel='Validation equal-PDB MSE (deg²)',title='F: saved validation tuning, minimum over penalties');ax.legend();fig.tight_layout();fig.savefig(out/'panel_F.png',dpi=220);plt.close(fig)
 g=test.groupby('pdb_id').gain.mean();gain,lo,hi=ci(g,rng)
 fig,axs=plt.subplots(1,2,figsize=(9,4));axs[0].bar(['Additive','Joint'],[float(errors[l].mse.mean()) for l in ['additive','joint']]);axs[0].set_ylabel('Held-out equal-PDB MSE (deg²)')
 boot_rng=np.random.default_rng(20261007);arr=g.to_numpy();boots=np.array([boot_rng.choice(arr,len(arr),replace=True).mean() for _ in range(2000)]);axs[1].hist(boots,bins=40);axs[1].axvline(0,color='k');axs[1].set_xlabel('Paired gain (deg²)');fig.tight_layout();fig.savefig(out/'panel_E.png',dpi=220);plt.close(fig)
 report.update(status='COMPLETE_REVIEW_REQUIRED',heldout_gain_deg2=gain,conditional_PDB_bootstrap_95CI=[lo,hi],training_support_bins=int(mask.sum()),support_rule='10 degree bins: >=50 training residues and >=20 training PDBs; exploratory support threshold')
 (out/'SUMMARY.json').write_text(json.dumps(report,indent=2));test.groupby('pdb_id').gain.mean().to_csv(out/'test_PDB_gain.csv');print(json.dumps(report,indent=2))
 with zipfile.ZipFile(out/'RETURN_TO_CHAT.zip','w',zipfile.ZIP_DEFLATED) as z:
  for f in out.iterdir():
   if f.suffix in ['.json','.csv','.png','.npz']:z.write(f,f.name)
 print('UPLOAD:',out/'RETURN_TO_CHAT.zip')
if __name__=='__main__':main()
