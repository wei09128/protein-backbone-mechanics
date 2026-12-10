"""Cluster-bootstrap sensitivity of supplied corrected structure scores."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import chi2
OUTCOMES=['b_composite','b_tau_deg','b_angle_CaCN','b_angle_CA_C_O','b_angle_CNCa']

def fit_boot(X,Y,groups,n_boot,seed,index):
 X=np.asarray(X,float);Y=np.asarray(Y,float)
 if Y.ndim==1:Y=Y[:,None]
 assert np.isfinite(X).all() and np.isfinite(Y).all() and np.linalg.matrix_rank(X)==X.shape[1]
 codes,labels=pd.factorize(groups,sort=True);ng=len(labels);p=X.shape[1];q=Y.shape[1]
 xx=np.zeros((ng,p,p));xy=np.zeros((ng,p,q));np.add.at(xx,codes,X[:,:,None]*X[:,None,:]);np.add.at(xy,codes,X[:,:,None]*Y[:,None,:])
 beta=np.linalg.lstsq(X,Y,rcond=None)[0];rng=np.random.default_rng(seed)
 counts=rng.multinomial(ng,np.full(ng,1/ng),size=n_boot).astype(float)
 grams=(counts@xx.reshape(ng,-1)).reshape(n_boot,p,p);rhs=(counts@xy.reshape(ng,-1)).reshape(n_boot,p,q)
 valid=np.linalg.matrix_rank(grams)==p;draw=np.linalg.solve(grams[valid],rhs[valid])
 b=beta[index];d=draw[:,index,:];interval=np.quantile(d,[.025,.975],axis=0)
 return {'n_structures':len(X),'n_groups':ng,'bootstrap_draws_requested':n_boot,'bootstrap_draws_valid':int(valid.sum()),'estimate':b.tolist(),'ci95_low':interval[0].tolist(),'ci95_high':interval[1].tolist()},beta,draw

def rdd(d,cut,h,nboot,seed):
 w=d[(d.family=='PHENIX')&d.phenix_build.notna()&d.resolution.notna()&d.b_composite.notna()&(abs(d.phenix_build-cut)<=h)]
 x=(w.phenix_build.to_numpy(float)-cut)/h;post=(x>=0).astype(float)
 X=np.column_stack([np.ones(len(w)),post,x,x*post,w.resolution.to_numpy(float)-1.8])
 r,_,_=fit_boot(X,w.b_composite,w.sequence_group,nboot,seed,1);r.update(n_left=int((x<0).sum()),n_right=int((x>=0).sum()));return r

def did(d,switch,nboot,seed):
 win=pd.Timedelta(days=int(365.25*3));w=d[d.family.isin(['PHENIX','REFMAC'])&d.dep_date.notna()&d.resolution.notna()&d.b_composite.notna()&(d.dep_date>=switch-win)&(d.dep_date<switch+win)]
 t=(w.family=='PHENIX').to_numpy(float);post=(w.dep_date>=switch).to_numpy(float)
 X=np.column_stack([np.ones(len(w)),t,post,t*post,w.resolution.to_numpy(float)-1.8]);r,_,_=fit_boot(X,w.b_composite,w.sequence_group,nboot,seed,3);r['cutoff_date']=switch.date().isoformat();r['cutoff_datetime']=switch.isoformat();return r

def event(d,last,nboot,seed):
 w=d[d.family.isin(['PHENIX','REFMAC'])&d.dep_date.notna()&d.resolution.notna()&d.b_composite.notna()].copy();w['year']=w.dep_date.dt.year;w=w[w.year.between(2011,last)]
 years=sorted(w.year.unique());ref=2014;ph=(w.family=='PHENIX').to_numpy(float);X=[np.ones(len(w))];names=['const']
 for yr in years[1:]:X.append((w.year==yr).to_numpy(float));names.append('year_'+str(yr))
 X.append(ph);names.append('phenix')
 for yr in years:
  if yr!=ref:X.append(ph*(w.year==yr).to_numpy(float));names.append('g_'+str(yr))
 X.append(w.resolution.to_numpy(float)-1.8);names.append('resolution');X=np.column_stack(X);Y=w[OUTCOMES].to_numpy(float)
 assert np.isfinite(Y).all(),'Term decomposition requires common complete-composite mask'
 info,b,draw=fit_boot(X,Y,w.sequence_group,nboot,seed,0);info.pop('estimate');info.pop('ci95_low');info.pop('ci95_high');out={}
 for j,y in enumerate(OUTCOMES):
  terms={}
  for k,name in enumerate(names):
   if name.startswith('g_'):
    lo,hi=np.quantile(draw[:,k,j],[.025,.975]);terms[name]={'estimate':float(b[k,j]),'ci95':[float(lo),float(hi)]}
  leadidx=[names.index('g_'+str(yr)) for yr in years if yr<ref];g=b[leadidx,j];samples=draw[:,leadidx,j];cov=np.cov(samples,rowvar=False);wald=float(g@np.linalg.pinv(cov)@g);df=int(np.linalg.matrix_rank(cov))
  se=np.std(samples,axis=0,ddof=1);zmax=np.max(abs((samples-g)/se),axis=1);crit=float(np.quantile(zmax,.95));sim=np.column_stack([g-crit*se,g+crit*se])
  out[y]={'coefficients':terms,'joint_leads_Wald':{'statistic':wald,'df':df,'asymptotic_p':float(chi2.sf(wald,df)),'scope':'Approximate Wald test using cluster-bootstrap covariance, not a proof/equivalence test of parallel trends'},'simultaneous_lead_intervals':{names[k]:list(map(float,v)) for k,v in zip(leadidx,sim)}}
 return {'reference_year':2014,'first_year':2011,'last_year':last,'common_composite_mask_for_all_terms':True,'sample':info,'outcomes':out}

def main(a):
 a.out.mkdir(exist_ok=False,parents=True);p=a.main_results;d=pd.read_csv(p/'structure_scores.tsv',sep='\t',dtype={'pdb_id':str});g=pd.read_csv(a.groups,sep='\t',dtype=str)
 assert not d.pdb_id.duplicated().any() and not g.pdb_id.duplicated().any()
 d=d.merge(g,on='pdb_id',how='left',validate='one_to_one');assert d.sequence_group.notna().all(),'Missing sequence assignments: no singleton fallback';d.dep_date=pd.to_datetime(d.dep_date,errors='coerce')
 original=json.loads((p/'RESULTS.json').read_text());expected=original['log']['features_sha256'];assert expected=='e905f8b8202903978fc8d284e50511ab7aa6a9f22b29e86caffd5bce426bd52b'
 events=json.loads((a.event_results/'EVENT_STUDY.json').read_text());assert events['source_sha256']==hashlib.sha256((p/'structure_scores.tsv').read_bytes()).hexdigest()
 res={'status':'GROUP_BOOTSTRAP_AUDIT_COMPLETED','source_scores_sha256':hashlib.sha256((p/'structure_scores.tsv').read_bytes()).hexdigest(),'group_map_sha256':hashlib.sha256(a.groups.read_bytes()).hexdigest(),'features_sha256':expected,'seed':a.seed,'n_boot':a.n_boot,'structures':len(d),'sequence_groups':d.sequence_group.nunique(),'missing_groups':0,'grouping':'MMseqs2 30% alignment identity, 80% bidirectional coverage; conservative structure connected components','rdd_resolution_adjusted':{},'did_resolution_adjusted':{},'events':{}}
 for h in [400,700,1100]:
  r=rdd(d,2155,h,a.n_boot,a.seed);old=original['results']['rdd_phenix_build'][f'b_composite|h={h}|resolution_covariate=True'];assert np.isclose(r['estimate'][0],old['estimate']);r['structure_bootstrap_ci95']=old['ci95'];res['rdd_resolution_adjusted'][str(h)]=r;print('RDD',h,r,flush=True)
 ph=d[(d.family=='PHENIX')&d.phenix_build.notna()&d.resolution.notna()]
 marker=ph.loc[ph.phenix_build>=2155,'dep_date'].quantile(.05)
 for date,label in [(marker,'sample_adoption_marker'),(pd.Timestamp('2015-09-02'),'documented_release_date_sensitivity')]:
  r=did(d,pd.Timestamp(date),a.n_boot,a.seed);
  if label=='sample_adoption_marker':assert np.isclose(r['estimate'][0],original['results']['did_phenix_vs_refmac']['b_composite|resolution_covariate=True']['estimate'],rtol=1e-10)
  res['did_resolution_adjusted'][label]=r;print('DiD',label,r,flush=True)
 for last in [2017,2020]:
  r=event(d,last,a.n_boot,a.seed);
  if last==2020:
   for k,v in events['A_event_study_gamma']['b_composite'].items():assert np.isclose(r['outcomes']['b_composite']['coefficients'][k]['estimate'],v['estimate'],rtol=1e-9,atol=1e-10)
  res['events'][str(last)]=r;print('ES',last,{y:rr['joint_leads_Wald']['asymptotic_p'] for y,rr in r['outcomes'].items()},flush=True)
 d.to_csv(a.out/'grouped_structure_scores.tsv',sep='\t',index=False)
 # Counts are descriptive usable counts relative to original row totals, not isolated altloc-loss rates.
 ledger=pd.read_csv(a.audit_dir/'source_ledger.tsv',sep='\t');ledger['pdb_id']=ledger.pdb_id.str.upper();tot=ledger.groupby('pdb_id')['rows'].sum().rename('source_rows');dd=d.join(tot,on='pdb_id')
 cov=dd.groupby('family').agg(scored_structures=('pdb_id','size'),source_rows=('source_rows','sum'),usable_tau_rows=('n_tau_deg','sum'),usable_ACN_rows=('n_angle_CaCN','sum'))
 cov['usable_ACN_fraction_of_source_rows']=cov.usable_ACN_rows/cov.source_rows;cov.to_csv(a.out/'coverage_by_family.tsv',sep='\t')
 res['coverage_scope']='Usable corrected term counts relative to original source rows; combines trans/context/term filters and blank selection. Original structure-level scores/row audit absent, so pure altloc selection loss by stratum cannot be isolated.'
 res['archive_contents_note']='Uploaded archive contains main corrected run, through-2020 event study, family trends and full extraction metadata. Newer scramble/PTRANS/through-2017 run folders are absent.'
 res['limitations']=['Exploratory observational comparison; group-bootstrap CIs do not remove confounding','Post-2018 REFMAC changes complicate the control group','External-cutoff DiD is a new sensitivity, not a replacement selected primary','Event-study term decomposition uses common complete-composite mask','No raw corrected per-residue feature file in this archive; score construction not independently rerun']
 (a.out/'GROUP_AUDIT.json').write_text(json.dumps(res,indent=2)+'\n')
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--main-results',type=Path,required=True);p.add_argument('--event-results',type=Path,required=True);p.add_argument('--audit-dir',type=Path,required=True);p.add_argument('--groups',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--n-boot',type=int,default=1000);p.add_argument('--seed',type=int,default=20261109);main(p.parse_args())
