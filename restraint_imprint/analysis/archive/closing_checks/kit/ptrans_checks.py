"""Before-Gly falsification and joint reference/evaluation cluster-weight sensitivity."""
import argparse,collections,hashlib,json,re,sys,time
from pathlib import Path
import numpy as np,pandas as pd
sys.path.insert(0,str(Path(__file__).parent/'source_modules'))
import pbm_ptrans_natural_experiment as P
FEATURE_SHA='e905f8b8202903978fc8d284e50511ab7aa6a9f22b29e86caffd5bce426bd52b'
TERMS=['angle_CaCN','angle_O_C_N_next','bond_C_N_next','angle_CA_C_O'];BANDS=['le1.0','gt1.0_le1.5','gt1.5_le2.0']
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for c in iter(lambda:f.read(1048576),b''):h.update(c)
 return h.hexdigest()
def vkey(v):
 n=[int(x) for x in re.findall(r'\d+',str(v))][:3];return tuple(n+[0]*(3-len(n))) if n else ()
def labels(H):
 H=H.copy();H['dep_date']=pd.to_datetime(H.dep_date,errors='coerce');H['band']=pd.cut(H.resolution,[0,1,1.5,2],labels=BANDS);v=H.refmac_version.map(vkey)
 H['old']=H.family.eq('REFMAC')&v.map(lambda x:bool(x) and x<=(5,8,189))&H.dep_date.ge('2012-01-01')
 H['new']=H.family.eq('REFMAC')&v.map(lambda x:bool(x) and (5,8,222)<=x<=(5,8,267))
 H['late']=H.family.eq('REFMAC')&v.map(lambda x:bool(x) and x>=(5,8,352))
 pre=H.dep_date.ge('2017-01-01')&H.dep_date.lt('2018-04-16');post=H.dep_date.ge('2019-01-01')&H.dep_date.lt('2022-07-01')
 for fam in ['REFMAC','PHENIX']:
  eligible=H.family.eq(fam)&(H.phenix_build.ge(2155) if fam=='PHENIX' else True)
  H[fam+'_pre']=eligible&pre;H[fam+'_post']=eligible&post
 return H

def contrasts(y,H,w):
 def mean(mask):
  z=np.asarray(mask)&np.isfinite(y);return np.sum(w[z]*y[z])/np.sum(w[z]) if z.sum()>=2 else np.nan
 out={}
 for band in ['all']+BANDS:
  mask=np.ones(len(y),bool) if band=='all' else H.band.eq(band).to_numpy()
  for later in ['new','late']:out[later+'_minus_old|'+band]=mean(mask&H[later].to_numpy())-mean(mask&H.old.to_numpy())
  out['DiD|'+band]=mean(mask&H.REFMAC_post.to_numpy())-mean(mask&H.REFMAC_pre.to_numpy())-mean(mask&H.PHENIX_post.to_numpy())+mean(mask&H.PHENIX_pre.to_numpy())
  out['PHENIX_post_minus_pre|'+band]=mean(mask&H.PHENIX_post.to_numpy())-mean(mask&H.PHENIX_pre.to_numpy())
 for label in ['new_minus_old','late_minus_old','DiD']:out[label+'|lower_resolution_minus_atomic']=out[label+'|'+BANDS[2]]-out[label+'|'+BANDS[0]]
 return out

class Surface:
 def __init__(self,df,term,H,group_codes,ref_ids,min_cell=5):
  self.H=H;self.group_codes=group_codes;self.term=term;self.n=len(H)
  tmp=df.loc[np.isfinite(df[term]),['pdb_id','cls','pc','qc','flag',term]].copy();tmp['s']=pd.Categorical(tmp.pdb_id,categories=H.index).codes;tmp=tmp[tmp.s>=0]
  cls=tmp.cls.map({'NonPGIV':0,'IleVal':1,'Gly':2,'Pro':3}).to_numpy(int);tmp['cell']=((tmp.flag.to_numpy(int)*4+cls)*36+tmp.pc.to_numpy(int))*36+tmp.qc.to_numpy(int);self.nc=2*4*36*36
  ref=tmp[tmp.pdb_id.isin(ref_ids)];count=np.bincount(ref.cell,minlength=self.nc);self.support=count>=min_cell
  tmp=tmp[self.support[tmp.cell]];ref=ref[self.support[ref.cell]]
  R=ref.groupby(['s','cell'])[term].agg(['sum','count']).reset_index();E=tmp.groupby(['s','flag','cell'])[term].agg(['sum','count']).reset_index()
  self.rc=R.cell.to_numpy(int);self.rs=R.s.to_numpy(int);self.rv=R['sum'].to_numpy();self.rn=R['count'].to_numpy(float);self.ec=E.cell.to_numpy(int);self.es=E.s.to_numpy(int);self.ef=E.flag.to_numpy(int);self.ev=E['sum'].to_numpy();self.en=E['count'].to_numpy(float)
  self.den=np.bincount(2*self.es+self.ef,weights=self.en,minlength=2*self.n).reshape(-1,2);self.keep=(self.den[:,1]>=3)&(self.den[:,0]>=20);self.fixed_ref=self.reference(np.ones(self.n));self.point_y=self.values(self.fixed_ref)
 def reference(self,w):
  sums=np.bincount(self.rc,weights=self.rv*w[self.rs],minlength=self.nc);counts=np.bincount(self.rc,weights=self.rn*w[self.rs],minlength=self.nc)
  out=np.full(self.nc,np.nan);np.divide(sums,counts,out=out,where=counts>0);return out
 def values(self,ref):
  residual=self.ev-self.en*ref[self.ec];num=np.bincount(2*self.es+self.ef,weights=residual,minlength=2*self.n).reshape(-1,2);avg=np.zeros_like(num);np.divide(num,self.den,out=avg,where=self.den>0);y=avg[:,1]-avg[:,0];y[~self.keep]=np.nan;return y
 def run(self,draws,seed):
  point=contrasts(self.point_y,self.H,np.ones(self.n));rng=np.random.default_rng(seed);ng=int(self.group_codes.max()+1);fixed=collections.defaultdict(list);joint=collections.defaultdict(list)
  for b in range(draws):
   w=rng.exponential(size=ng)[self.group_codes];f=contrasts(self.point_y,self.H,w);j=contrasts(self.values(self.reference(w)),self.H,w)
   for k in point:fixed[k].append(f[k]);joint[k].append(j[k])
  out={}
  for k,v in point.items():
   f=np.array(fixed[k]);j=np.array(joint[k]);valid=np.isfinite(f)&np.isfinite(j)
   out[k]={'estimate':float(v) if np.isfinite(v) else None,'fixed_reference_interval95':np.quantile(f[valid],[.025,.975]).tolist() if valid.sum()>=.9*draws else None,'joint_reference_interval95':np.quantile(j[valid],[.025,.975]).tolist() if valid.sum()>=.9*draws else None,'valid_draws':int(valid.sum())}
  return {'contrasts':out,'eligible_structures':int(self.keep.sum()),'eligible_groups':int(len(np.unique(self.group_codes[self.keep]))),'reference_supported_cells':int(self.support.sum()),'structure_counts':{k:int((self.H[k].to_numpy()&self.keep).sum()) for k in ['old','new','late','REFMAC_pre','REFMAC_post','PHENIX_pre','PHENIX_post']}}

def main(a):
 assert sha(a.features)==FEATURE_SHA,'Features differ from the corrected full RDD export; no silent substitution'
 H=pd.read_csv(a.headers,sep='\t',dtype={'pdb_id':str,'refmac_version':str}).set_index('pdb_id');G=pd.read_csv(a.groups,sep='\t',dtype=str).set_index('pdb_id');assert not H.index.duplicated().any() and not G.index.duplicated().any();H=H.join(G,validate='one_to_one');assert H.sequence_group.notna().all();H=labels(H);gc,_=pd.factorize(H.sequence_group,sort=True);ref_ids=set(H.index[H.dep_date<P.COMMIT])
 P.TERMS={t:0 for t in TERMS};df=P.load(a.features,8.0);assert df.index.is_unique
 # Identity comes from exact consecutive source ordinal indices within chain, never PDB residue-number arithmetic.
 keys=['pdb_id','chain','res_idx'];raw=pd.read_csv(a.features,usecols=keys+['res_name'],dtype={'pdb_id':str,'chain':str,'res_name':str},low_memory=False);raw.pdb_id=raw.pdb_id.str.strip().str.upper();raw.chain=raw.chain.fillna('');df.chain=df.chain.fillna('');raw.res_idx=pd.to_numeric(raw.res_idx,errors='coerce');df.res_idx=pd.to_numeric(df.res_idx,errors='coerce');raw=raw[~raw.duplicated(keys,keep=False)].sort_values(keys);nxt=raw.groupby(['pdb_id','chain'])[['res_idx','res_name']].shift(-1);raw['next_name']=nxt.res_name.where(nxt.res_idx.eq(raw.res_idx+1));lookup=raw.set_index(keys).next_name;next_name=lookup.reindex(pd.MultiIndex.from_frame(df[keys])).to_numpy();df['next_name']=next_name
 comparable=pd.notna(next_name)&df.bond_C_N_next.between(0,1.8,inclusive='right');agree=df.is_pro_np1.eq(df.next_name.eq('PRO').astype(int));ctx=comparable&agree
 audit={'rows_after_original_filters':len(df),'next_identity_available':int(pd.notna(next_name).sum()),'comparable_link_rows':int(comparable.sum()),'pro_flag_disagreements_excluded':int((comparable&~agree).sum()),'context_verified_rows':int(ctx.sum()),'next_identity_policy':'Exact consecutive exported source ordinal within same PDB/chain; finite C-N <=1.8 A; inferred next-Pro must agree with original flag. Missing neighbor rows excluded; no gap filling.'}
 a.out.mkdir(parents=True,exist_ok=False);models={};allout={}
 for label,frame in [('before_pro',df.assign(flag=df.is_pro_np1.astype(int))),('before_gly_placebo',df.loc[ctx&df.is_pro_np1.eq(0)].assign(flag=lambda x:x.next_name.eq('GLY').astype(int)))]:
  models[label]={};allout[label]={}
  for term in TERMS:
   model=Surface(frame,term,H,gc,ref_ids);models[label][term]=model
   if label=='before_pro' and term in TERMS[:3]:
    expected=json.loads(a.original_ptrans.read_text())['test1_within_refmac_versions'][term];point=contrasts(model.point_y,H,np.ones(len(H)))
    for later in ['new','late']:assert np.isclose(point[later+'_minus_old|all'],expected[later+'_minus_old']['estimate'],atol=1e-10),('Fixed reference point mismatch',term,later,'reconstructed',point[later+'_minus_old|all'],'original',expected[later+'_minus_old']['estimate'])
   print(label,term,'structures',int(model.keep.sum()),flush=True);allout[label][term]=model.run(a.draws,a.seed)
  scores=H.copy()
  for term,model in models[label].items():scores['d_'+term]=model.point_y
  scores.to_csv(a.out/(label+'_structure_scores.tsv'),sep='\t')
 # Numerical identity gate against earlier fixed-surface point estimates.
 old=json.loads(a.original_ptrans.read_text())
 for term in TERMS[:3]:
  for later in ['new','late']:
   now=allout['before_pro'][term]['contrasts'][later+'_minus_old|all']['estimate'];expected=old['test1_within_refmac_versions'][term][later+'_minus_old']['estimate'];assert np.isclose(now,expected,atol=1e-10),('Reference reconstruction mismatch',term,later,now,expected)
 result={'status':'CLOSING_CHECKS_COMPLETED_FIXED_POINT_ESTIMATES_REPRODUCED','context_audit':audit,'results':allout,'draws':a.draws,'seed':a.seed,'hashes':{'features':sha(a.features),'headers':sha(a.headers),'groups':sha(a.groups),'script':sha(Path(__file__))},'interval_method':'Paired positive exponential sequence-group weights (Bayesian cluster-weight bootstrap). Same weights enter reference fitting and evaluation; fixed- versus joint-reference intervals use identical draws. Fixed original supported-cell mask and scored structure masks. These are sensitivity intervals, not replacements for the original frequentist cluster-bootstrap CIs.','limitations':['Reference and evaluation share structures: joint weights preserve this dependence','Existing filtering and original MAD thresholds are held fixed; uncertainty is conditional on these choices','Before-Gly uses a verified-next-row subset; missing neighbor/context rows are excluded and coverage is reported','Placebo near zero does not establish equivalence; its interval and power matter','Resolution and placebo additions are post-primary exploratory/falsification checks','No observational contrast is labeled transmission; no per-deposit dictionary identity inferred']}
 (a.out/'CLOSING_CHECKS.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print('Done',a.out,flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--features',type=Path,required=True);p.add_argument('--headers',type=Path,required=True);p.add_argument('--groups',type=Path,required=True);p.add_argument('--original-ptrans',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--draws',type=int,default=1000);p.add_argument('--seed',type=int,default=20261110);main(p.parse_args())
