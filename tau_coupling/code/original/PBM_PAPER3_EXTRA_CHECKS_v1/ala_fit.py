#!/usr/bin/env python3
"""Exploratory periodic additive/joint comparison; does not change existing files.

Primary endpoint: equally weighted held-out structure MSE(additive)-MSE(joint),
in degrees squared for tau_deg. Positive favors joint. CI resamples test
structures conditional on the fitted models; it excludes training uncertainty.
This Fourier benchmark complements, rather than reproduces, the historical GAM.
Run with --help. Requires numpy, pandas, scipy, sklearn (amber environment).
"""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key] = os.environ.get('PBM_THREADS','2')
import argparse, hashlib, json, platform, sys, time, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.linear_model import Ridge

def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()

def basis(phi,psi,k,joint):
    a=np.deg2rad(np.asarray(phi)); b=np.deg2rad(np.asarray(psi))
    u=np.column_stack([f(n*a) for n in range(1,k+1) for f in (np.sin,np.cos)])
    v=np.column_stack([f(n*b) for n in range(1,k+1) for f in (np.sin,np.cos)])
    x=np.column_stack((u,v))
    if joint: x=np.column_stack((x,(u[:,:,None]*v[:,None,:]).reshape(len(a),-1)))
    return x

def structure_errors(model,frame,k,joint,target):
    parts=[]
    for start in range(0,len(frame),20000):
        q=frame.iloc[start:start+20000]
        pred=model.predict(basis(q.phi_deg,q.psi_deg,k,joint))
        parts.append(pd.DataFrame({'pdb_id':q.pdb_id.to_numpy(),
          'sse':(q[target].to_numpy()-pred)**2,'n':1}))
    g=pd.concat(parts).groupby('pdb_id')[['sse','n']].sum()
    g['mse']=g.sse/g.n
    return g

def selftest():
    rng=np.random.default_rng(8);a=rng.uniform(-180,180,3000);b=rng.uniform(-180,180,3000)
    assert np.allclose(basis(a,b,3,True),basis(a+360,b-360,3,True))
    x=basis(a,b,2,True); y=np.sin(np.deg2rad(a))*np.cos(np.deg2rad(b))
    m=Ridge(alpha=.01).fit(x[:2000],y[:2000]);n=Ridge(alpha=.01).fit(basis(a[:2000],b[:2000],2,False),y[:2000])
    e=np.mean((m.predict(x[2000:])-y[2000:])**2)
    z=np.mean((n.predict(basis(a[2000:],b[2000:],2,False))-y[2000:])**2)
    assert e<1e-6 and z>.1
    print('SELFTEST_PASS: periodic invariance and independent synthetic interaction recovery',flush=True)

def main():
    ap=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--root',type=Path,default=Path('/mnt/c/Wei/PBM'))
    ap.add_argument('--csv',type=Path);ap.add_argument('--output',type=Path)
    ap.add_argument('--execute',action='store_true');ap.add_argument('--inventory',action='store_true')
    ap.add_argument('--self-test',action='store_true');ap.add_argument('--target',default='tau_deg')
    ap.add_argument('--seed',type=int,default=20261006);ap.add_argument('--fit-rows',type=int,default=100000)
    ap.add_argument('--bootstrap',type=int,default=2000)
    ap.add_argument('--partition',type=Path,required=False,help='Existing partition.csv from v1; required for this sensitivity check')
    ap.add_argument('--groups',type=Path,help='Optional CSV pdb_id,group_id for homology grouping; must cover every input structure')
    args=ap.parse_args()
    if args.self_test:selftest();return
    if args.output is None:ap.error('--output required')
    if not args.inventory and args.partition is None:ap.error('--partition from v1 required')
    if args.output.exists():ap.error('Choose a NEW output directory')
    if args.fit_rows<100 or args.bootstrap<100:ap.error('fit-rows >=100; bootstrap >=100')
    args.output.mkdir(parents=True)
    out=args.output; report={'status':'STARTED','scope':'EXPLORATORY_FOURIER_BENCHMARK',
      'arguments':{k:str(v) if isinstance(v,Path) else v for k,v in vars(args).items()},
      'runner_sha256':sha(__file__),'python':sys.version,'platform':platform.platform(),
      'uncertainty':'paired test-group bootstrap conditional on fitted models; no training uncertainty',
      'versions':{'numpy':np.__version__,'pandas':pd.__version__}}
    def save(): (out/'MANIFEST.json').write_text(json.dumps(report,indent=2)+'\n')
    save()
    try:
        if args.inventory:
            rows=[]
            for base,dirs,files in os.walk(args.root):
                dirs[:]=[d for d in dirs if d not in ('.git','pdb_cache','node_modules') and Path(base)/d!=out]
                for name in files:
                    p=Path(base)/name;s=str(p.relative_to(args.root)).lower()
                    if any(w in s for w in ('paper1','paperi/','apo','holo','g5','homology','blind_concordance','primitive')) and p.suffix.lower() in ('.py','.sh','.json','.tsv','.csv','.md','.log','.zip'):
                        st=p.stat();rows.append({'path':str(p),'bytes':st.st_size,'mtime':st.st_mtime,'sha256':sha(p) if st.st_size<=2000000 else 'NOT_HASHED_SIZE_LIMIT'})
            pd.DataFrame(rows,columns=['path','bytes','mtime','sha256']).to_csv(out/'paper1_inventory.csv',index=False)
            report.update(status='INVENTORY_COMPLETE',files=len(rows));save();print(out/'paper1_inventory.csv');return
        csv=args.csv or args.root/'chain_audit_features_pisces_consistent.csv'
        report['csv_sha256']=sha(csv)
        cols=['pdb_id','chain','res_idx','phi_deg','psi_deg','res_name',args.target]
        df=pd.read_csv(csv,usecols=list(dict.fromkeys(cols)),dtype={'pdb_id':str,'chain':str})
        if df.pdb_id.isna().any() or df.duplicated(['pdb_id','chain','res_idx']).any():raise ValueError('Missing structure IDs or duplicate residue keys')
        report['input']={'rows':len(df),'structures':df.pdb_id.nunique()}
        if len(df)!=1636322 or df.pdb_id.nunique()!=7938:raise ValueError('Input does not match final cohort counts')
        if args.target.startswith('omega'):raise ValueError('This version supports scalar geometry, not circular omega targets')
        valid=np.isfinite(df[['phi_deg','psi_deg',args.target]].to_numpy(dtype=float)).all(axis=1)
        report['excluded_nonfinite']=int((~valid).sum());df=df.loc[valid].copy()
        if not df.phi_deg.between(-180,180).all() or not df.psi_deg.between(-180,180).all():raise ValueError('Dihedral units/range invalid')
        if args.target=='tau_deg' and not df.tau_deg.between(0,180).all():raise ValueError('tau_deg range invalid')
        ids=sorted(df.pdb_id.unique());mapping={s:s for s in ids}
        if args.groups:
            g=pd.read_csv(args.groups,dtype=str)
            if g.pdb_id.duplicated().any() or g[['pdb_id','group_id']].isna().any().any():raise ValueError('Invalid group mapping')
            mapping=dict(zip(g.pdb_id,g.group_id))
            if set(ids)-set(mapping):raise ValueError('Group map lacks input structures')
            report['group_map_sha256']=sha(args.groups)
        report['split_unit']='homology group' if args.groups else 'PDB entry (not homology-disjoint)'
        df['group_id']=df.pdb_id.map(mapping)
        groups=np.array(sorted(df.group_id.unique()));rng=np.random.default_rng(args.seed);rng.shuffle(groups)
        n=len(groups);i=int(.6*n);j=int(.8*n)
        if min(i,j-i,n-j)<20:raise ValueError('Too few independent groups')
        roles={s:role for role,gs in [('train',groups[:i]),('validation',groups[i:j]),('test',groups[j:])] for s in gs}
        df['split']=df.group_id.map(roles)
        old=pd.read_csv(args.partition,dtype=str)
        if old.pdb_id.duplicated().any() or set(old.pdb_id)!=set(ids) or set(old['split'])!={'train','validation','test'}:raise ValueError('Invalid prior partition')
        oldmap=dict(zip(old.pdb_id,old['split']))
        df['split']=df.pdb_id.map(oldmap)
        if df.groupby('group_id')['split'].nunique().max()!=1:raise ValueError('Prior partition splits a requested group')
        report['prior_partition_sha256']=sha(args.partition)
        report['scope']='POST_HOC_ADDITIVE_FLEXIBILITY_SENSITIVITY'
        df[['pdb_id','group_id','split']].drop_duplicates().sort_values('pdb_id').to_csv(out/'partition.csv',index=False)
        report['partition_sha256']=sha(out/'partition.csv');report['eligible_rows']=len(df)
        report['split_counts']=df.groupby('split').agg(rows=('pdb_id','size'),structures=('pdb_id','nunique'),groups=('group_id','nunique')).to_dict('index')
        report['status']='PREFLIGHT_PASS';save();print('PREFLIGHT_PASS',flush=True)
        if not args.execute:return
        df=df[df.res_name.eq('ALA')].copy()
        report['scope']='POST_HOC_ALA_ONLY_FOURIER_SENSITIVITY'
        report['ALA_split_counts']=df.groupby('split').agg(rows=('pdb_id','size'),structures=('pdb_id','nunique')).to_dict('index')
        save()
        selftest();train=df[df.split=='train'].sample(n=min(args.fit_rows,int((df.split=='train').sum())),random_state=args.seed)
        val=df[df.split=='validation'];test=df[df.split=='test'];records=[];chosen={}
        for joint in (False,True):
            best=None
            for k in ((2,4,6) if joint else (2,4,6,8,12,20,40)):
                x=basis(train.phi_deg,train.psi_deg,k,joint)
                for alpha in (.1,10.,1000.):
                    m=Ridge(alpha=alpha).fit(x,train[args.target])
                    e=structure_errors(m,val,k,joint,args.target)
                    score=float(e.mse.mean());rec={'model':'joint' if joint else 'additive','harmonics':k,'alpha':alpha,'validation_structure_mse':score,'features':x.shape[1]};records.append(rec)
                    print(json.dumps(rec),flush=True)
                    if best is None or score<best[0]:best=(score,k,alpha,m)
            chosen[joint]=best
        pd.DataFrame(records).to_csv(out/'tuning.csv',index=False)
        # Preserve training-only fits: validation selects configuration; no test-based refitting.
        result=None;report['selected']={}
        for joint,(score,k,alpha,m) in chosen.items():
            label='joint' if joint else 'additive';e=structure_errors(m,test,k,joint,args.target)
            report['selected'][label]={'harmonics':k,'alpha':alpha,'validation_mse':score}
            if result is None:result=e[['n']].copy()
            result[label+'_mse']=e.mse
        result['delta_mse']=result.additive_mse-result.joint_mse
        result['group_id']=[mapping[s] for s in result.index]
        result.to_csv(out/'test_structure_errors.csv')
        # Resample groups; retain equal structure weighting within each draw.
        ag=result.groupby('group_id').delta_mse.agg(['sum','count']);boot_rng=np.random.default_rng(args.seed+1)
        sums=ag['sum'].to_numpy();counts=ag['count'].to_numpy();boots=[]
        for _ in range(args.bootstrap):
            ix=boot_rng.integers(0,len(ag),len(ag));boots.append(sums[ix].sum()/counts[ix].sum())
        summary={'target':args.target,'primary':'equal-structure mean MSE(additive)-MSE(joint)',
          'delta_mse':float(result.delta_mse.mean()),'conditional_group_bootstrap_95ci':np.quantile(boots,[.025,.975]).tolist(),
          'additive_structure_mse':float(result.additive_mse.mean()),'joint_structure_mse':float(result.joint_mse.mean()),
          'test_structures':len(result),'test_groups':len(ag),'split_unit':report['split_unit'],
          'limitations':['Post-hoc sensitivity on previously inspected test partition; not fresh confirmation','Fourier benchmark, not GAM replication','Conditional CI excludes training variability','No causal mechanism or CDL-superiority conclusion']}
        (out/'SUMMARY.json').write_text(json.dumps(summary,indent=2)+'\n')
        report['status']='EXECUTION_COMPLETE';save()
        with zipfile.ZipFile(out/'RETURN_TO_CHAT.zip','w',zipfile.ZIP_DEFLATED) as z:
            for p in sorted(out.iterdir()):
                if p.suffix in ('.json','.csv'):z.write(p,p.name)
        print(json.dumps(summary,indent=2));print(out/'RETURN_TO_CHAT.zip',flush=True)
    except Exception as e:
        report.update(status='FAIL',error=str(e));save();raise

if __name__=='__main__':main()
