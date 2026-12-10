import argparse,csv,json,math,re,traceback
from pathlib import Path
from decimal import Decimal
from collections import Counter
import numpy as np
from audit_base import geometry,coordinates,angle,array_map,final_r
from matrix_helpers import identify as angle_term,triplets,TERMS
from run_refine import EDITS
from helpers import sha
RECOVERY_ARMS=set([('9KWV', 'cac_plus'), ('9KWV', 'cac_minus'), ('9KWV', 'nca_plus'), ('9KWV', 'nca_minus'), ('4JP6', 'nca_minus'), ('2XRH', 'nca_minus'), ('9LTB', 'nca_minus'), ('1Y8A', 'nca_minus'), ('3UCE', 'nca_minus')])
STANDARD=set('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split())

def term(key):
 kind,aa=key;names={x[0] for x in aa}
 if kind=='bond' and aa[0][2:]==aa[1][2:]:return {frozenset(('CA','C')):'mAC',frozenset(('N','CA')):'mNA'}.get(frozenset(names))
 if kind=='angle' and aa[1][0]=='CA' and names=={'N','CA','C'} and aa[0][2:]==aa[1][2:]==aa[2][2:]:return 'mNAC'
 return angle_term(key)

def primary(key):return all(not a[1] and a[2] in STANDARD for a in key[1])
def files(folder):
 def unique(pattern,filter=lambda p:True):
  rows=[p for p in folder.glob(pattern) if filter(p)];assert len(rows)==1,(folder,pattern,len(rows));return rows[0]
 return {'geo':unique('*.geo',lambda p:not p.name.endswith('_final.geo')),'pdb':unique('*.pdb'),'mtz':unique('*.mtz'),'eff':unique('*.eff'),'log':folder/'RUN.log'}

def target_audit(stock,other,name,sign,allow_rounding=False):
 assert stock.keys()==other.keys(),'Initial proxy identities changed';changed={t:set() for t in EDITS[name]}
 for k,v in stock.items():
  nv=other[k];assert v[1:]==nv[1:],('Initial model/sigma/weight changed',k)
  delta=nv[0]-v[0]
  if delta:
   t=term(k);assert t in changed,('Unplanned edited term',k,str(delta))
   expected=sign*Decimal(str(EDITS[name][t]))
   assert delta==expected or (allow_rounding and k[0]=='bond' and abs(delta-expected)<=Decimal('0.001')),('Unplanned edit beyond print precision',k,str(delta),str(expected))
   changed[t].add(k)
 assert all(changed.values()),'Missing intended target term'
 return changed

def reflect(common,path,eff,baseline=None):
 from iotbx import mtz
 src=mtz.object(file_name=str(common));out=mtz.object(file_name=str(path));f=array_map(src,'F');s=array_map(src,'SIGF');g=array_map(src,'FreeR_flag')
 raw=array_map(out,'F-obs');rs=array_map(out,'SIGF-obs');og=array_map(out,'R-free-flags');filtered=array_map(out,'F-obs-filtered');fs=array_map(out,'SIGF-obs-filtered')
 assert set(f)==set(g)==set(s) and og==g,'Original flags changed'
 assert set(raw)<=set(f) and set(rs)==set(raw)
 missing=set(f)-set(raw)
 if missing:
  assert re.search(r'ignore_all_zeros\s*=\s*True',eff.read_text())
  assert missing=={h for h,v in f.items() if v==0},'Raw omissions are not exactly original zero-F observations'
 assert all(math.isclose(v,f[h],rel_tol=1e-6,abs_tol=1e-6) for h,v in raw.items()),'Raw amplitudes changed'
 assert all(math.isclose(v,s[h],rel_tol=1e-6,abs_tol=1e-6) for h,v in rs.items()),'Raw sigmas changed'
 assert filtered and set(filtered)<=set(raw) and set(fs)==set(filtered)
 h=max(filtered,key=lambda h:abs(raw[h]));scale=filtered[h]/raw[h];assert scale>0 and all(math.isclose(v,scale*raw[h],rel_tol=1e-6,abs_tol=1e-6) for h,v in filtered.items()),'Nonuniform filtered scale'
 extra=set(out.extract_miller_indices())-set(f)
 for label in out.column_labels()[3:]:
  if label not in ('2FOFCWT','PH2FOFCWT'):assert not(extra&set(array_map(out,label))),('Extra non-map HKLs',label)
 assert extra<=set(array_map(out,'2FOFCWT')) and extra<=set(array_map(out,'PH2FOFCWT'))
 support={'raw':set(raw),'filtered':set(filtered),'extra':extra,'scale':scale,'filtered_sigma':fs}
 if baseline:
  assert all(support[k]==baseline[k] for k in ('raw','filtered','extra')),'Arm observation support differs from stock'
  assert math.isclose(scale,baseline['scale'],rel_tol=1e-6),'Arm filtered scaling differs'
  assert all(math.isclose(v,baseline['filtered_sigma'][h],rel_tol=1e-6,abs_tol=1e-6) for h,v in fs.items()),'Filtered sigmas differ across arms'
 report={'input_hkls':len(f),'raw_hkls':len(raw),'filtered_hkls':len(filtered),'original_free':int(sum(v==0 for v in g.values())),'filtered_free':int(sum(g[h]==0 for h in filtered)),'raw_zero_omissions':[[*h,int(g[h])] for h in sorted(missing)],'filtered_omissions':[[*h,int(g[h])] for h in sorted(set(raw)-set(filtered))],'map_only':len(extra),'scale':float(scale)}
 return support,report

def measure(key,c):return math.dist(*(c[a] for a in key[1])) if key[0]=='bond' else angle(c,key[1])
def write_tsv(p,rows):
 if rows:
  with p.open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)

def main(a):
 root=a.root;out=a.out;out.mkdir(parents=True,exist_ok=True);ff=files(root/'stock');stock=geometry(ff['geo']);cstock=coordinates(ff['pdb']);base,ref=reflect(a.common,ff['mtz'],ff['eff'])
 armdata={'stock':{'files':ff,'geometry':stock,'coords':cstock}};audits={'stock':{'status':'PASS','reflection':ref,'R_work_R_free':list(map(float,final_r(ff['log'])))}};errors={};changed={}
 names=list(EDITS)
 for name in names:
  for sign,label in ((1,'plus'),(-1,'minus')):
   arm=name+'_'+label
   try:
    state=json.load(open(root/arm/'STATE.json'));assert state['status']=='PASS_RUN' or ((a.pdb_id,arm) in RECOVERY_ARMS and state['status']=='FAILED_AUDIT' and state['exit_code']==0),'Arm did not pass execution/audit or recovery rule'
    assert all(sha(root/arm/k)==v for k,v in state['files_sha256'].items()),'Saved arm files changed'
    f=files(root/arm);g=geometry(f['geo']);mask=target_audit(stock,g,name,sign,allow_rounding=(a.pdb_id,arm) in RECOVERY_ARMS);c=coordinates(f['pdb']);assert c.keys()==cstock.keys(),'Final atom IDs changed'
    assert re.search(r'PBM discrete CDL calls=[1-9]\d*',f['log'].read_text()),'No live CDL trace'
    support,r=reflect(a.common,f['mtz'],f['eff'],base)
    armdata[arm]={'files':f,'geometry':g,'coords':c};audits[arm]={'status':'PASS','changed_targets':{t:len(v) for t,v in mask.items()},'reflection':r,'R_work_R_free':list(map(float,final_r(f['log'])))};changed[arm]=mask
   except Exception as e:errors[arm]=repr(e);audits[arm]={'status':'FAIL','error':repr(e),'traceback':traceback.format_exc()}
 paired={};proxyrows=[];termrows=[]
 for name in names:
  pp=name+'_plus';mm=name+'_minus'
  if pp not in armdata or mm not in armdata:continue
  try:
   assert changed[pp]==changed[mm],'Signed target masks differ';paired[name]=changed[pp]
   for t,keys in paired[name].items():
    rows=[];delta=EDITS[name][t]
    for k in sorted(keys):
     qs,qplus,qminus=(measure(k,c) for c in (cstock,armdata[pp]['coords'],armdata[mm]['coords']))
     row={'pdb_id':a.pdb_id,'band':a.band,'arm_pair':name,'term':t,'atoms':repr(k[1]),'primary_blank_standard':int(primary(k)),'stock':qs,'plus':qplus,'minus':qminus,'transmission':(qplus-qminus)/(2*delta),'positive_response':(qplus-qs)/delta,'negative_response':(qs-qminus)/delta}
     proxyrows.append(row)
     if primary(k):rows.append(row)
    assert len(rows)>=30,('Insufficient primary proxies',name,t,len(rows))
    v=np.array([r['transmission'] for r in rows]);termrows.append({'pdb_id':a.pdb_id,'band':a.band,'arm_pair':name,'term':t,'n_primary':len(rows),'mean_transmission':float(v.mean()),'p10':float(np.quantile(v,.1)),'p90':float(np.quantile(v,.9)),'mean_positive':float(np.mean([r['positive_response'] for r in rows])),'mean_negative':float(np.mean([r['negative_response'] for r in rows]))})
  except Exception as e:errors[name+'_pair']=repr(e);paired.pop(name,None)
 lookup={(r['arm_pair'],r['term']):r for r in termrows if r['arm_pair'] in paired}
 report={'pdb_id':a.pdb_id,'band':a.band,'arm_audits':audits,'errors':errors,'primary_complete':False,'secondary_complete':False,'matrix_complete':False,'print_precision_recovery_arms':[arm for pid,arm in sorted(RECOVERY_ARMS) if pid==a.pdb_id],'scope':'One-cycle fixed-weight finite response; not convergence, truth geometry, local Hessian or information fraction'}
 try:
  assert all(n in paired for n in ('cac','nca','cacn','tau'))
  means={name:lookup[(name,t)]['mean_transmission'] for name,t in [('cac','mAC'),('nca','mNA'),('cacn','mACN'),('tau','mNAC')]}
  report.update(primary_complete=True,primary_term_means=means,primary_bond_minus_angle=(means['cac']+means['nca']-means['cacn']-means['tau'])/2)
 except Exception as e:report['primary_error']=repr(e)
 try:
  assert 'cacn' in paired and 'compensated' in paired
  assert paired['cacn']['mACN']==paired['compensated']['mACN'],'Isolated/compensated ACN masks differ'
  report.update(secondary_complete=True,secondary_compensated_minus_isolated=lookup[('compensated','mACN')]['mean_transmission']-lookup[('cacn','mACN')]['mean_transmission'])
 except Exception as e:report['secondary_error']=repr(e)
 try:
  assert all(n in paired for n in ('cacn','aco','ocn','compensated'))
  assert paired['cacn']['mACN']==paired['compensated']['mACN'],'Isolated/compensated ACN masks differ'
  assert paired['ocn']['mOCN']==paired['compensated']['mOCN'],'Isolated/compensated OCN masks differ'
  eligible={t:{k for k in paired[n][t] if primary(k)} for n,t in [('cacn','mACN'),('aco','mACO'),('ocn','mOCN')]}
  sites=triplets(stock,eligible);mat=[];pred=[];obs=[];mrows=[]
  for carbon,keys in sites:
   vs={arm:np.array([angle(armdata[arm]['coords'],k[1]) for k in keys]) for arm in armdata}
   cols=[(vs[n+'_plus']-vs[n+'_minus'])/2 for n in ('cacn','aco','ocn')];T=np.column_stack(cols);o=(vs['compensated_plus']-vs['compensated_minus'])/2;p=T@np.array([1.,0.,-1.])
   mat.append(T);pred.append(p);obs.append(o);row={'pdb_id':a.pdb_id,'carbonyl':repr(carbon),'stock_angle_sum':float(vs['stock'].sum())}
   for j,t in enumerate(TERMS):
    row['pred_'+t]=float(p[j]);row['obs_'+t]=float(o[j])
    for k,n in enumerate(('cacn','aco','ocn')):row['T_'+t+'_'+n]=float(T[j,k])
   mrows.append(row)
  T=np.mean(mat,axis=0);u,s,v=np.linalg.svd(T);pred=np.array(pred);obs=np.array(obs)
  report.update(matrix_complete=True,matrix_sites=len(sites),matrix_term_order=TERMS,mean_response_matrix=T.tolist(),singular_values=s.tolist(),output_modes_U=u.tolist(),input_modes_Vt=v.tolist(),matrix_compensated_mae_deg=float(np.abs(pred-obs).mean()),identity_baseline_mae_deg=float(np.abs(obs-np.array([1.,0.,-1.])).mean()),zero_baseline_mae_deg=float(np.abs(obs).mean()),matrix_scope='Exploratory extension after pilot inspection; compensated pair excluded from fit, not an independent structure-level training/test split')
  write_tsv(out/'MATRIX_SITES.tsv',mrows)
 except Exception as e:report['matrix_error']=repr(e)
 if (root/'stock_repeat').exists():
  try:
   state=json.load(open(root/'stock_repeat/STATE.json'));assert state['status']=='PASS_RUN','Repeat did not pass execution/audit'
   assert all(sha(root/'stock_repeat'/k)==v for k,v in state['files_sha256'].items()),'Repeat files changed'
   f=files(root/'stock_repeat');g=geometry(f['geo']);assert g==stock;cs=coordinates(f['pdb']);assert cs.keys()==cstock.keys();_,rr=reflect(a.common,f['mtz'],f['eff'],base)
   v=np.array([math.dist(cs[k],cstock[k]) for k in cs]);report['stock_repeat']={'status':'PASS_INPUT_AUDITS','coordinate_rmsd_A':float(np.sqrt(np.mean(v*v))),'maximum_atom_displacement_A':float(v.max()),'R_work_R_free':list(map(float,final_r(f['log']))),'reflection':rr,'note':'Repeatability reported, not proof of convergence'}
  except Exception as e:report['stock_repeat']={'status':'FAIL','error':repr(e)};errors['stock_repeat']=repr(e)
 report['source_hashes']={str(p.relative_to(root)):sha(p) for arm,d in armdata.items() for p in d['files'].values()}
 write_tsv(out/'PROXY_RESPONSES.tsv',proxyrows);write_tsv(out/'TERM_SUMMARY.tsv',termrows)
 report['status']='PASS_ALL_INPUT_AUDITS' if not errors and all(report[k] for k in ('primary_complete','secondary_complete','matrix_complete')) else 'PARTIAL_OR_FAILED_AUDITS'
 (out/'STRUCTURE_REPORT.json').write_text(json.dumps(report,indent=2)+'\n');print(a.pdb_id,report['status'],flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--common',type=Path,required=True);p.add_argument('--pdb-id',required=True);p.add_argument('--band',required=True);a=p.parse_args()
 try:main(a)
 except Exception as e:
  a.out.mkdir(parents=True,exist_ok=True);(a.out/'STRUCTURE_REPORT.json').write_text(json.dumps({'pdb_id':a.pdb_id,'band':a.band,'status':'STRUCTURE_AUDIT_FAILED','primary_complete':False,'secondary_complete':False,'matrix_complete':False,'error':repr(e),'traceback':traceback.format_exc()},indent=2)+'\n');raise
