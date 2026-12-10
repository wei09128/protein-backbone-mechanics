import argparse,csv,json
from pathlib import Path
import numpy as np
BANDS=('le1.0','gt1.0_le1.5','gt1.5_le2.0')
def estimate(rows,key):
 groups=[np.array([r[key] for r in rows if r['band']==b],dtype=float) for b in BANDS];n=sum(map(len,groups))
 if not n:return {'n_structures':0,'estimate':None,'ci95':None}
 rng=np.random.default_rng(20261106);draws=np.zeros(10000)
 for g in groups:
  if len(g):draws+=rng.choice(g,size=(10000,len(g)),replace=True).sum(axis=1)
 draws/=n;point=float(sum(g.sum() for g in groups)/n)
 return {'n_structures':n,'by_band':{b:len(g) for b,g in zip(BANDS,groups)},'estimate':point,'ci95':np.quantile(draws,[.025,.975]).tolist() if all(len(g)>=2 for g in groups) else None,'bootstrap':'Equal-structure mean; resample structures within bands, 10000 draws, seed20261106','scope':'Complete audited endpoint cases from the locked cohort; inspect attrition before population interpretation'}
def main(a):
 conf=json.load(open(a.root/'BATCH_CONFIG.json'));rows=[];attrition=[]
 for c in conf['cases']:
  p=a.root/'structures'/c['pdb_id'].lower()/'analysis/STRUCTURE_REPORT.json'
  if p.exists():r=json.load(open(p));rows.append(r)
  else:r={'pdb_id':c['pdb_id'],'band':c['band'],'primary_complete':False,'secondary_complete':False,'matrix_complete':False};rows.append(r)
  attrition.append({'pdb_id':c['pdb_id'],'band':c['band'],'primary_complete':r['primary_complete'],'secondary_complete':r['secondary_complete'],'matrix_complete':r['matrix_complete'],'errors':json.dumps(r.get('errors',{})),'primary_error':r.get('primary_error',r.get('error','')),'secondary_error':r.get('secondary_error',''),'matrix_error':r.get('matrix_error','')})
 out=a.root/'summary';out.mkdir(exist_ok=True)
 primary=estimate([r for r in rows if r['primary_complete']],'primary_bond_minus_angle');secondary=estimate([r for r in rows if r['secondary_complete']],'secondary_compensated_minus_isolated')
 summary={'status':'BATCH_ENDPOINT_SUMMARY_REVIEW_REQUIRED','locked_structures':24,'primary_bond_minus_isolated_angles':primary,'secondary_compensated_minus_isolated_ACN':secondary,'matrix_complete_structures':sum(r['matrix_complete'] for r in rows),'criterion_primary_positive_with_ci_above_zero':bool(primary['ci95'] and primary['ci95'][0]>0),'no_failed_structures_replaced':True,'resolution_analysis':'Exploratory; individual structure and band summaries retained','limits':['One-cycle finite-protocol response, not proof of convergence','Original target edits are global across each structure','No site-based independent-structure confidence intervals','Failures and complete-pair denominators must be reported']}
 (out/'CONTRAST_SUMMARY.json').write_text(json.dumps(summary,indent=2)+'\n')
 with (out/'ATTRITION.tsv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(attrition[0]),delimiter='\t');w.writeheader();w.writerows(attrition)
 flat=[]
 for r in rows:
  d={k:r.get(k) for k in ('pdb_id','band','primary_complete','secondary_complete','matrix_complete','primary_bond_minus_angle','secondary_compensated_minus_isolated','matrix_sites','matrix_compensated_mae_deg','identity_baseline_mae_deg')}
  for k,v in r.get('primary_term_means',{}).items():d['mean_'+k]=v
  flat.append(d)
 keys=sorted({k for r in flat for k in r})
 with (out/'STRUCTURE_ENDPOINTS.tsv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=keys,delimiter='\t');w.writeheader();w.writerows(flat)
 print(json.dumps(summary,indent=2),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);main(p.parse_args())
