import argparse,hashlib,json,sys
from pathlib import Path
import numpy as np,pandas as pd
p=argparse.ArgumentParser();p.add_argument('--sources',type=Path,default=Path('needed_test_review'));p.add_argument('--out',type=Path,default=Path('PBM_REQUIRED_CHECKS_v1/existing_checks'));a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
c=a.sources/'PBM_CLEAN_REBUILD_v1/PBM_CLEAN_REBUILD_v1';r=a.sources/'PBM_CLEAN_BENCHMARK_RESULTS_v1/pbm_clean_benchmark_results_v1';report=json.loads((r/'score_summary.json').read_text())
for name,h in report['code_sha256'].items():assert sha(c/name)==h
for name,key in [('training_targets.npz','targets'),('fit_manifest.json','fit_manifest')]:assert sha(c/'results'/name)==report['input_sha256'][key]
sys.path.insert(0,str(c));import score
s=pd.read_csv(r/'structure_mae.tsv',sep='\t');checks=[]
for term,x in report['results'].items():
 for subset,b in x['subsets'].items():
  d=s[(s.term==term)&(s.subset==subset)]
  for label,strata in [('all',None),('post_default',['PHENIX_post_default']),('refmac',['REFMAC']),('expanded',['REFMAC','BUSTER','SHELXL'])]:
   w=d if strata is None else d[d.refinement_stratum.isin(strata)];means=w.groupby('component')[['v1','v2','cdl']].mean().mean()
   for model,value in means.items():assert np.isclose(value,b['coverage'][label]['group_weighted_mae'][model],atol=1e-12)
  left=(d.v2-d.v1).groupby(d.component).mean();calc=score.bootstrap(left);expected=b['tests']['v2_minus_unsplit_all'];assert np.allclose(calc['ci95'],expected['ci95'],atol=1e-12) and np.isclose(calc['estimate'],expected['estimate'])
  checks.append({'term':term,'subset':subset,'v2_minus_matched_unsplit':calc,'coverage':b['coverage']})
(a.out/'CLEAN_BENCHMARK_REVIEW.json').write_text(json.dumps({'status':'PASS_MODEL_HASHES_STRUCTURE_AGGREGATES_AND_PAIRED_BOOTSTRAP','source_summary_sha256':sha(r/'score_summary.json'),'structure_table_sha256':sha(r/'structure_mae.tsv'),'target_sha256':report['input_sha256']['targets'],'checks':checks,'limits':['Raw heldout junction predictions not independently reconstructed from this compact archive','Column v1 denotes matched clean unsplit, not released v1 tested in MD']},indent=2)+'\n')
# Matrix raw GEO/coordinate audit and independent response recomputation.
sys.path.insert(0,str(Path('PBM_TRANSMISSION_BATCH_v1').resolve()));import matrix_helpers as M
from audit_base import geometry,coordinates,angle
root=a.sources/'pbm_matrix_4aqo/pbm_matrix_4aqo.Xm1UFk';m=json.loads((root/'analysis/MATRIX_REPORT.json').read_text())
for name,h in m['source_file_sha256'].items():assert sha(root/name)==h
arms=['stock']+[n+'_'+s for n in ['cacn','aco','ocn','compensated'] for s in ['plus','minus']];g={arm:geometry(next((root/arm).glob('*_001.geo'))) for arm in arms};coords={arm:coordinates(next((root/arm).glob('*_001.pdb'))) for arm in arms};changed={}
for name in ['cacn','aco','ocn','compensated']:
 plus=M.audit_targets(g['stock'],g[name+'_plus'],M.EDITS[name],1);minus=M.audit_targets(g['stock'],g[name+'_minus'],M.EDITS[name],-1);assert plus==minus;changed[name]=plus
assert all(coords[k].keys()==coords['stock'].keys() for k in arms)
eligible={'mACN':changed['cacn']['mACN'],'mACO':changed['aco']['mACO'],'mOCN':changed['ocn']['mOCN']};sites=M.triplets(g['stock'],eligible);pred=[];obs=[];mat=[]
for carbon,keys in sites:
 v={arm:np.array([angle(coords[arm],k[1]) for k in keys]) for arm in arms};T=np.column_stack([(v[n+'_plus']-v[n+'_minus'])/2 for n in ['cacn','aco','ocn']]);o=(v['compensated_plus']-v['compensated_minus'])/2;mat.append(T);pred.append(T@np.array([1.,0.,-1.]));obs.append(o)
T=np.mean(mat,axis=0);pred=np.array(pred);obs=np.array(obs);mae=float(np.abs(pred-obs).mean());identity=float(np.abs(obs-np.array([1.,0.,-1.])).mean());assert np.allclose(T,m['mean_response_matrix'],atol=1e-12) and np.isclose(mae,m['heldout_mae_all_terms_deg'],atol=1e-12)
(a.out/'MATRIX_4AQO_REVIEW.json').write_text(json.dumps({'status':'PASS_RAW_GEO_COORDINATE_TARGET_AND_RESPONSE_RECOMPUTATION','sites':len(sites),'mean_response_matrix':T.tolist(),'singular_values':np.linalg.svd(T,compute_uv=False).tolist(),'compensated_mae_deg':mae,'identity_baseline_mae_deg':identity,'source_report_sha256':sha(root/'analysis/MATRIX_REPORT.json'),'reflection_scope':'Native archive reports PASS; independent MTZ audit is separate from this geometry recomputation','limits':['One-cycle finite response under global edits','Compensated intervention withheld from matrix fit, not independent protein validation']},indent=2)+'\n')
print('PASS recovered clean benchmark and raw 4AQO matrix checks')
