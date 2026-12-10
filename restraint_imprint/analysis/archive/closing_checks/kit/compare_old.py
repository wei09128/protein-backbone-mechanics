"""Compare supplied pre-correction RDD results without selecting a convenient old run."""
import argparse,csv,hashlib,json
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('root',type=Path);p.add_argument('out',type=Path);a=p.parse_args();new=json.loads((Path(__file__).parent/'inputs/CORRECTED_RDD_RESULTS.json').read_text());rows=[];sources=[];seen=set()
for pattern in ['*rdd*/RESULTS.json','*RDD*/RESULTS.json']:
 for f in a.root.glob(pattern):
  if f in seen:continue
  seen.add(f)
  try:old=json.loads(f.read_text());h=old['log']['features_sha256']
  except (KeyError,json.JSONDecodeError):continue
  if h==new['log']['features_sha256']:continue
  settings=['cut','bandwidths','min_residues','mad_cut','seed','n_boot'];same=all(old['log']['args'].get(k)==new['log']['args'].get(k) for k in settings);samecode=old['log']['script_sha256']==new['log']['script_sha256'];sources.append(str(f))
  for key,v in old.get('results',{}).get('rdd_phenix_build',{}).items():
   if key not in new['results']['rdd_phenix_build']:continue
   nv=new['results']['rdd_phenix_build'][key];rows.append({'old_file':str(f),'old_file_sha256':hashlib.sha256(f.read_bytes()).hexdigest(),'old_features_sha256':h,'same_settings':same,'same_script':samecode,'contrast':key,'old_estimate':v['estimate'],'corrected_estimate':nv['estimate'],'corrected_minus_old':nv['estimate']-v['estimate'],'scope':'Only matched code/settings rows isolate this feature-policy change; archive observational estimands remain distinct from controlled transmission'})
a.out.mkdir(exist_ok=True)
(a.out/'OLD_CORRECTED_STATUS.json').write_text(json.dumps({'status':'CANDIDATE_COMPARISONS_WRITTEN' if rows else 'OLD_RESULT_NOT_FOUND_NO_COMPARISON_INVENTED','sources':sources,'rows':len(rows),'scope':'No DiD using sample-derived switch dates is promoted or compared.'},indent=2)+'\n')
if rows:
 with (a.out/'old_vs_corrected_rdd.tsv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
print('Old/corrected comparison rows',len(rows))
