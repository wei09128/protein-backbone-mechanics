import argparse,json,shutil,subprocess,sys
from pathlib import Path
from helpers import sha
p=argparse.ArgumentParser();p.add_argument('batch',type=Path);p.add_argument('out',type=Path);a=p.parse_args();root=a.batch.resolve();kit=Path(__file__).resolve().parent
policy=json.loads((kit/'POLICY.json').read_text());assert sha(root/'BATCH_CONFIG.json')==policy['source_batch_config_sha256'],'Source batch configuration changed'
assert sha(kit/'SOURCE_FAILURE_DIAGNOSTIC.json')==policy['source_diagnostic_sha256']
conf=json.loads((root/'BATCH_CONFIG.json').read_text());assert conf['kit_sha256']=={p.name:sha(p) for p in (root/'kit').iterdir() if p.is_file()},'Original kit changed'
assert sha(root/'FROZEN/FREEZE_LOCK.json')==conf['freeze_lock_sha256']
for c in conf['cases']:
 assert sha(Path(c['common']))==c['common_mtz_sha256'] and sha(Path(c['model']))==c['coordinate_sha256']
 case=root/'structures'/c['pdb_id'].lower()
 for arm in conf['arms']+(['stock_repeat'] if c['stock_repeat'] else []):
  state=json.loads((case/arm/'STATE.json').read_text())
  for name,h in state['files_sha256'].items():assert sha(case/arm/name)==h,('Saved source file changed',c['pdb_id'],arm,name)
a.out.mkdir(parents=True,exist_ok=False);shutil.copy2(root/'BATCH_CONFIG.json',a.out/'BATCH_CONFIG.json');shutil.copytree(root/'FROZEN',a.out/'FROZEN');shutil.copytree(kit,a.out/'kit',ignore=shutil.ignore_patterns('__pycache__'))
for c in conf['cases']:
 case=root/'structures'/c['pdb_id'].lower();out=a.out/'structures'/c['pdb_id'].lower()/'analysis';out.parent.mkdir(parents=True,exist_ok=True)
 with (out.parent/'REANALYSIS.log').open('w') as f:
  code=subprocess.call([sys.executable,str(kit/'analyze_structure.py'),'--root',str(case),'--out',str(out),'--common',c['common'],'--pdb-id',c['pdb_id'],'--band',c['band']],stdout=f,stderr=subprocess.STDOUT)
 print(c['pdb_id'],'reanalysis exit',code,flush=True)
code=subprocess.call([sys.executable,str(kit/'summarize.py'),'--root',str(a.out)]);assert code==0
summary=json.loads((a.out/'summary/CONTRAST_SUMMARY.json').read_text());assert summary['primary_bond_minus_isolated_angles']['n_structures']==19 and summary['secondary_compensated_minus_isolated_ACN']['n_structures']==19 and summary['matrix_complete_structures']==19,'Unexpected denominator; review logs'
(a.out/'REANALYSIS_AUDIT.json').write_text(json.dumps({'status':'PASS_REANALYSIS_19_STRICT_OBSERVATION_STRUCTURES','source_batch':str(root),'policy':policy,'original_source_untouched':True,'new_refinements':0,'source_config_sha256':sha(root/'BATCH_CONFIG.json'),'script_sha256':sha(Path(__file__))},indent=2)+'\n')
