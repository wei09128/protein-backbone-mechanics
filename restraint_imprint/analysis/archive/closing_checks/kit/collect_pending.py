"""Collect small completion records and source scripts; no expensive reruns or raw trajectories."""
import argparse,gzip,hashlib,json,shutil
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('root',type=Path);p.add_argument('out',type=Path);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True);files=[];skipped=[]
def add(f):
 if not f.is_file():return
 rel=f.relative_to(a.root)
 if f.stat().st_size>2000000:skipped.append(str(rel));return
 target=a.out/rel;target.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(f,target);files.append({'path':str(rel),'bytes':f.stat().st_size,'sha256':hashlib.sha256(f.read_bytes()).hexdigest()})
roots=[]
for pat in ['pbm_batch_reanalysis.*','e6*','E6*','signal_vs_noise*','pbm_signal*','pbm_rdd*','blank_rdd*','pbm_clean_benchmark*','si_tables_blank_out']:
 for d in a.root.glob(pat):
  if d.is_dir():roots.append(d)
for d in sorted(set(roots)):
 for pattern in ['*.json','*.tsv','*.csv','*.py','*/*.json','*/*.py']:
  for f in d.glob(pattern):add(f)
 if d.name.lower().startswith('e6'):
  for pattern in ['prediction.txt','*/constraints.txt','*/psi4_opt.in','*/psi4_opt_optim.xyz','*/run.log','*/psi4_opt.log']:
   for f in d.glob(pattern):
    if f.suffix=='.log':
     target=a.out/f.relative_to(a.root);target.parent.mkdir(parents=True,exist_ok=True);target.write_text('\n'.join(f.read_text(errors='replace').splitlines()[-100:])+'\n');files.append({'path':str(f.relative_to(a.root)),'tail_only':True,'source_sha256':hashlib.sha256(f.read_bytes()).hexdigest()})
    else:add(f)
for name in ['pbm_signal_vs_noise.py','pbm_rdd_did.py','paper3_07_holdout_validation.py']:add(a.root/name)
for archive in a.root.glob('pbm_batch_reanalysis.*.tar.gz'):
 if archive.stat().st_size<=64*1024*1024:
  target=a.out/archive.name;shutil.copy2(archive,target);files.append({'path':archive.name,'bytes':archive.stat().st_size,'sha256':hashlib.sha256(archive.read_bytes()).hexdigest()})
features=a.root/'pbm_altloc_full_rdd_audit_v1/blank_only_geometry.csv.gz'
header=None
if features.exists():
 with gzip.open(features,'rt') as f:header=f.readline().strip()
(a.out/'RETURN_STATUS.json').write_text(json.dumps({'existing_result_roots':[str(d.relative_to(a.root)) for d in sorted(set(roots))],'copied_files':files,'oversize_files_not_copied':sorted(set(skipped)),'corrected_feature_header':header,'scope':'Read-only shallow inventory. Missing result roots do not prove a job was never run. No large feature file, PDB cache or trajectory copied.'},indent=2)+'\n')
print('Collected',len(files),'small records')
