import argparse,json
from pathlib import Path
import pandas as pd
from fourier import sha
p=argparse.ArgumentParser();p.add_argument('--csv',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();a.output.mkdir(parents=True,exist_ok=False)
assert sha(a.csv)=='8171d49b54b7efdcda303365a0d32fb439076925f0278f8d865785d4e9d6f2b8'
d=pd.read_csv(a.csv,usecols=['pdb_id','chain'],dtype=str).drop_duplicates();g=pd.read_csv(Path(__file__).parent/'evidence/historical_chain_groups.tsv',sep='\t',dtype=str);d.pdb_id=d.pdb_id.str.upper();g.pdb_id=g.pdb_id.str.upper();assert not g.duplicated(['pdb_id','chain']).any();q=d.merge(g[['pdb_id','chain','homology_cluster']],on=['pdb_id','chain'],how='left',validate='one_to_one');q.to_csv(a.output/'chain_coverage.csv',index=False)
missing=q[q.homology_cluster.isna()];report={'status':'INCOMPLETE_NO_REFIT' if len(missing) else 'COVERAGE_PASS','atlas_sha256':sha(a.csv),'historical_map_sha256':sha(Path(__file__).parent/'evidence/historical_chain_groups.tsv'),'atlas_chains':len(q),'missing_chains':len(missing),'source':'Historical MMseqs30% identity80%coverage clusters; old discovery/replication labels are ignored','limitations':['Historical sequence/extraction provenance needs final review','Coverage does not guarantee removal of all remote homology']}
if not len(missing):
 # Join clusters sharing a PDB so all chains in an entry stay together.
 parent={x:x for x in q.homology_cluster.unique()}
 def find(x):
  while parent[x]!=x:parent[x]=parent[parent[x]];x=parent[x]
  return x
 for pdb,r in q.groupby('pdb_id'):
  ids=list(r.homology_cluster)
  for x in ids[1:]:parent[find(x)]=find(ids[0])
 q['group_id']=q.homology_cluster.map(find);q[['pdb_id','group_id']].drop_duplicates().sort_values('pdb_id').to_csv(a.output/'groups.csv',index=False);report['groups']=q.group_id.nunique()
(a.output/'SUMMARY.json').write_text(json.dumps(report,indent=2));print(report)
