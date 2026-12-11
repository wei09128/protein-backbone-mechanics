#!/usr/bin/env python3
import argparse,json,csv,gzip,hashlib,itertools,zipfile
from pathlib import Path
from collections import defaultdict,Counter
import numpy as np
from scipy.spatial import cKDTree
STANDARD=set('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split());BB={'N','CA','C','O','OXT'}
CHI={'ARG':'CG','ASN':'CG','ASP':'CG','CYS':'SG','GLN':'CG','GLU':'CG','HIS':'CG','ILE':'CG1','LEU':'CG','LYS':'CG','MET':'CG','PHE':'CG','PRO':'CG','SER':'OG','THR':'OG1','TRP':'CG','TYR':'CG','VAL':'CG1'}
def dih(a,b,c,d):
 b0=a-b;b1=c-b;b2=d-c;b1=b1/np.linalg.norm(b1);v=b0-np.dot(b0,b1)*b1;w=b2-np.dot(b2,b1)*b1
 if min(np.linalg.norm(v),np.linalg.norm(w))<1e-10:raise ValueError('degenerate')
 return float(np.degrees(np.arctan2(np.dot(np.cross(b1,v),w),np.dot(v,w))))
def angle(a,b,c):
 u=a-b;v=c-b;return float(np.degrees(np.arccos(np.clip(np.dot(u,v)/np.linalg.norm(u)/np.linalg.norm(v),-1,1))))
def delta(a,b):return (b-a+180)%360-180

def parse(f):
 residues={};segment=0;op=gzip.open if f.suffix=='.gz' else open
 with op(f,'rt',errors='replace') as fh:
  for l in fh:
   if l.startswith('ENDMDL'):break
   if l.startswith('TER'):segment+=1
   if not l.startswith('ATOM  ') or len(l)<66 or l[17:20].strip() not in STANDARD:continue
   name=l[12:16].strip();elem=l[76:78].strip() if len(l)>=78 else name[:1]
   if elem in ('H','D') or name.lstrip('0123456789').startswith(('H','D')):continue
   try:v=(np.array([float(l[i:i+8]) for i in (30,38,46)]),float(l[54:60]),float(l[60:66]))
   except ValueError:continue
   k=(segment,l[21],l[22:26].strip(),l[26],l[17:20].strip());s=residues.setdefault(k,defaultdict(dict))[l[16].strip()]
   s[name]=None if name in s else v
 return residues

def conformer(s,label):
 c=dict(s.get('',{}));c.update(s.get(label,{}));return c

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--intake',required=True,type=Path);ap.add_argument('--output',required=True,type=Path);a=ap.parse_args()
 if a.output.exists():ap.error('New output required')
 with zipfile.ZipFile(a.intake) as z:files=json.loads(z.read('file_manifest.json'))
 rows=[];errors=[];counts=Counter()
 for fi,entry in enumerate(files):
  if entry['status']!='PARSED':continue
  f=Path(entry['path'])
  if not f.exists() or hashlib.sha256(f.read_bytes()).hexdigest()!=entry['sha256']:raise RuntimeError('Missing or changed cache file: '+str(f))
  try:r=parse(f)
  except Exception as e:errors.append({'pdb_id':entry['pdb_id'],'error':str(e)});continue
  keys=list(r);coords=[];atoms=[]
  for k,s in r.items():
   if set(s)=={''}:
    for n,v in s[''].items():
     if n not in BB and v is not None and v[1]>=.9 and v[2]<=30:coords.append(v[0]);atoms.append((k,n))
  tree=cKDTree(coords) if coords else None
  for ii,k in enumerate(keys):
   labels=sorted(x for x in r[k] if x)
   if len(labels)<2 or ii==0 or ii+1==len(keys):continue
   prev,nxt=keys[ii-1],keys[ii+1]
   if prev[:2]!=k[:2] or nxt[:2]!=k[:2]:continue
   states={}
   for lab in labels:
    c=conformer(r[k],lab);pc=conformer(r[prev],lab)
    nc=conformer(r[nxt],lab)
    # Neighbor atoms must be shared, or explicitly present in this label.
    if any(n not in c or c[n] is None for n in BB-{'OXT'}):continue
    if 'C' not in pc or pc['C'] is None or 'N' not in nc or nc['N'] is None:continue
    if any(v is None for v in c.values()):continue
    explicit=r[k][lab]
    if min(v[1] for v in explicit.values())<.2 or max(c[n][2] for n in ['N','CA','C','O'])>30:continue
    xyz=lambda n:c[n][0]
    if not (.9<np.linalg.norm(xyz('N')-pc['C'][0])<1.8 and .9<np.linalg.norm(nc['N'][0]-xyz('C'))<1.8):continue
    try:
     phi=dih(pc['C'][0],xyz('N'),xyz('CA'),xyz('C'));psi=dih(xyz('N'),xyz('CA'),xyz('C'),nc['N'][0]);tau=angle(xyz('N'),xyz('CA'),xyz('C'))
     cn=CHI.get(k[4]);chi=dih(xyz('N'),xyz('CA'),xyz('CB'),xyz(cn)) if cn and all(n in c for n in ['CB',cn]) else None
    except (ValueError,KeyError):continue
    distances={}
    if tree:
     for n,v in c.items():
      if n in BB:continue
      for j in tree.query_ball_point(v[0],5.0):
       pk,pn=atoms[j]
       if pk in [k,prev,nxt]:continue
       pair=(n,pk,pn);distances[pair]=float(np.linalg.norm(v[0]-coords[j]))
    states[lab]=(c,phi,psi,tau,chi,distances)
   for la,lb in itertools.combinations(states,2):
    ca,pa,qa,ta,xa,da=states[la];cb,pb,qb,tb,xb,db=states[lb];counts['geometry_pairs']+=1
    changed=any(not np.array_equal(ca[n][0],cb[n][0]) for n in ['N','CA','C'])
    if not changed:counts['identical_tau_atoms']+=1
    if abs(delta(pa,pb))>5 or abs(delta(qa,qb))>5:counts['phi_psi_unmatched']+=1;continue
    # Identical target atom coverage; missing atoms cannot represent loss of contact.
    if set(ca)!=set(cb):counts['atom_coverage_mismatch']+=1;continue
    switches=[]
    for pair in sorted(set(da)|set(db),key=str):
     x=da.get(pair,5.0);y=db.get(pair,5.0)
     if (x<=3.5 and y>=4.5) or (y<=3.5 and x>=4.5):switches.append(dict(target_atom=pair[0],partner=list(pair[1]),partner_atom=pair[2],distance_a=x,distance_b=y,outside_search_radius_a=pair not in da,outside_search_radius_b=pair not in db))
    rows.append(dict(pdb_id=entry['pdb_id'],residue=list(k),altloc_a=la,altloc_b=lb,phi_a=pa,phi_b=pb,psi_a=qa,psi_b=qb,tau_a=ta,tau_b=tb,delta_tau_deg=tb-ta,tau_atoms_changed=changed,chi1_a=xa,chi1_b=xb,delta_chi1_deg=delta(xa,xb) if xa is not None and xb is not None else None,contact_switches=switches,contact_switch_count=len(switches),candidate_only=True))
  if (fi+1)%500==0:print(f'{fi+1}/{len(files)}; {len(rows)} matched pairs',flush=True)
 a.output.mkdir(parents=True)
 with gzip.open(a.output/'pairs.jsonl.gz','wt') as f:
  for row in rows:f.write(json.dumps(row)+'\n')
 summary={'status':'CANDIDATES_REQUIRE_COORDINATE_AND_DENSITY_REVIEW','matched_pairs':len(rows),'pairs_with_contact_switch':sum(bool(r['contact_switches']) for r in rows),'pairs_with_contact_switch_and_changed_tau_atoms':sum(bool(r['contact_switches']) and r['tau_atoms_changed'] for r in rows),'structures_with_contact_switch':len({r['pdb_id'] for r in rows if r['contact_switches']}),'attrition':dict(counts),'parse_errors':errors,'runner_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'limitations':['Fixed partner residues only; no partner alternate-label coupling assumed.','Adjacent backbone label correspondence remains provisional and requires review.','Heavy-atom distance switch is not a validated energetic or hydrogen-bond interaction.','Asymmetric-unit contacts only; symmetry contacts not included.','Only chi1 computed; symmetry-related chi1 naming not corrected.','All chains; no homology partition or density validation. No effect-size selection.']}
 (a.output/'summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
 with zipfile.ZipFile(str(a.output)+'_RETURN.zip','w',zipfile.ZIP_DEFLATED) as z:
  for f in a.output.iterdir():z.write(f,f.name)
 print(str(a.output)+'_RETURN.zip')
if __name__=='__main__':main()
