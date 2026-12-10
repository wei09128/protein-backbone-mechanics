import sys
from pathlib import Path
import numpy as np,pandas as pd
from ptrans_checks import Surface,labels,contrasts,vkey
sys.path.insert(0,str(Path(__file__).parent/'source_modules'))
import pbm_ptrans_natural_experiment as P
N=120;ids=['X'+str(i) for i in range(N)];H=pd.DataFrame(index=ids);H['family']=['REFMAC']*90+['PHENIX']*30;H['refmac_version']=['5.8.0189']*30+['5.8.0222']*30+['5.8.0352']*30+['']*30;H['phenix_build']=[np.nan]*90+[2500]*30;H['resolution']=np.tile([.9,1.3,1.8],40);H['dep_date']=['2015-01-01']*30+['2019-01-01']*30+['2023-01-01']*30+['2017-01-01']*15+['2019-01-01']*15;H=labels(H)
rows=[]
for i,pid in enumerate(ids):
 for flag,count in [(0,24),(1,4)]:
  for j in range(count):
   y=115+(2 if 30<=i<60 else 3 if 60<=i<90 else 0)*flag+.01*(i%7)+.001*j
   rows.append({'pdb_id':pid,'cls':'NonPGIV','pc':0,'qc':0,'flag':flag,'is_pro_np1':flag,'angle_CaCN':y,'angle_O_C_N_next':y+1,'bond_C_N_next':y/100})
df=pd.DataFrame(rows);ref=set(H.index[H.dep_date<'2018-04-16']);model=Surface(df,'angle_CaCN',H,np.arange(N)//2,ref)
R=P.residuals(df,ref,5);S=P.per_structure(df,R,3,20);assert np.allclose(model.point_y,S.reindex(H.index).d_angle_CaCN)
x=contrasts(model.point_y,H,np.ones(N));assert np.isclose(x['new_minus_old|all'],2.) and np.isclose(x['late_minus_old|all'],3.)
assert np.allclose(model.reference(np.ones(N)),model.fixed_ref,equal_nan=True)
r=model.run(30,123);assert r['contrasts']['new_minus_old|all']['valid_draws']==30
# Shared group weights must apply to reference and evaluation, including paired duplicate structures.
w=np.repeat(np.arange(1,61),2);assert np.isfinite(model.values(model.reference(w))[model.keep]).all()
print('PASS reference reconstruction, effect direction, support and shared-group weighting checks')

assert vkey('5.8')==(5,8,0) and vkey('8.0')==(8,0,0) and vkey('5.8.0189')==(5,8,189)
saved=pd.read_csv(Path(__file__).parent/'inputs/ORIGINAL_REF_VERSION_SCORES.tsv',sep='\t',dtype={'refmac_version':str}).set_index('pdb_id');parsed=labels(saved)
for era in ['old','new','late']:assert np.array_equal(parsed[era].to_numpy(),saved.grp.eq(era).to_numpy()),('Version group differs',era)
original=__import__('json').loads((Path(__file__).parent/'inputs/ORIGINAL_PTRANS_FIXED_CONTROL.json').read_text())
for term in ['angle_CaCN','angle_O_C_N_next','bond_C_N_next']:
 c=contrasts(parsed['d_'+term].to_numpy(),parsed,np.ones(len(parsed)))
 for era in ['new','late']:assert np.isclose(c[era+'_minus_old|all'],original['test1_within_refmac_versions'][term][era+'_minus_old']['estimate'],atol=1e-12)
print('PASS real returned version-group membership and all six historical point estimates')
