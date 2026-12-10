"""Fit matched unsplit and next-Pro models on one audited retained cohort."""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from build_cdl_gap_rows import CDL_MAP, RES20, _accumulate
from training_qc import KEYS, TERMS, audit, sha

ALL_TERMS = tuple(dict.fromkeys([*CDL_MAP, *TERMS]))
MIN_COUNT = 10


def grids(term, data, pro):
    sums, counts = _accumulate(data, term, -180.)
    if counts.sum() == 0:
        raise ValueError(f'No observations for {term}')
    pool_sums, pool_counts = sums.sum(0), counts.sum(0)
    global_mean = float(sums.sum()/counts.sum())
    pooled = np.where(pool_counts>=MIN_COUNT, pool_sums/np.maximum(pool_counts,1), global_mean)
    base = np.where(counts>=MIN_COUNT, sums/np.maximum(counts,1), pooled)
    split, split_counts = [], []
    for flag in (False,True):
        ss,nn = _accumulate(data.loc[pro==flag],term,-180.)
        split.append(np.where(nn>=MIN_COUNT,ss/np.maximum(nn,1),base))
        split_counts.append(nn.astype(np.int64))
    return base,np.stack(split),counts.astype(np.int64),np.stack(split_counts)


def main(args):
    if args.out.exists():
        raise ValueError('Output directory must be new')
    source_manifest=json.loads(args.audit_summary.read_text())
    expected=source_manifest['outputs']['blank_only_geometry.csv.gz']
    if sha(args.geometry)!=expected:
        raise ValueError('Geometry export does not match its audit manifest')
    retained_path=Path(__file__).with_name('final_chain_manifest.csv')
    retained=pd.read_csv(retained_path,keep_default_na=False,dtype=str)
    retained_keys=pd.MultiIndex.from_frame(retained[['pdb_id','chain']])
    if len(retained)!=7938 or retained_keys.has_duplicates:
        raise ValueError('Unexpected retained chain manifest')
    columns=KEYS+['res_name','phi_deg','psi_deg','omega_measured_deg','is_pro_np1','audit_status',*ALL_TERMS]
    rows=pd.read_csv(args.geometry,usecols=columns,keep_default_na=False,low_memory=False,
                     dtype={'pdb_id':str,'chain':str,'res_name':str,'audit_status':str})
    rows['pdb_id']=rows.pdb_id.str.strip().str.upper()
    keys=pd.MultiIndex.from_frame(rows[['pdb_id','chain']])
    take=keys.isin(retained_keys)&rows.audit_status.eq('mapped')
    excluded_rows=int((~take).sum())
    rows=rows.loc[take].drop(columns='audit_status').copy()
    for column in set(columns)-{'pdb_id','chain','res_name','audit_status'}:
        rows[column]=pd.to_numeric(rows[column],errors='coerce')
    arrays={}
    samples={}

    def fit(term,data,pro):
        samples[term]=(data,pro)
        for suffix,array in zip(('unsplit','v2','n_unsplit','n_split'),grids(term,data,pro)):
            arrays[f'{term}__{suffix}']=array

    report=audit(rows,set(rows.pdb_id),fit)
    if report['flag_unavailable'] or report['flag_disagreements']:
        raise ValueError('Pro-label disagreement in retained source rows')
    common,pro=samples['angle_CaCN']
    extra={}
    for term in ALL_TERMS:
        if term in TERMS:
            continue
        value=common[term]
        upper=3. if term.startswith('bond_') else 180.
        ok=np.isfinite(value)&value.gt(0)&value.lt(upper)
        if term in {'angle_N_CA_CB','angle_C_CA_CB','bond_CA_CB'}:
            ok &= common.res_name.ne('GLY')
        data=common.loc[ok]
        for suffix,array in zip(('unsplit','v2','n_unsplit','n_split'),grids(term,data,pro[ok])):
            arrays[f'{term}__{suffix}']=array
        extra[term]=dict(rows=len(data),before_pro=int(pro[ok].sum()),non_pro=int((~pro[ok]).sum()))
        print('Fitted',term,len(data),flush=True)
    args.out.mkdir(parents=True)
    path=args.out/'training_targets.npz'
    np.savez_compressed(path,residues=np.array(RES20),node_centers=np.arange(-175,180,10),**arrays)
    ranges=[]
    for term in ALL_TERMS:
        for model,suffix in [('matched_unsplit','unsplit'),('next_pro','v2')]:
            grid=arrays[term+'__'+suffix]
            if not np.isfinite(grid).all():
                raise ValueError(f'Nonfinite fitted grid {term}')
            ranges.append(dict(term=term,model=model,minimum=float(grid.min()),maximum=float(grid.max()),
                               grid_mean=float(grid.mean())))
        n=arrays[term+'__n_split']
        base=np.broadcast_to(arrays[term+'__unsplit'],n.shape)
        if not np.array_equal(arrays[term+'__v2'][n<MIN_COUNT],base[n<MIN_COUNT]):
            raise ValueError('Split fallback differs from matched unsplit')
    pd.DataFrame(ranges).to_csv(args.out/'grid_ranges.tsv',sep='\t',index=False)
    cohorts=rows.groupby(['pdb_id','chain']).size().reset_index(name='source_rows')
    cohorts.to_csv(args.out/'training_chains.tsv',sep='\t',index=False)
    (args.out/'training_ids.txt').write_text('\n'.join(sorted(rows.pdb_id.unique()))+'\n')
    # This is raw prediction output. Closure is a recorded deployment transformation.
    correction=360-arrays['angle_CA_C_O__v2']-arrays['angle_CaCN__v2']-arrays['angle_O_C_N_next__v2']
    support=(arrays['angle_CA_C_O__n_split']>=10)&(arrays['angle_CaCN__n_split']>=10)&(arrays['angle_O_C_N_next__n_split']>=10)
    closure=dict(all_node_correction_quantiles=np.quantile(correction,[0,.01,.5,.99,1]).tolist(),
                 supported_node_correction_quantiles=np.quantile(correction[support],[0,.01,.5,.99,1]).tolist(),
                 supported_nodes=int(support.sum()))
    manifest=dict(status='clean_rebuild_ready_for_benchmark',model_names=['matched_unsplit','next_pro'],
                  cohort='Pre-2020 training chain keys intersected with the final 7938-chain retained manifest',
                  structures=rows.pdb_id.nunique(),chains=len(cohorts),source_rows=len(rows),
                  audit_source_rows_excluded=excluded_rows,audit=report,additional_terms=extra,
                  target_sha256=sha(path),terms=ALL_TERMS,split_order=['non_pro','before_pro'],min_count=MIN_COUNT,
                  fallback='Split node requires 10 observations, else matched unsplit. Unsplit residue node requires 10; pooled node also requires 10, else global training mean.',
                  interpolation='Periodic Catmull-Rom at 10-degree bin centers (-175 to 175); identical for both models',
                  closure_diagnostic=closure,closure_export='Raw O-C-N retained. Closure is applied and labeled separately for refinement deployment.',
                  inputs={str(p):sha(p) for p in [args.geometry,args.audit_summary,retained_path]},
                  code={p.name:sha(p) for p in Path(__file__).parent.glob('*.py')},
                  runtime_versions=dict(numpy=np.__version__,pandas=pd.__version__),
                  limitations=['Blank-only is a conservative sensitivity policy that also excludes valid alternate conformers',
                               'Matched unsplit baseline differs from the released v1 atlas used in existing MD',
                               'Fresh-cohort rescore and full-term refinement adapter validation remain pending'])
    (args.out/'fit_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(json.dumps({k:manifest[k] for k in ['status','structures','chains','source_rows','closure_diagnostic']},indent=2),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('geometry','audit-summary','out'):
        parser.add_argument('--'+name,type=Path,required=True)
    main(parser.parse_args())
