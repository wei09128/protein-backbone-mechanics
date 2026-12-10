"""Rescore matched clean models on the original blank-altloc held-out rows."""
import argparse
import hashlib
import json
import runpy
from pathlib import Path

import numpy as np
import pandas as pd

from build_cdl_gap_rows import B, RES20, catmull_rom_2d, cdl_group

TERMS = {
    'angle_CaCN': ('cacn_deg', 12, 'deg'),
    'angle_O_C_N_next': ('ocn_deg', 14, 'deg'),
    'bond_C_N_next': ('cn_A', 16, 'angstrom'),
}
HASHES = {
    'junctions': '8b3ccb9ee7481288c336bae9aafff8411f207a87c6cb3ecba45bcad30f110cf6',
    'metadata': '2e1a820d7e6165d4c838e77d5a999b7205bf71814115065a04e61df055cbfa92',
    'strata': '34525a769eb6b273f3bb1a0efcf964b9ceaaba61fa372dee29d08fc6b1c6bd18',
    'targets': 'ef7b86b359c84492a0be791de52a1e64112a0153142b9f9f5a0417448d2731b1',
    'fit_manifest': '967c62840cd99efa0214fd89c60bfb0e1ee45270902a31469462666cfe2438bc',
    'cdl': '79c197e5692986cde26db9aa492cecfb5b8b7d5b1f3cba4dc222bb2e04d23c68',
    'addendum': '1139dfb648a5e002b4d2abfb39307f789a7714b5a05e3a795b2180c02f829390',
}
KEY = ['pdb_id', 'component', 'chain', 'seq_i', 'seq_next']
SEED, DRAWS = 20261106, 10000


def sha(path):
    with path.open('rb') as f:
        digest = hashlib.sha256()
        for block in iter(lambda: f.read(1024 * 1024), b''):
            digest.update(block)
        return digest.hexdigest()


def checked_inputs(args):
    hashes = {name: sha(getattr(args, name)) for name in HASHES}
    for name, value in hashes.items():
        if value != HASHES[name]:
            raise ValueError(f'Frozen {name} checksum mismatch: {value}')
    manifest = json.loads(args.fit_manifest.read_text())
    if (manifest['target_sha256'] != hashes['targets'] or manifest['min_count'] != 10
            or manifest['split_order'] != ['non_pro', 'before_pro']):
        raise ValueError('Unexpected fit metadata')
    with np.load(args.targets, allow_pickle=False) as archive:
        targets = {key: archive[key] for key in archive.files}
    if (list(targets['residues']) != RES20 or
            not np.array_equal(targets['node_centers'], np.arange(-175, 180, 10))):
        raise ValueError('Unexpected target grid axes')
    for term in TERMS:
        base = targets[term+'__unsplit']
        split = targets[term+'__v2']
        n = targets[term+'__n_split']
        expected = np.broadcast_to(base, split.shape)
        if not (base.shape == (20, 36, 36) and split.shape == n.shape == (2, 20, 36, 36)
                and np.isfinite(base).all() and np.isfinite(split).all()
                and np.array_equal(split[n < 10], expected[n < 10])):
            raise ValueError(f'Invalid target grid or fallback for {term}')
    return hashes, targets


def cdl_arrays(path):
    database = runpy.run_path(str(path))['cdl_database']
    if database.version != 'CDL v1.2':
        raise ValueError('Unexpected CDL version')
    groups = sorted(database)
    arrays = {}
    for term, (_, col, _) in TERMS.items():
        grid = np.full((len(groups), B, B), np.nan)
        for i, group in enumerate(groups):
            for (phi, psi), row in database[group].items():
                if row[col] > 0:
                    grid[i, (phi + 180) // 10, (psi + 180) // 10] = row[col]
        arrays[term] = grid
    return groups, arrays


def fallback_stencil(n, idx, phi, psi):
    i = np.floor((phi + 175) / 10).astype(int)
    j = np.floor((psi + 175) / 10).astype(int)
    fallback = np.zeros(len(i), dtype=bool)
    for a in (-1, 0, 1, 2):
        for b in (-1, 0, 1, 2):
            fallback |= n[idx, (i+a) % B, (j+b) % B] < 10
    return fallback


def score_term(data, term, targets, groups, cdl):
    observed, _, _ = TERMS[term]
    incoming = term == 'bond_C_N_next'
    anchor = ('phi_next', 'psi_next', 'res_next', 'res_after_next') if incoming else (
        'phi_i', 'psi_i', 'res_i', 'res_next')
    p, q, current, following = anchor
    mask = data[observed].notna() & data[p].notna() & data[q].notna()
    mask &= data[current].isin(RES20) & data[following].isin(RES20)
    d = data.loc[mask]
    group_map = {g: i for i, g in enumerate(groups)}
    gi = np.array([group_map[cdl_group(a, b)] for a, b in zip(d[current], d[following])], dtype=int)
    ri = d.res_i.map(dict(zip(RES20, range(len(RES20))))).to_numpy(int)
    before_pro = d.res_next.eq('PRO').to_numpy()
    si = ri + len(RES20) * before_pro
    phi, psi = d.phi_i.to_numpy(), d.psi_i.to_numpy()
    base = catmull_rom_2d(targets[term+'__unsplit'], ri, phi, psi, -175)
    split = catmull_rom_2d(targets[term+'__v2'].reshape(-1, B, B), si, phi, psi, -175)
    stock = catmull_rom_2d(cdl[term], gi, d[p], d[q], -180)
    keep = np.isfinite(base) & np.isfinite(split) & np.isfinite(stock) & np.isfinite(d[observed])
    measured = d[observed].to_numpy()[keep]
    return d.loc[keep, ['pdb_id', 'component', 'refinement_stratum', 'B30_window_pass']].assign(
        v1=np.abs(base[keep] - measured), v2=np.abs(split[keep] - measured),
        cdl=np.abs(stock[keep] - measured), before_pro=before_pro[keep],
        fallback_in_16_node_stencil=fallback_stencil(
            targets[term+'__n_split'].reshape(-1, B, B), si, phi, psi)[keep])


def bootstrap(left, right=None):
    # Each index is one sequence component. Shared components receive identical weights.
    union = left.index if right is None else left.index.union(right.index)
    if not len(left) or (right is not None and not len(right)):
        raise ValueError('Empty group-level contrast')
    rng = np.random.default_rng(SEED)
    a = left.reindex(union)
    am = a.notna().to_numpy()
    av = a.fillna(0).to_numpy()
    if right is not None:
        b = right.reindex(union)
        bm = b.notna().to_numpy()
        bv = b.fillna(0).to_numpy()
    samples = []
    for start in range(0, DRAWS, 250):
        n = min(250, DRAWS-start)
        w = rng.multinomial(len(union), np.full(len(union), 1/len(union)), size=n)
        ad = w @ am.astype(float)
        if right is None:
            samples.extend((w @ av)[ad > 0] / ad[ad > 0])
        else:
            bd = w @ bm.astype(float)
            keep = (ad > 0) & (bd > 0)
            samples.extend((w @ av)[keep] / ad[keep] - (w @ bv)[keep] / bd[keep])
    return dict(estimate=float(left.mean() - (0 if right is None else right.mean())),
                ci95=np.quantile(samples, [.025, .975]).tolist(), valid_draws=len(samples),
                groups_left=len(left), groups_right=len(right) if right is not None else None,
                groups_shared=len(left.index.intersection(right.index)) if right is not None else None)


def summarize(scored):
    output, structures = {}, []
    post = ['PHENIX_post_default']
    refmac = ['REFMAC']
    expanded = ['REFMAC', 'BUSTER', 'SHELXL']
    for subset, rows in [('B30_primary', scored[scored.B30_window_pass.eq('pass')]), ('full', scored),
                         ('B30_before_pro', scored[scored.B30_window_pass.eq('pass') & scored.before_pro]),
                         ('full_before_pro', scored[scored.before_pro])]:
        idx = ['pdb_id', 'component', 'refinement_stratum']
        agg = rows.groupby(idx, sort=True).agg(
            v1=('v1','mean'), v2=('v2','mean'), cdl=('cdl','mean'),
            junctions=('v1','size'), fallback_stencils=('fallback_in_16_node_stencil','sum'))
        agg = agg.reset_index()
        structures.append(agg.assign(subset=subset))

        def select(strata):
            return agg if strata is None else agg[agg.refinement_stratum.isin(strata)]

        def delta(strata, first, second):
            s = select(strata)
            return (s[first] - s[second]).groupby(s.component).mean()

        def coverage(strata):
            s = select(strata)
            means = s.groupby('component')[['v1', 'v2', 'cdl']].mean().mean()
            return dict(structures=len(s), groups=s.component.nunique(), junctions=int(s.junctions.sum()),
                        fallback_stencils=int(s.fallback_stencils.sum()), group_weighted_mae=means.to_dict())

        tests = {'v2_minus_unsplit_all': bootstrap(delta(None,'v2','v1'))}
        for label, comp in [('refmac',refmac), ('expanded',expanded)]:
            tests[f'v2_minus_cdl_{label}'] = bootstrap(delta(comp,'v2','cdl'))
            for model in ('v1','v2'):
                tests[f'cdl_advantage_post_minus_{label}_vs_{model}'] = bootstrap(
                    delta(post,model,'cdl'), delta(comp,model,'cdl'))
        output[subset] = dict(tests=tests, coverage={label: coverage(strata) for label, strata in
                              [('all',None), ('post_default',post), ('refmac',refmac), ('expanded',expanded)]})
    return output, pd.concat(structures, ignore_index=True)


def main(args):
    hashes, targets = checked_inputs(args)
    groups, cdl = cdl_arrays(args.cdl)
    if args.check_only:
        print('PASS: locked input hashes, training fallback and CDL grid load')
        return
    if args.out is None:
        raise ValueError('--out is required for scoring')
    dtypes = {name: str for name in KEY[:3]}
    rows = pd.read_csv(args.junctions, sep='\t', dtype=dtypes)
    meta = pd.read_csv(args.metadata, sep='\t', dtype=dtypes, usecols=KEY+['B30_window_pass'])
    strata = pd.read_csv(args.strata, sep='\t', dtype=str, usecols=['pdb_id','component','refinement_stratum'])
    data = rows.merge(meta, on=KEY, validate='one_to_one').merge(strata, on=KEY[:2], validate='many_to_one')
    if (len(data) != len(meta) or len(data) != len(rows) or len(data) != 618881
            or data.pdb_id.nunique() != 1295 or data.component.nunique() != 479
            or data.B30_window_pass.eq('pass').sum() != 386705):
        raise ValueError('Unexpected scoring join or QC denominators')
    args.out.mkdir()
    summary = {}
    all_structures = []
    for term, (_, _, unit) in TERMS.items():
        scores = score_term(data, term, targets, groups, cdl)
        result, by_structure = summarize(scores)
        summary[term] = dict(unit=unit, subsets=result, rows_before_common_coverage=len(data),
                             rows_after_common_coverage=len(scores))
        all_structures.append(by_structure.assign(term=term, unit=unit))
    pd.concat(all_structures).to_csv(args.out/'structure_mae.tsv', sep='\t', index=False)
    manifest = dict(input_sha256=hashes, code_sha256={p.name:sha(p) for p in
                    (Path(__file__),Path(__file__).with_name('build_cdl_gap_rows.py'))},
                    seed=SEED, draws=DRAWS, results=summary)
    (args.out/'score_summary.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print('Return:', args.out/'score_summary.json', args.out/'structure_mae.tsv')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for key in HASHES:
        parser.add_argument('--'+key.replace('_','-'), type=Path, required=True)
    parser.add_argument('--out', type=Path)
    parser.add_argument('--check-only', action='store_true')
    main(parser.parse_args())
