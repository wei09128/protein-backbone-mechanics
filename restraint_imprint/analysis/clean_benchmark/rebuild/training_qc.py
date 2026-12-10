"""Audit historical training junctions before fitting MechLib targets."""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

FEATURE_HASH = 'e5ab08a38ad5d9e78ee3c4a8cda93154594331beb3ced952b8eba16d45464a50'
IDS_HASH = '79ab15d0ac4bb6f2b0b6efa9c4438792cfdb24c77f3f900eb48f4bd913e5f86e'
TERMS = ('angle_CaCN', 'angle_O_C_N_next', 'bond_C_N_next')
KEYS = ['pdb_id', 'chain', 'res_idx']
AA = set('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split())


def sha(path):
    digest = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def audit(rows, allowed, on_term=None):
    rows['pdb_id'] = rows['pdb_id'].str.strip().str.upper()
    present = set(rows['pdb_id'].dropna())
    if not present <= allowed or rows[KEYS].isna().any().any():
        raise ValueError(f'Unexpected IDs or missing row keys: {sorted(present - allowed)[:20]}')
    if rows.duplicated(KEYS).any():
        raise ValueError('Duplicate training residue keys')
    rows = rows.sort_values(KEYS)
    by_chain = rows.groupby(['pdb_id', 'chain'], sort=False)
    nxt = by_chain[['res_idx', 'res_name']].shift(-1)
    cn = rows['bond_C_N_next']
    adjacent = nxt['res_idx'].eq(rows['res_idx'] + 1) & nxt['res_name'].isin(AA)
    observed_link = np.isfinite(cn) & cn.gt(0) & cn.le(1.8)
    finite_backbone = np.isfinite(rows['phi_deg']) & np.isfinite(rows['psi_deg'])
    omega = rows['omega_measured_deg'].abs()
    backbone = rows['res_name'].isin(AA) & finite_backbone & omega.gt(150) & omega.le(180.001)
    valid_flag = rows['is_pro_np1'].isin([0, 1])
    pro = nxt['res_name'].eq('PRO')
    agreement = rows['is_pro_np1'].eq(pro.astype(int))
    comparable = adjacent & observed_link & backbone
    eligible = comparable & valid_flag & agreement
    terms = {}
    for term in TERMS:
        value = rows[term]
        ok = eligible & np.isfinite(value) & value.gt(0)
        if term != 'bond_C_N_next':
            ok &= value.lt(180)
        if on_term is not None:
            on_term(term, rows.loc[ok], pro[ok])
        vals = value[ok]
        phi_bin = np.floor((rows.loc[ok, 'phi_deg'] + 180) / 10).astype(int) % 36
        psi_bin = np.floor((rows.loc[ok, 'psi_deg'] + 180) / 10).astype(int) % 36
        nodes = rows.loc[ok, ['res_name']].assign(phi=phi_bin, psi=psi_bin, pro=pro[ok])
        split_counts = nodes.groupby(['res_name', 'phi', 'psi', 'pro']).size()
        terms[term] = {
            'rows': int(ok.sum()), 'before_pro': int((ok & pro).sum()),
            'non_pro': int((ok & ~pro).sum()), 'split_cells_ge_10': int(split_counts.ge(10).sum()),
            'quantiles_01_50_99': [float(x) for x in vals.quantile([.01, .5, .99])] if len(vals) else [],
        }
    return dict(rows=len(rows), training_ids_present=len(present), missing_allowed_ids=sorted(allowed-present),
                adjacent_standard_next=int(adjacent.sum()), measured_cn_link=int(observed_link.sum()),
                primary_qc_comparable=int(comparable.sum()),
                flag_unavailable=int((comparable & ~valid_flag).sum()),
                flag_disagreements=int((comparable & valid_flag & ~agreement).sum()),
                placeholder_risk_117_at_missing_link=int((rows['angle_CaCN'].eq(117) & ~observed_link).sum()),
                terms=terms)

