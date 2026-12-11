#!/usr/bin/env python
"""
Find the Paper III atlas, verify it, and write a slim gzipped copy for the PROT-26-00595 revision.

Run in WSL (same conda env you use for PBM):
    python export_atlas.py
or point it at the file directly:
    python export_atlas.py --csv /path/to/chain_audit_features_pisces_consistent.csv

Output: atlas_for_revision.csv.gz next to the input (about 15-25 MB). Upload that file in the chat.
"""
import argparse, glob, hashlib, os, sys

NAME = 'chain_audit_features_pisces_consistent.csv'
SHA = '8171d49b54b7efdcda303365a0d32fb439076925f0278f8d865785d4e9d6f2b8'
GUESSES = ['/mnt/c/Wei/PBM/' + NAME, '/mnt/c/Wei/PBM/' + NAME + '.gz',
           os.path.expanduser('~/PBM/' + NAME), './' + NAME]
SEARCH_ROOTS = ['/mnt/c/Wei', '/mnt/d', os.path.expanduser('~')]
# column name variants -> standard name
WANT = {'pdb_id': ['pdb_id', 'pdb'], 'chain': ['chain', 'chain_id'], 'res_seq': ['res_seq', 'res_idx', 'resnum', 'res_num'],
        'res_name': ['res_name', 'resname'], 'phi_deg': ['phi_deg', 'phi'], 'psi_deg': ['psi_deg', 'psi'],
        'tau_deg': ['tau_deg', 'tau'],
        'steric_mindist_phi': ['steric_mindist_phi'], 'steric_mindist_psi': ['steric_mindist_psi']}


def find():
    for g in GUESSES:
        if os.path.exists(g):
            return g
    print('Not at the usual place; searching (may take a minute)...', flush=True)
    for root in SEARCH_ROOTS:
        hits = glob.glob(os.path.join(root, '**', NAME + '*'), recursive=True)
        hits = [h for h in hits if h.endswith(('.csv', '.csv.gz'))]
        if hits:
            print('Found:', *hits, sep='\n  ')
            return hits[0]
    sys.exit('Could not find %s. Rerun with --csv <path>.' % NAME)


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--csv')
    ap.add_argument('--out')
    a = ap.parse_args()
    import pandas as pd
    path = a.csv or find()
    print('Atlas:', path)
    if path.endswith('.csv'):
        s = sha256(path)
        print('SHA-256 %s  %s' % (s, 'OK (matches the manuscript)' if s == SHA else 'DIFFERENT from manuscript 8171d49b... - tell Claude'))
    head = pd.read_csv(path, nrows=0).columns
    use = {}
    for std, alts in WANT.items():
        hit = next((c for c in alts if c in head), None)
        if hit is None:
            sys.exit('Missing column for %s (looked for %s). Columns present: %s' % (std, alts, list(head)))
        use[hit] = std
    df = pd.read_csv(path, usecols=list(use)).rename(columns=use)[list(WANT)]
    print('Rows %d, PDB entries %d (manuscript: 1,636,322 and 7,938)' % (len(df), df.pdb_id.nunique()))
    out = a.out or os.path.join(os.path.dirname(os.path.abspath(path)), 'atlas_for_revision.csv.gz')
    df.to_csv(out, index=False, float_format='%.4f', compression='gzip')
    print('Wrote %s (%.1f MB). Upload this file in the chat.' % (out, os.path.getsize(out) / 1e6))


if __name__ == '__main__':
    main()
