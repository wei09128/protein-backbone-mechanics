"""Run one PHENIX arm with isolated in-memory CDL row replacements."""
import atexit
import hashlib
import importlib
import inspect
import os
from pathlib import Path
import runpy
import sys

EDITS = {
    'aco': {'mACO': 1.},
    'ocn': {'mOCN': 1.},
    'cac': {'mAC': .01},
    'nca': {'mNA': .01},
    'cacn': {'mACN': 1.},
    'tau': {'mNAC': 1.},
    'compensated': {'mACN': 1., 'mOCN': -1.},
}
COLS = {'mAC':22, 'mNA':18, 'mACN':12, 'mNAC':6, 'mOCN':14, 'mACO':10}


def replace_rows(database, edits):
    changed = 0
    for grid in database.values():
        for key, row in grid.items():
            if len(row) != 26:
                raise ValueError('Unexpected CDL row length')
            if edits and all(row[i] > 0 for i in edits):
                new = list(row)
                for i, delta in edits.items():
                    new[i] += delta
                grid[key] = new
                changed += 1
    return changed


def main():
    arm, entry, *args = sys.argv[1:]
    os.environ['LIBTBX_DISPATCHER_NAME'] = 'phenix.refine'
    lib = importlib.import_module('mmtbx.conformation_dependent_library')
    db = importlib.import_module('mmtbx.conformation_dependent_library.cdl_database')
    from mmtbx.conformation_dependent_library.cdl_setup import columns

    digest = hashlib.sha256(Path(db.__file__).read_bytes()).hexdigest()
    if digest != '79c197e5692986cde26db9aa492cecfb5b8b7d5b1f3cba4dc222bb2e04d23c68':
        raise ValueError(f'Unexpected CDL database checksum {digest}')
    if (lib.cdl_database is not db.cdl_database or len(db.cdl_database)!=8
            or any(len(grid)!=1296 for grid in db.cdl_database.values())
            or any(columns.index(name)!=index for name,index in COLS.items())):
        raise ValueError('Unexpected CDL table identity or schema')
    edits = {}
    if arm != 'stock':
        name, sign = arm.rsplit('_', 1)
        factor = {'plus':1,'minus':-1}[sign]
        edits = {COLS[k]:factor*v for k,v in EDITS[name].items()}
    changed = replace_rows(db.cdl_database, edits)
    if edits and not changed:
        raise ValueError('No CDL edits applied')

    original = lib.get_restraint_values
    sig = inspect.signature(original)
    calls = 0

    def traced(*args, **kwargs):
        nonlocal calls
        bound = sig.bind(*args, **kwargs)
        bound.apply_defaults()
        if bound.arguments['interpolate'] or bound.arguments['cdl_svl']:
            raise ValueError('Expected discrete stock CDL lookup')
        calls += 1
        return original(*args, **kwargs)

    lib.get_restraint_values = traced
    atexit.register(lambda: print(f'PBM discrete CDL calls={calls}', flush=True))
    print(f'PBM arm={arm} changed_rows={changed} shifts={edits}', flush=True)
    sys.argv = [entry, *args]
    runpy.run_path(entry, run_name='__main__')


if __name__ == '__main__':
    main()
