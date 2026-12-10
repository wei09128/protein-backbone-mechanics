#!/usr/bin/env python
"""POST HOC sensitivity (not registered; decides nothing): does excluding the residues with QC failures change any
angle's category? Reuses the frozen scorer's own functions (qmc_v11.endpoint, decide) after a hash check, on:
  A  all passing cases (must reproduce QM_CONFIRM_RESULT.json exactly; a self-check)
  B  only residues with all 8 cases passing (drops every residue that had a failure)
  C  all residues, dropping every point in the region where the failures lie (phi <= -125, psi >= 135)
Writes ~/pbm_qm_confirm_orca/QM_SENS_FAILURES_POSTHOC.json; never touches QM_CONFIRM_RESULT.json.
  ~/miniconda3/envs/mechlib_qm_solv/bin/python -I qm_failure_sensitivity.py"""
import hashlib, importlib.util, json, sys
from pathlib import Path
import numpy as np
KIT = Path('/mnt/c/Wei/PBM/PBM_QM_CONFIRM_v2'); OUT = Path.home() / 'pbm_qm_confirm_orca'
V11_SHA = '150c73330036aaab601393c883ff8102102b4824465425da17a1e46cd33f5a27'
if hashlib.sha256((KIT / 'qmc_v11.py').read_bytes()).hexdigest() != V11_SHA: sys.exit('STOP: qmc_v11.py is not the frozen file')
s = importlib.util.spec_from_file_location('qmc_v11', KIT / 'qmc_v11.py'); q = importlib.util.module_from_spec(s); s.loader.exec_module(q)
q.check_spec()
dz = json.loads((OUT / 'DESIGN.json').read_text()); pts = {(p['residue'], int(p['order'])): p for p in q.load_points()}
residues = q.TWELVE if dz['residues'] == 12 else sorted({r for r, _ in pts})
design = [(r, o) for r in residues for o in range(1, dz['k'] + 1)]
st = {(x['residue'], x['order']): x for x in q.statuses(OUT) if x['basis'] == dz['basis']}
passed = [c for c in design if st[c]['status'] == 'PASS']
failed = [c for c in design if st[c]['status'] != 'PASS']
rows = [x for x in q.read_tsv(KIT / 'inputs' / 'QM_POINTS_RHO_v1_0.tsv') if int(x['k']) == dz['k']]
rho = {qt: float([x for x in rows if x['term'] == lt][0]['rho']) for qt, lt in q.ANGLES.items()}

def run(cases):
    resv = np.array([c[0] for c in cases]); eps = {}
    for qt, lt in q.ANGLES.items():
        qm = np.array([st[c]['terms'][qt] for c in cases]); v3 = np.array([float(pts[c][f'v3_{lt}']) for c in cases])
        v2 = np.array([float(pts[c][f'v2_{lt}']) for c in cases]); e = q.endpoint(qm, v3, v2, resv, 0.0)
        eps[qt] = None if e['r'] < 0.3 else e
        eps[qt + '_r'] = e['r']; eps[qt + '_e'] = e
    gated = {qt: eps[qt] for qt in q.ANGLES}; verdict = q.decide(gated, rho)
    out = {}
    for qt in q.ANGLES:
        e = eps[qt + '_e']
        out[qt] = dict(verdict=verdict[qt], slope=round(e['slope'], 3), interval=[round(v, 3) for v in e['interval']], r=round(e['r'], 3),
                       holm=(None if gated[qt] is None else {k: float(f'{v:.3g}') for k, v in gated[qt]['p'].items()}))
    return dict(G=len(set(resv)), n=len(cases), angles=out)

bad_res = sorted({c[0] for c in failed}); B = [c for c in passed if c[0] not in bad_res]
C = [c for c in passed if not (float(pts[c]['phi']) <= -125 and float(pts[c]['psi']) >= 135)]
res = dict(note='POST HOC, not registered; decides nothing', failed=[f'{r}-{o} (phi {pts[(r, o)]["phi"]}, psi {pts[(r, o)]["psi"]})' for r, o in failed],
           A_all_passing=run(passed), B_complete_residues_only=dict(dropped_residues=bad_res, **run(B)),
           C_without_failure_region=dict(region='phi <= -125 and psi >= 135', **run(C)), rho=rho)
ref = json.loads((OUT / 'QM_CONFIRM_RESULT.json').read_text())
res['A_reproduces_registered_result'] = all(res['A_all_passing']['angles'][a]['verdict'] == ref['verdict'][a] and
                                           abs(res['A_all_passing']['angles'][a]['slope'] - ref['secondary'][a]['endpoint']['slope']) < 1e-3 for a in q.ANGLES)
(OUT / 'QM_SENS_FAILURES_POSTHOC.json').write_text(json.dumps(res, indent=1) + '\n')
print(json.dumps(res, indent=1))
