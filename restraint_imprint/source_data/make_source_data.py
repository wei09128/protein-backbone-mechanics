#!/usr/bin/env python3
"""Source Data workbook for Chen & Lu, "The restraint imprint" (Nature Communications).
One sheet per main figure; each panel is a block headed by its panel letter, what is plotted and the source file.
Reads the public repository (restraint_imprint/); the two packages not in the repository are optional:
  python3 make_source_data.py REPO_DIR OUT.xlsx [--fig1 PBM_TRANSMISSION_FIGURE1_v1] [--ppd PBM_PTRANS_PREDICTION_AND_DICTIONARY_v1]
Values are the plotted data (per structure, per cell, per year, ...) and, where the figure shows summaries, the summary
numbers exactly as returned by the analysis; no new fitting. Bootstrap means use the figure scripts' own seeds."""
import argparse, json, re
from pathlib import Path
import numpy as np, pandas as pd

ap = argparse.ArgumentParser(); ap.add_argument('repo'); ap.add_argument('out'); ap.add_argument('--fig1'); ap.add_argument('--ppd'); ap.add_argument('--ptrans_sites')
a = ap.parse_args(); RI = Path(a.repo) / 'restraint_imprint'
CC = RI / 'analysis/archive/closing_checks'
F2V = RI / 'manuscript/figures_natcommun/FIGURE2_VALUES.json'
SHEETS, MISSING = {}, []

def block(fig, panel, what, src, df):
    SHEETS.setdefault(fig, []).append((panel, what, src, df.reset_index(drop=True)))

def boot_mean(x, n=4000, seed=1):
    x = np.asarray(x, float); rng = np.random.default_rng(seed); b = x[rng.integers(0, len(x), (n, len(x)))].mean(1)
    return x.mean(), np.percentile(b, 2.5), np.percentile(b, 97.5)

BANDLAB = {'le1.0': '≤1.0 Å', 'gt1.0_le1.5': '>1.0–1.5 Å', 'gt1.5_le2.0': '>1.5–2.0 Å'}
# ---------------- Figure 1: controlled response ----------------
sv = pd.read_csv(RI / 'kits/PBM_REFMAC_RESPONSE_v1/inputs/PHENIX_STRUCTURE_VALUES.tsv', sep='\t')
src1 = 'kits/PBM_REFMAC_RESPONSE_v1/inputs/PHENIX_STRUCTURE_VALUES.tsv (19 structures)'
t = sv[['pdb_id', 'band']].assign(resolution_band=sv.band.map(BANDLAB))
for c, n in (('cac', 'Ca-C_bond_pct'), ('nca', 'N-Ca_bond_pct'), ('cacn', 'Ca-C-N_isolated_pct'), ('tau', 'tau_pct')): t[n] = sv[c] * 100
block('Figure 1', 'B', 'Transmission per structure (%) for bond (±0.010 Å) and isolated angle (±1°) edits', src1, t)
rows = []
for b in BANDLAB:
    s = sv[sv.band == b]
    rows.append({'resolution_band': BANDLAB[b], 'n_structures': len(s), **{f'{n}_mean_pct': s[c].mean() * 100 for c, n in (('cac', 'Ca-C'), ('compensated', 'Ca-C-N_compensated'), ('tau', 'tau'), ('cacn', 'Ca-C-N_isolated'))}})
block('Figure 1', 'C', 'Band means of transmission (%; exploratory)', src1, pd.DataFrame(rows))
block('Figure 1', 'D', 'Ca-C-N transmission per structure: isolated edit vs sum-preserving (compensated) edit (%)', src1,
      sv[['pdb_id']].assign(resolution_band=sv.band.map(BANDLAB), isolated_pct=sv.cacn * 100, compensated_pct=sv.compensated * 100))
if a.fig1 and (Path(a.fig1) / 'INDEPENDENT_REVIEW.json').exists():
    M = np.array(json.loads((Path(a.fig1) / 'INDEPENDENT_REVIEW.json').read_text())['matrix_prediction']['mean_of_structure_matrices'])
    lbl = ['Ca-C-N', 'Ca-C-O', 'O-C-N']
    block('Figure 1', 'E', 'Mean response matrix over 19 structures (row = measured angle, column = edited target)', 'PBM_TRANSMISSION_FIGURE1_v1/INDEPENDENT_REVIEW.json',
          pd.DataFrame(M, columns=[f'edit_{x}' for x in lbl]).assign(measured=lbl)[['measured'] + [f'edit_{x}' for x in lbl]])
    P = np.eye(3) - np.ones((3, 3)) / 3; tt = (M * P).sum() / (P * P).sum()
    block('Figure 1', 'F', f'Matrix entries against the projector fit t·(I − J/3), t = {tt:.3f}', 'derived from panel E',
          pd.DataFrame({'measured': np.repeat(lbl, 3), 'edited': lbl * 3, 'projector_value': (tt * P).ravel(), 'matrix_entry': M.ravel()}))
else: MISSING.append('Figure 1E-F: needs PBM_TRANSMISSION_FIGURE1_v1/INDEPENDENT_REVIEW.json (--fig1)')
block('Figure 1', 'G', 'Error predicting the withheld compensated edit (°): targets copied vs response matrix', src1,
      sv[['pdb_id']].assign(resolution_band=sv.band.map(BANDLAB), targets_copied_error=sv.identity_mae, matrix_error=sv.matrix_mae))
block('Figure 1', 'H', 'Half-amplitude comparison in 4YCA (°; ledger T6, exploratory)', 'evidence ledger T6',
      pd.DataFrame({'edit_size': ['±1°', '±0.5°'], 'targets_copied_error': [0.062, 0.032], 'matrix_error': [0.030, 0.039]}))

# ---------------- Figure 2: predicting a library change ----------------
if a.ppd and Path(a.ppd).exists():
    pp = Path(a.ppd)
    block('Figure 2', 'A', 'April 2018 CCP4 peptide-link revision: target and weight changes', 'PBM_PTRANS_PREDICTION_AND_DICTIONARY_v1/LINK_ANGLE_DIFF.tsv', pd.read_csv(pp / 'LINK_ANGLE_DIFF.tsv', sep='\t'))
    block('Figure 2', 'B-C', '4YCA before-Pro junctions: observed vs predicted response per site, all predictors', 'PBM_PTRANS_PREDICTION_AND_DICTIONARY_v1/SITE_PREDICTIONS.tsv', pd.read_csv(pp / 'SITE_PREDICTIONS.tsv', sep='\t'))
    block('Figure 2', 'D', 'Prediction error by predictor (per site and mean vector)', 'PBM_PTRANS_PREDICTION_AND_DICTIONARY_v1/PREDICTION_METHODS.tsv', pd.read_csv(pp / 'PREDICTION_METHODS.tsv', sep='\t'))
else:
    # Fallback: values recorded in the evidence ledger (N10, N10b, N17) from the hash-matched CCP4 snapshots and the 4YCA run
    block('Figure 2', 'A', 'April 2018 CCP4 peptide-link revision (mon_lib_list.cif snapshots a683db68 -> 2bc9cc94): target and sigma changes',
          'evidence ledger N10, N10b (hash-matched snapshots; file sha f3b2b8ed / 4fcb5cca)',
          pd.DataFrame([('PTRANS', 'Ca-C-N', 116.9, 118.415, None, None), ('PTRANS', 'O-C-N', 123.0, 121.016, None, None),
                        ('PTRANS', 'C-N (Å)', 1.341, 1.352, None, None), ('PTRANS', 'C-N-Ca', 122.6, 120.469, 5.0, 1.5),
                        ('PTRANS', 'C-N-CD', None, None, 4.1, 1.5), ('TRANS', 'Ca-C-N', 116.2, 115.917, 2.0, 1.5),
                        ('TRANS', 'O-C-N', 123.0, 123.469, None, None), ('TRANS', 'C-N (Å)', 1.329, 1.337, None, None),
                        ('TRANS', 'C-N-H', 124.3, 119.176, None, None), ('PTRANS and TRANS', 'Ca-C-O (new DEL-OXT override)', None, 120.614, None, 1.5)],
                       columns=['link', 'term', 'target_before', 'target_after', 'sigma_before', 'sigma_after']).assign(
              weight_ratio=lambda t: (t.sigma_before / t.sigma_after) ** 2))
    block('Figure 2', 'D', 'Prediction error for seven predictors, 4YCA 18 before-Pro junctions (°; post hoc). Observed mean response Ca-C-N/Ca-C-O/O-C-N +1.857/+0.285/-2.145',
          'evidence ledger N17 (run pbm_ptrans_4yca.Fg6ql8)',
          pd.DataFrame([('site-specific full matrices', 0.004, 0.071), ('same-structure mean matrix', 0.050, 0.070), ('scalar compensated projector', 0.057, 0.078),
                        ('fixed-row planar', 0.122, 0.125), ('targets copied', 0.216, 0.222), ('19-structure mean matrix', 0.230, 0.247), ('site diagonal', 0.528, 0.528)],
                       columns=['predictor', 'mean_vector_error', 'per_site_MAE']))
    if a.ptrans_sites and Path(a.ptrans_sites).exists():
        jr = pd.read_csv(a.ptrans_sites, sep='\t')
        jr = jr[(jr.protocol == 'one_cycle') & (jr.before_pro == 1) & (jr.edited == 1)]
        out = pd.DataFrame({'carbonyl_id': jr.carbonyl_id, 'next_N_id': jr.next_N_id,
                            'observed_Ca-C-N': jr.signed_mACN_deg, 'observed_Ca-C-O': jr.signed_mACO_deg, 'observed_O-C-N': jr.signed_mOCN_deg, 'observed_sum': jr.signed_sum_deg,
                            'targets_copied_Ca-C-N': 1.80, 'targets_copied_Ca-C-O': 0.0, 'targets_copied_O-C-N': -2.45})
        m = out[['observed_Ca-C-N', 'observed_Ca-C-O', 'observed_O-C-N']].mean()
        block('Figure 2', 'B-C', '4YCA, %d before-Pro junctions, PTRANS-direction edit, one cycle: observed response per junction ((plus-minus)/2, °) and the target-copying prediction (C). '
              'Observed mean %+.3f/%+.3f/%+.3f. Matrix predictions per junction are summarised in panel D.' % ((len(out),) + tuple(m)),
              'pbm_ptrans_4yca.Fg6ql8/analysis/junction_readouts.tsv (one_cycle, before_pro = 1, edited = 1)', out)
    else: MISSING.append('Figure 2B-C: per-site 4YCA PTRANS responses (run pbm_ptrans_4yca.Fg6ql8; --ptrans_sites)')
cc = json.loads((CC / 'ptrans_checks/CLOSING_CHECKS.json').read_text())['results']
TERMS = [('angle_CaCN', 'Ca-C-N'), ('angle_CA_C_O', 'Ca-C-O'), ('angle_O_C_N_next', 'O-C-N')]
def con(o, tm, k):
    c = cc[o][tm]['contrasts'][k]; lo, hi = c['joint_reference_interval95'] or (np.nan, np.nan); return c['estimate'], lo, hi
rows = []
for (tm, nm), doc, ctl in zip(TERMS, (1.798, 0.0, -2.453), (1.857, 0.285, -2.145)):
    r = {'angle': nm, 'documented_target_contrast': doc, 'controlled_4YCA': ctl}
    for k, lab in (('new_minus_old|all', 'REFMAC_5.8.0222-0267'), ('late_minus_old|all', 'REFMAC_>=5.8.0352')):
        e, lo, hi = con('before_pro', tm, k); r.update({f'{lab}_estimate': e, f'{lab}_low95': lo, f'{lab}_high95': hi})
    rows.append(r)
block('Figure 2', 'E', 'Change in before-Pro minus ordinary contrast (°), relative to REFMAC ≤5.8.0189', 'analysis/archive/closing_checks/ptrans_checks/CLOSING_CHECKS.json; controlled values ledger N17', pd.DataFrame(rows))
rows = []
for tm, nm in TERMS:
    for b in BANDLAB:
        e, lo, hi = con('before_pro', tm, f'new_minus_old|{b}'); rows.append({'angle': nm, 'resolution_band': BANDLAB[b], 'estimate': e, 'low95': lo, 'high95': hi})
block('Figure 2', 'F', 'New minus old contrast by resolution band (°; exploratory)', 'CLOSING_CHECKS.json', pd.DataFrame(rows))
rows = []
for o, ol in (('before_pro', 'before-Pro'), ('before_gly_placebo', 'before-Gly (negative control)')):
    for tm, nm in TERMS + [('bond_C_N_next', 'C-N (Å)')]:
        e, lo, hi = con(o, tm, 'new_minus_old|all'); rows.append({'junctions': ol, 'term': nm, 'estimate': e, 'low95': lo, 'high95': hi})
block('Figure 2', 'G', 'New minus old contrast, before-Pro vs before-Gly junctions', 'CLOSING_CHECKS.json', pd.DataFrame(rows))
block('Figure 2', 'H', 'Sum of the three carbonyl-angle changes (°)', 'LINK_ANGLE_DIFF.tsv; controlled 4YCA mean; ledger N8',
      pd.DataFrame({'source': ['documented target contrast', 'controlled refinement (4YCA)', 'REFMAC 5.8.0222-0267', 'REFMAC >=5.8.0352'], 'angle_sum_change': [1.798 - 2.453, 1.857 + 0.285 - 2.145, 0.003, 0.001]}))

# ---------------- Figure 3: archive fingerprints ----------------
d = pd.read_csv(CC / 'returned_status/pbm_rdd_did_blank_v1/structure_scores.tsv', sep='\t', dtype={'pdb_id': str, 'refmac_version': str})
d['year'] = pd.to_datetime(d.dep_date, errors='coerce').dt.year
f2 = json.loads(F2V.read_text()); s3 = 'analysis/archive/closing_checks/returned_status/pbm_rdd_did_blank_v1/structure_scores.tsv'
ph = d[(d.family == 'PHENIX') & d.phenix_build.notna() & d.b_composite.notna()].copy()
ph['bin'] = np.floor((ph.phenix_build - 2155) / 200).astype(int); rows = []
for bn, g in ph.groupby('bin'):
    if len(g) < 10: continue
    m, lo, hi = boot_mean(g.b_composite); rows.append({'build_bin_centre': 2155 + bn * 200 + 100, 'n_structures': len(g), 'mean_b': m, 'low95': lo, 'high95': hi})
block('Figure 3', 'A', 'PHENIX deposits by build: mean alignment b with CDL (200-build bins; bootstrap 95%)', s3, pd.DataFrame(rows))
w = ph[(ph.phenix_build - 2155).abs() <= 700].copy(); w['bin50'] = np.floor((w.phenix_build - 2155) / 50) * 50 + 2155 + 25
bm = w.groupby('bin50').b_composite.agg(['mean', 'count']).reset_index(); bm = bm[bm['count'] >= 5]
block('Figure 3', 'B', 'Builds within ±700 of 2155: 50-build bin means (points; jump in panel C, bandwidth 700)', s3, bm.rename(columns={'bin50': 'build_bin_centre', 'mean': 'mean_b', 'count': 'n_structures'}))
block('Figure 3', 'B (per structure)', 'Per-structure b for PHENIX deposits within ±700 builds (local linear fits use these)', s3, w[['pdb_id', 'phenix_build', 'b_composite']])
block('Figure 3', 'C', 'Jump at build 2155 by bandwidth (sequence-group bootstrap 95%)', 'manuscript/figures_natcommun/FIGURE2_VALUES.json A', pd.DataFrame(f2['A']['records']))
sc = pd.read_csv(CC / 'returned_status/pbm_rdd_scramble_results_v1/scramble_estimates.tsv', sep='\t')
block('Figure 3', 'C (scrambled)', 'Jump at bandwidth 700 for 20 class-preserving scrambled CDL tables', 'analysis/archive/closing_checks/returned_status/pbm_rdd_scramble_results_v1/scramble_estimates.tsv', sc)
block('Figure 3', 'D', 'Event study, PHENIX minus REFMAC relative to 2014 (pointwise 95%%); joint pre-lead p = %.2f' % f2['B']['joint_prelead_p'], 'FIGURE2_VALUES.json B', pd.DataFrame(f2['B']['records']))
block('Figure 3', 'E', 'Jump by angle at bandwidth 700 (structure bootstrap 95%)', 'SI Table S2a',
      pd.DataFrame([('Ca-C-O', 0.367, 0.263, 0.489), ('Ca-C-N', 0.304, 0.202, 0.418), ('C-N-Ca', 0.286, 0.180, 0.424), ('composite', 0.273, 0.187, 0.373), ('tau', 0.136, 0.067, 0.211)], columns=['angle', 'jump', 'low95', 'high95']))
yy = d[d.family.isin(['PHENIX', 'REFMAC']) & d.year.between(2008, 2024)]
ym = yy.groupby(['family', 'year']).b_composite.agg(['mean', 'count']).reset_index(); ym = ym[ym['count'] >= 20]
block('Figure 3', 'F', 'Yearly mean b by program (years with ≥20 structures)', s3, ym.rename(columns={'mean': 'mean_b', 'count': 'n_structures'}))
def vkey(v):
    n = [int(x) for x in re.findall(r'\d+', str(v))][:3]; return tuple(n + [0] * (3 - len(n))) if n else None
rf = d[d.family == 'REFMAC'].copy(); rf['vk'] = rf.refmac_version.map(vkey); rf = rf[rf.vk.notna()]
grp = {'<=5.8.0189': rf[rf.vk.map(lambda k: k <= (5, 8, 189))], '5.8.0222-0267': rf[rf.vk.map(lambda k: (5, 8, 222) <= k <= (5, 8, 267))], '>=5.8.0352': rf[rf.vk.map(lambda k: k >= (5, 8, 352))]}
rows = []
for term, nm in (('b_tau_deg', 'tau'), ('b_angle_CaCN', 'Ca-C-N'), ('b_angle_CA_C_O', 'Ca-C-O')):
    for gname, g in grp.items():
        m, lo, hi = boot_mean(g[term].dropna()); rows.append({'angle': nm, 'REFMAC_version_group': gname, 'n_structures': int(g[term].notna().sum()), 'mean_b': m, 'low95': lo, 'high95': hi})
block('Figure 3', 'G', 'REFMAC deposits by version group: alignment b per angle (bootstrap 95%)', s3, pd.DataFrame(rows))
oc = pd.read_csv(CC / 'old_corrected/old_vs_corrected_rdd.tsv', sep='\t'); oc = oc[oc.contrast.str.contains('resolution_covariate=True')]
block('Figure 3', 'H', 'Jump estimates, original vs corrected (blank-altloc) extraction', 'analysis/archive/closing_checks/old_corrected/old_vs_corrected_rdd.tsv', oc)

# ---------------- Figure 4: three rules ----------------
e1 = json.loads((RI / 'analysis/clean_benchmark/e1_clean/results/signal_vs_noise_summary.json').read_text())
TT = [('angle_CaCN', 'Ca-C-N'), ('angle_CA_C_O', 'Ca-C-O'), ('angle_CNCa', 'C-N-Ca'), ('tau_deg', 'tau')]
G4 = [('program=PHENIX_pre_default', 'PHENIX pre-CDL'), ('program=PHENIX_post_default', 'PHENIX post-CDL'), ('res_tier=<=1.0', '≤1.0 Å (all programs)')]
block('Figure 4', 'A', 'Amplitude of learned surfaces relative to REFMAC-trained surfaces (no intervals)', 'analysis/clean_benchmark/e1_clean/results/signal_vs_noise_summary.json',
      pd.DataFrame([{'training_group': gl, **{nm: e1[t]['group_surfaces'][gk]['slope_vs_REFMAC'] for t, nm in TT}} for gk, gl in G4]))
block('Figure 4', 'B', 'Shift between learned MechLib surfaces (°; mean and 95th percentile)', 'results/training_mix/SURFACE_SHIFT.tsv', pd.read_csv(RI / 'results/training_mix/SURFACE_SHIFT.tsv', sep='\t'))
tm = json.loads((RI / 'results/training_mix/CONTRASTS.json').read_text()); rows = []
for k, nm in (('PHENIX_only_vs_natural', 'PHENIX-only fit'), ('REFMAC_only_vs_natural', 'REFMAC-only fit'), ('Delta_bal', 'balanced 50/50')):
    for s_ in ('PHENIX_post', 'REFMAC'):
        for t in ('ACN', 'OCN'):
            r = tm[f'{k}|{s_}'][t]; rows.append({'fit': nm, 'scored_on': s_, 'angle': {'ACN': 'Ca-C-N', 'OCN': 'O-C-N'}[t], 'MAE_minus_natural': r['estimate'], 'low95': r['ci95'][0], 'high95': r['ci95'][1]})
block('Figure 4', 'C', 'Held-out MAE minus the natural-mix fit (°)', 'results/training_mix/CONTRASTS.json', pd.DataFrame(rows))
ham = pd.read_csv(RI / 'results/home_advantage/STRATUM_MAE.tsv', sep='\t')
block('Figure 4', 'D', 'MAE of CDL and the 2018 CCP4 targets on each library\'s home deposits (°, group-weighted); DiD from CONTRASTS.json', 'results/home_advantage/STRATUM_MAE.tsv',
      ham[ham.predictor.isin(['CDL', 'CCP4new']) & ham.stratum.isin(['PHENIX_post', 'REFMAC_new']) & ham.term.isin(['ACN', 'OCN'])])
ha = json.loads((RI / 'results/home_advantage/CONTRASTS.json').read_text())
block('Figure 4', 'D (contrasts)', 'Home-advantage difference-in-differences, all contrasts as returned', 'results/home_advantage/CONTRASTS.json',
      pd.DataFrame([{'contrast': k, 'library_P': c.get('P'), 'library_Q': c.get('Q'), 'home': c.get('home'), 'away': c.get('away'), 'term': t,
                     'estimate': v.get('estimate'), 'low95': (v.get('ci95') or [None, None])[0], 'high95': (v.get('ci95') or [None, None])[1],
                     'p_holm': v.get('p_holm'), 'role': v.get('role'), 'verdict': v.get('verdict')}
                    for k, c in ha.items() if isinstance(c, dict) and 'terms' in c for t, v in c['terms'].items() if isinstance(v, dict)]))
ch = json.loads((RI / 'results/chi1/CONTRASTS.json').read_text()); rows = []
for t, nm in (('NCB', 'N-Ca-Cb'), ('CCB', 'C-Ca-Cb'), ('TAU', 'tau')):
    for s_ in ('REFMAC', 'PHENIX_post'):
        r = ch[f'Delta_chi|{s_}'][t]; rows.append({'angle': nm, 'scored_on': s_, 'MAE_with_chi1_minus_without': r['estimate'], 'low95': r['ci95'][0], 'high95': r['ci95'][1]})
block('Figure 4', 'E', 'Effect of chi1 conditioning (°)', 'results/chi1/CONTRASTS.json', pd.DataFrame(rows))
sw = pd.read_csv(RI / 'results/swap/STRUCTURE_RESULTS.tsv', sep='\t'); summ = json.loads((RI / 'results/swap/SUMMARY.json').read_text())['primary']
block('Figure 4', 'F', 'Registered swap forecast: error per structure, targets copied vs measured response (°); primary: copy − response %+.3f (%.3f to %.3f), %s/19'
      % (summ['mean_D_copy_minus_site_matrix'], summ['ci95'][0], summ['ci95'][1], summ['structures_matrix_better']), 'results/swap/STRUCTURE_RESULTS.tsv, SUMMARY.json', sw)
qm = json.loads((RI / 'results/qm_rescore/QM_RESCORE.json').read_text()); T = qm['primary_reported_mechlib']['terms']
block('Figure 4', 'G', 'Vacuum QM referee: MAE ratio MechLib / fixed AMBER per term', 'results/qm_rescore/QM_RESCORE.json',
      pd.DataFrame([{'term': t, 'mechlib_mae': T[t]['model_mae'], 'amber_mae': T[t]['amber_mae'], 'ratio': T[t]['model_mae'] / T[t]['amber_mae'], 'holm_significant_worse': T[t]['holm_significant_worse']} for t in T]))
block('Figure 4', 'H', 'Registered QM rule, three library versions: mean weighted error AMBER minus MechLib (residue-clustered 95%)', 'results/qm_rescore/QM_RESCORE.json',
      pd.DataFrame([{'version': k, 'mean_delta': qm[k]['mean_delta'], 'low95': qm[k]['cluster_ci95'][0], 'high95': qm[k]['cluster_ci95'][1], 'positive_residues_of_20': qm[k]['positive_residues'], 'status': qm[k]['status']}
                    for k in ('reference_earlier_q6_library', 'secondary_plain_v2', 'primary_reported_mechlib')]))

# ---------------- Figure 5: de-imprint and atomic-resolution referee ----------------
dp = pd.read_csv(RI / 'results/deimprint/DEIMPRINTED_PATTERN.tsv', sep='\t')
block('Figure 5', 'A, D', 'Per-cell patterns (centred within groups; °): CDL (C), REFMAC and PHENIX post-default deposits (P_*), de-imprinted from each (D_*); panel A plots Ca-C-N (term ACN)',
      'results/deimprint/DEIMPRINTED_PATTERN.tsv', dp)
pa = json.loads((RI / 'results/deimprint/PARAMETERS.json').read_text()); bd = json.loads((RI / 'results/deimprint/BANDS.json').read_text())['bands']; rows = []
for t, nm in (('ACN', 'Ca-C-N'), ('OCN', 'O-C-N'), ('ACO', 'Ca-C-O')):
    p = pa[t]; rows.append({'angle': nm, 'stratum': 'all (cross-fitted)', 'T_PHENIX': p['T_P'], 'T_PHENIX_low95': p['T_P_ci95'][0], 'T_PHENIX_high95': p['T_P_ci95'][1],
                            'T_REFMAC': p['T_R'], 'T_REFMAC_low95': p['T_R_ci95'][0], 'T_REFMAC_high95': p['T_R_ci95'][1], 'T_one_fixed_weight_cycle': p['T_controlled_mix']})
    for b, bl in (('le1.5', '≤1.5 Å'), ('gt1.5_le2.0', '1.5–2.0 Å')):
        if bd[t][b]: rows.append({'angle': nm, 'stratum': bl, 'T_PHENIX': bd[t][b]['T_P'], 'T_REFMAC': bd[t][b]['T_R']})
block('Figure 5', 'B', 'Effective transmission of each program\'s library into its deposits (1,000 sequence-component bootstrap draws)', 'results/deimprint/PARAMETERS.json, BANDS.json', pd.DataFrame(rows))
pt = json.loads((RI / 'results/deimprint/PRIMARY_TEST.json').read_text()); rows = []
for t, nm in (('ACN', 'Ca-C-N'), ('OCN', 'O-C-N'), ('ACO', 'Ca-C-O')):
    r = pt[t]; rows.append({'angle': nm, 'E_scaled_copy': r['E_scaled'], 'E_transmission_model': r['E_model'], 'gain': r['gain'], 'gain_low95': r['gain_ci95'][0], 'gain_high95': r['gain_ci95'][1], 'p_holm': r['p_holm'],
                            **{f'E_scrambled_{i + 1}': v for i, v in enumerate(r['E_model_scrambled'])}})
block('Figure 5', 'C', 'Registered out-of-sample test: noise-corrected error (scaled copy, transmission model, 20 scrambled-CDL refits)', 'results/deimprint/PRIMARY_TEST.json', pd.DataFrame(rows))
R = json.loads((RI / 'results/referees/ATOMIC_REFEREE_RESULT.json').read_text()); Cm = json.loads((RI / 'results/referees/ATOMIC_REFEREE_COMPLETENESS.json').read_text())
strata = [('flat libraries (primary)', R['primary_flat']), ('held out by sequence (21)', R['sensitivity_held_out_only']), ('other programs (27)', Cm['other']['result']), ('PHENIX post-default (60; secondary)', R['secondary']['PHENIX_post'])]
rows = []
for sname, s in strata:
    for t, nm in (('ACN', 'Ca-C-N'), ('OCN', 'O-C-N'), ('ACO', 'Ca-C-O')):
        A = s[t]['A_flat_on_CDL']; rows.append({'stratum': sname, 'angle': nm, 'amplitude_CDL_units': A['slope'], 'low95': A['ci95'][0], 'high95': A['ci95'][1], 'sequence_groups': A.get('groups'), 'junctions': A.get('junctions'),
                                                 'v2_amplitude': R['primary_flat'][t]['library_amplitude_on_CDL']['v2'], 'v3_amplitude': R['primary_flat'][t]['library_amplitude_on_CDL']['v3']})
block('Figure 5', 'E, F', 'Atomic-resolution referee: amplitude of the φ/ψ pattern (CDL = 1) by stratum (10,000 sequence-group draws), with v2 and v3 amplitudes', 'results/referees/ATOMIC_REFEREE_RESULT.json, ATOMIC_REFEREE_COMPLETENESS.json', pd.DataFrame(rows))

# ---------------- write ----------------
with pd.ExcelWriter(a.out, engine='openpyxl') as xw:
    idx = [{'figure': f, 'panel': p, 'what is plotted': w, 'source (repository path or package)': s, 'rows': len(df)} for f, bl in SHEETS.items() for p, w, s, df in bl]
    readme = pd.DataFrame(idx)
    head = pd.DataFrame({'Source Data': ['Chen & Lu, "The restraint imprint: how crystallographic refinement shapes deposited protein geometry"',
                                         'Repository: github.com/wei09128/protein-backbone-mechanics, release v1.0-natcommun (restraint_imprint/)',
                                         'Figure 1A is a schematic. ' + ('; '.join(MISSING) if MISSING else 'All data panels included.')]})
    head.to_excel(xw, sheet_name='README', index=False); readme.to_excel(xw, sheet_name='README', index=False, startrow=5)
    for f, bl in SHEETS.items():
        r = 0
        for p, w, s, df in bl:
            pd.DataFrame({f'{f}{p}': [w, f'source: {s}']}).to_excel(xw, sheet_name=f, index=False, startrow=r)
            df.to_excel(xw, sheet_name=f, index=False, startrow=r + 4); r += len(df) + 7
print('panels:', sum(len(b) for b in SHEETS.values()), '| missing:', MISSING or 'none')
