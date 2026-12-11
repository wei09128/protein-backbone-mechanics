"""Builds the new SI tables (S5-S9) for the revision from bundle results; prints markdown and writes CSVs to paper/si/."""
import pathlib, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
T = pathlib.Path(__file__).resolve().parent.parent; R = T / "results"; O = T / "paper/si"; O.mkdir(parents=True, exist_ok=True)
md = []
f = lambda x, n=3: f"{x:+.{n}f}"
# S5 Fourier coefficients
fc = pd.read_csv(R / "Table_S_Fourier_coefficients.csv"); fc.to_csv(O / "Table_S5_Fourier_coefficients.csv", index=False)
md.append(f"Table S5 (file Table_S5_Fourier_coefficients.csv): {len(fc)} rows; " + ", ".join(f"{m}: {n} terms" for m, n in fc.groupby('model').size().items()))
# S3 figure numbers (k-scan)
ks = pd.read_csv(R / "kscan_summary.csv")
md.append(f"Fig. S3 (k-scan): max |Δτ| vs stiff minimum at the reached torsions = {ks.max_abs_dtau_vs_stiff_at_achieved.max():.4f}° over {ks.k.nunique()} force constants x {ks.env.nunique()} environments x {ks.region.nunique()} regions; max torsion offset at k = 100: {ks[ks.k==100].max_abs_torsion_offset.max():.1f}°")
# S6 contacts
b = pd.read_csv(R / "r21_bins_with_local.csv")
rows = []
def rho(x, y, lab, what):
    m = x.notna() & y.notna(); r, p = spearmanr(x[m], y[m]); rows.append(dict(relation=lab, measure=what, rho=round(r, 2), p=f"{p:.1g}", n=int(m.sum())))
for col, name in (("local_min_dist", "closest of 15 pairs"), ("dist_O_im1__N_ip1", "O(i−1)···N(i+1)")):
    rho(b.mean_tau, b[col], "protein τ (bin mean) vs contact distance", name)
    rho(b.tau, b[col], "peptide τ vs contact distance", name)
    rho(b.gain, b[col], "held-out gain vs contact distance", name)
rho(b.gain, b.log_density, "held-out gain vs log training density", "—")
rho(b.gain, b.grad, "held-out gain vs τ-map steepness", "—")
sc = pd.read_csv(R / "steric_coupling_centres.csv")
for col, name in (("Cd_closest", "closest of 15 pairs"), ("Cd_O_N", "O(i−1)···N(i+1)")):
    rho(sc.C_model, sc[col], "peptide contrast vs contact-distance contrast", name)
    rho(sc.C_protein, sc[col], "protein contrast vs contact-distance contrast", name)
    rho(sc.C_protein[sc.sig], sc[col][sc.sig], "protein contrast (|C| > 2 SE) vs contact-distance contrast", name)
S6 = pd.DataFrame(rows); S6.to_csv(O / "Table_S6_contacts.csv", index=False)
md.append("Table S6. Local contacts, τ, held-out gain and contrasts (Spearman).\n\n" + S6.to_markdown(index=False))
# S7 matched residuals, 10 models
MIN = [("ff14sb_vac", "ff14SB", "vacuum"), ("ff14sb_gbn2", "ff14SB", "GBn2"), ("ff14sb_obc2", "ff14SB", "OBC2"),
       ("ff19sb_vac", "ff19SB", "vacuum"), ("ff19sb_gbn2", "ff19SB", "GBn2"), ("c36m_vac", "CHARMM36", "vacuum")]
MD = [("ff14sb_vac", "ff14SB", "vacuum"), ("ff14sb_gbn2", "ff14SB", "GBn2"), ("ff14sb_tip3p", "ff14SB", "TIP3P"), ("ff19sb_opc_repl", "ff19SB", "OPC")]
rows = []
for key, ffn, env in MIN:
    d = pd.read_csv(R / f"matched_{key}_summary.csv"); d = d[d.stratum == "All (+/-5)"]
    for r in d.itertuples(): rows.append(dict(evaluation="minimized", force_field=ffn, environment=env, region=r.region, model_contrast=round(r.model_contrast, 4), residual=round(r.residual, 4), lo=round(r.lo, 4), hi=round(r.hi, 4)))
for key, ffn, env in MD:
    d = pd.read_csv(R / "umbrella" / key / f"matched_md_{key}_summary.csv"); d = d[d.stratum == "All (+/-5)"]
    for r in d.itertuples(): rows.append(dict(evaluation="300 K umbrella MD", force_field=ffn, environment=env, region=r.region, model_contrast=round(r.model_contrast, 4), residual=round(r.residual, 4), lo=round(r.lo, 4), hi=round(r.hi, 4)))
S7 = pd.DataFrame(rows); S7.insert(5, "model_C_over_D2_deg_per_rad2", (S7.model_contrast / np.radians(10) ** 2).round(2)); S7.to_csv(O / "Table_S7_matched_models.csv", index=False)
prot = pd.read_csv(R / "matched_ff14sb_vac_summary.csv"); prot = prot[prot.stratum == "All (+/-5)"].set_index("region").protein
md.append("Table S7. Matched contrasts for ten models (protein alanine contrast: " + ", ".join(f"{k} {v:+.4f}° = {v/np.radians(10)**2:+.2f} deg rad⁻²" for k, v in prot.items()) + "). C/Δ² gives the mixed-derivative estimate. Intervals recomputed with one bootstrap for all models; archived primary intervals for ff14SB vacuum are in Fig. 5 and Table S2.\n\n" + S7.to_markdown(index=False))
# S8 umbrella convergence
rows = []
for key, lab in (("ff14sb_vac", "ff14SB vacuum"), ("ff14sb_gbn2", "ff14SB GBn2"), ("ff14sb_tip3p", "ff14SB TIP3P"), ("ff19sb_opc", "ff19SB OPC, original"), ("ff19sb_opc_repl", "ff19SB OPC, fresh-start replaced (primary)")):
    s = pd.read_csv(R / "umbrella" / key / "summary.csv"); v = pd.read_csv(R / "umbrella" / key / "sensitivity.csv")
    for r in s.itertuples():
        vv = v[v.region == r.region].C
        rows.append(dict(model=lab, region=r.region, C=f"{r.C:+.4f} ± {r.se:.4f}", fit_range=f"{vv.min():+.3f} to {vv.max():+.3f}", G1="pass" if r.G1 else "fail",
                         halves=f"{r.C_first:+.4f} / {r.C_second:+.4f}", G2="pass" if r.G2 else "fail", max_abs_z=round(r.G3_max_absz, 2), mean_z2=round(r.G3_mean_z2, 2), G3="pass" if r.G3 else "fail"))
S8 = pd.DataFrame(rows); S8.to_csv(O / "Table_S8_umbrella_convergence.csv", index=False)
md.append("Table S8. Umbrella-sampling corner contrasts and convergence checks.\n\n" + S8.to_markdown(index=False))
# S9 structure classes
rows = []
for key, lab in (("em", "Cryo-EM ≤ 2.5 Å"), ("nmr", "NMR, model 1"), ("afdb_plddt90", "AlphaFold DB, pLDDT > 90"),
                 ("em30", "Cryo-EM ≤ 3.0 Å (sensitivity)"), ("nmrall", "NMR, all models (sensitivity)"), ("afdb_plddt70", "AlphaFold DB, pLDDT > 70 (sensitivity)")):
    d = pd.read_csv(R / f"r22_{key}_summary.csv")
    for r in d.itertuples():
        rows.append(dict(cohort=lab, gain=f"{r.gain:+.3f} [{r.gain_lo:+.3f}, {r.gain_hi:+.3f}]", region=r.region, corners_residues_units=r.corners_res_units,
                         cohort_contrast=round(r.cohort_contrast, 4), model_contrast=round(r.model_contrast, 4), residual=f"{r.residual:+.4f} [{r.lo:+.4f}, {r.hi:+.4f}]"))
S9 = pd.DataFrame(rows); S9.to_csv(O / "Table_S9_structure_classes.csv", index=False)
md.append("Table S9. Frozen-model gain and matched alanine contrasts in other structure classes.\n\n" + S9.to_markdown(index=False))
(O / "SI_new_tables.md").write_text("\n\n".join(md), encoding="utf-8"); print("\n\n".join(md))
