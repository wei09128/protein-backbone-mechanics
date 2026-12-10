#!/usr/bin/env python3
"""
pbm_signal_vs_noise.py (v1.0.0, 2026-11-06) -- which parts of conformation-dependent backbone geometry are
local physics, refinement imprint, coordinate noise, or neighbor/environment effects?

For each of the 11 MechLib terms, nested ridge models are fit on a PDB-level training split and scored on
held-out PDB entries (equal-PDB MSE, as in Paper III):
  M0 residue class only
  M1 + own phi/psi        (joint Fourier, K=4, per residue class)       -> conformation signal
  M2 + i-1 and i+1 phi/psi (Fourier, K=3) and neighbor classes          -> nearest-neighbor signal
  M3 + i-2 and i+2 phi/psi (Fourier, K=2)                               -> second-neighbor signal
Fingerprints, all on held-out structures:
  * each gain (M1-M0, M2-M1, M3-M2) separately within resolution tiers (<=1.0, 1.0-1.5, 1.5-2.0 A) and
    refinement groups (REFMAC, PHENIX pre-default, PHENIX post-default [1.10-2155], other)
  * group surfaces: the conformation model (M1-M0) trained separately in each refinement group and resolution
    tier, compared on one common residue set (slope and correlation vs the REFMAC-trained surface).
    Physics: slope ~1, high correlation everywhere. Imprint: post-default PHENIX deviates. Noise: lowers held-out
    gain at worse resolution but leaves the surface (slope ~1).
  * cross-group transfer: M1 trained on REFMAC-only vs PHENIX-post-only training entries, each scored on
    both groups' held-out entries (imprint -> asymmetry)
Exploratory analysis; nothing here is prespecified. Seeded and deterministic.

Run from /mnt/c/Wei/PBM (env with numpy, pandas):
  python pbm_signal_vs_noise.py --out signal_vs_noise_v1
"""
import argparse, json, sys, time
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path("/mnt/c/Wei/PBM")
sys.path.insert(0, str(ROOT))
from cdl_gap_decomposition import program_from_pdb, classify_program  # noqa: E402  (same classifier as Table S5)

TERMS = ["tau_deg", "angle_N_CA_CB", "angle_C_CA_CB", "angle_CaCN", "angle_CNCa", "angle_CA_C_O",
         "bond_N_CA", "bond_CA_C", "bond_C_O", "bond_C_N_next", "bond_CA_CB"]
CLASS = lambda r: np.select([r == "GLY", r == "PRO", r.isin(["ILE", "VAL"])], ["Gly", "Pro", "IleVal"], "Other")
SEED = 20261106


def fourier(a_deg, K):
    a = np.radians(a_deg)[:, None] * np.arange(1, K + 1)[None, :]
    return np.hstack([np.cos(a), np.sin(a)])


def joint_fourier(phi, psi, K):
    F, P = fourier(phi, K), fourier(psi, K)
    return np.hstack([F, P, (F[:, :, None] * P[:, None, :]).reshape(len(phi), -1)])


def design(df, level):
    blocks = [joint_fourier(df.phi_deg.values, df.psi_deg.values, 4)] if level >= 1 else []
    if level >= 2:
        for s in ("m1", "p1"):
            blocks += [fourier(df[f"phi_{s}"].values, 3), fourier(df[f"psi_{s}"].values, 3)]
            for c in ("Gly", "Pro", "IleVal"):
                blocks.append((df[f"cls_{s}"].values == c).astype(float)[:, None])
    if level >= 3:
        for s in ("m2", "p2"):
            blocks += [fourier(df[f"phi_{s}"].values, 2), fourier(df[f"psi_{s}"].values, 2)]
    return np.hstack(blocks) if blocks else np.zeros((len(df), 0))


def fit_predict(train, test, term, level, lam=10.0):
    """Per residue class: intercept + ridge on the level's features."""
    pred = np.full(len(test), np.nan)
    for c in ("Gly", "Pro", "IleVal", "Other"):
        tr = train[train.cls == c]; te_m = (test.cls == c).values
        if len(tr) < 200 or te_m.sum() == 0:
            continue
        y = tr[term].values; mu = y.mean()
        Xtr = design(tr, level)
        if Xtr.shape[1] == 0:
            pred[te_m] = mu; continue
        xm = Xtr.mean(0); Xc = Xtr - xm
        w = np.linalg.solve(Xc.T @ Xc + lam * len(tr) * 1e-3 * np.eye(Xc.shape[1]), Xc.T @ (y - mu))
        pred[te_m] = mu + (design(test[te_m], level) - xm) @ w
    return pred


def eq_pdb_mse(df, pred, term):
    e = (df[term].values - pred) ** 2
    s = pd.Series(e, index=df.pdb_id.values)
    return float(s.groupby(level=0).mean().mean())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--atlas", default=str(ROOT / "chain_audit_features_pisces_consistent.csv"))
    ap.add_argument("--pdb-dir", default=str(ROOT / "pdb_cache"))
    ap.add_argument("--resolutions", default=str(ROOT / "resolutions.csv"))
    ap.add_argument("--train-sample", type=int, default=300000)
    ap.add_argument("--out", default="signal_vs_noise_v1")
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(exist_ok=True); t0 = time.time()
    cols = ["pdb_id", "chain", "res_idx", "res_name", "phi_deg", "psi_deg", "bfactor_ca"] + TERMS
    df = pd.read_csv(a.atlas, usecols=cols, dtype={"pdb_id": str}, low_memory=False)
    df = df.sort_values(["pdb_id", "chain", "res_idx"]).reset_index(drop=True)
    df["cls"] = CLASS(df.res_name)
    g = df.groupby(["pdb_id", "chain"])
    for s, k in (("m1", 1), ("p1", -1), ("m2", 2), ("p2", -2)):
        ok = (g.res_idx.shift(k) == df.res_idx - k)
        for col in ("phi_deg", "psi_deg"):
            df[f"{col.split('_')[0]}_{s}"] = g[col].shift(k).where(ok)
        df[f"cls_{s}"] = pd.Series(CLASS(g.res_name.shift(k).fillna("UNK")), index=df.index).where(ok)
    need = [f"{p}_{s}" for p in ("phi", "psi") for s in ("m1", "p1", "m2", "p2")]
    df = df.dropna(subset=["phi_deg", "psi_deg"] + need).copy()
    print(f"rows with full i-2..i+2 context: {len(df):,} in {df.pdb_id.nunique():,} entries ({time.time()-t0:.0f}s)")

    # metadata: resolution tier and refinement group (same classifier as Table S5)
    res = pd.read_csv(a.resolutions, dtype={"pdb_id": str}).set_index("pdb_id")["resolution"]
    ids = df.pdb_id.unique(); prog = {}
    for pid in ids:
        p = Path(a.pdb_dir) / f"{pid.lower()}.pdb"
        prog[pid] = classify_program(program_from_pdb(p)) if p.exists() else "UNKNOWN"
    grp = {"REFMAC": "REFMAC", "PHENIX_preCDL": "PHENIX_pre_default", "PHENIX_CDLdefault": "PHENIX_post_default"}
    meta = pd.DataFrame({"pdb_id": ids})
    meta["program"] = meta.pdb_id.map(prog).map(lambda v: grp.get(v, "other"))
    meta["resolution"] = meta.pdb_id.map(res)
    meta["res_tier"] = pd.cut(meta.resolution, [0, 1.0, 1.5, 2.1], labels=["<=1.0", "1.0-1.5", "1.5-2.0"])
    rng = np.random.default_rng(SEED); perm = rng.permutation(len(meta))
    meta["split"] = np.where(perm < 0.6 * len(meta), "train", np.where(perm < 0.8 * len(meta), "val", "test"))
    meta.to_csv(out / "entry_metadata.csv", index=False)
    df = df.merge(meta, on="pdb_id")
    print("entries by refinement group:", meta.program.value_counts().to_dict())
    print("entries by resolution tier:", meta.res_tier.value_counts().to_dict())

    train_all = df[df.split == "train"]; test = df[df.split == "test"]
    results = {}
    for term in TERMS:
        tr = train_all.dropna(subset=[term]); te = test.dropna(subset=[term]).copy()
        tr = tr.sample(min(a.train_sample, len(tr)), random_state=SEED)
        preds = {lv: fit_predict(tr, te, term, lv) for lv in range(4)}
        ok = np.all([np.isfinite(p) for p in preds.values()], axis=0); te = te[ok]
        preds = {k: v[ok] for k, v in preds.items()}
        overall = {f"M{lv}": eq_pdb_mse(te, preds[lv], term) for lv in range(4)}
        r = {"overall_mse": overall,
             "gain_conformation_pct": 100 * (overall["M0"] - overall["M1"]) / overall["M0"],
             "gain_neighbors_pct": 100 * (overall["M1"] - overall["M2"]) / overall["M0"],
             "gain_second_neighbors_pct": 100 * (overall["M2"] - overall["M3"]) / overall["M0"],
             "strata": {}}
        for col in ("res_tier", "program"):
            for s, sub in te.groupby(col, observed=True):
                m = (te[col] == s).values
                if sub.pdb_id.nunique() < 20:
                    continue
                mse = {f"M{lv}": eq_pdb_mse(sub, preds[lv][m], term) for lv in range(4)}
                r["strata"][f"{col}={s}"] = {
                    "entries": int(sub.pdb_id.nunique()), "mse": mse,
                    "gain_conformation_pct": 100 * (mse["M0"] - mse["M1"]) / mse["M0"],
                    "gain_neighbors_pct": 100 * (mse["M1"] - mse["M2"]) / mse["M0"],
                    "gain_second_neighbors_pct": 100 * (mse["M2"] - mse["M3"]) / mse["M0"],
                    "amplitude_sd_M1_minus_M0": float(np.std(preds[1][m] - preds[0][m])),
                    "residual_sd_M1": float(np.std(sub[term].values - preds[1][m]))}
        # cross-group transfer of the conformation model (M1)
        cross = {}
        for g_tr in ("REFMAC", "PHENIX_post_default"):
            trg = train_all[(train_all.program == g_tr)].dropna(subset=[term])
            trg = trg.sample(min(a.train_sample, len(trg)), random_state=SEED)
            for g_te in ("REFMAC", "PHENIX_post_default"):
                teg = te[te.program == g_te]
                if len(trg) < 1000 or teg.pdb_id.nunique() < 20:
                    continue
                p1 = fit_predict(trg, teg, term, 1); p0 = fit_predict(trg, teg, term, 0); okg = np.isfinite(p1) & np.isfinite(p0)
                m1, m0 = eq_pdb_mse(teg[okg], p1[okg], term), eq_pdb_mse(teg[okg], p0[okg], term)
                cross[f"train_{g_tr}->test_{g_te}"] = {"gain_conformation_pct": 100 * (m0 - m1) / m0,
                                                       "amplitude_sd": float(np.std(p1[okg] - p0[okg]))}
        r["cross_group"] = cross
        # group-specific conformation surfaces compared on one common residue set (the held-out residues):
        # imprint -> post-default PHENIX surface differs from REFMAC (slope, correlation); noise -> same surface
        surf = {}
        ref = None
        for col, g in [("program", "REFMAC"), ("program", "PHENIX_pre_default"), ("program", "PHENIX_post_default"),
                       ("res_tier", "<=1.0"), ("res_tier", "1.0-1.5"), ("res_tier", "1.5-2.0")]:
            trg = train_all[train_all[col] == g].dropna(subset=[term])
            if trg.pdb_id.nunique() < 30:
                continue
            trg = trg.sample(min(a.train_sample, len(trg)), random_state=SEED)
            d = fit_predict(trg, te, term, 1) - fit_predict(trg, te, term, 0)
            if ref is None:
                ref = d
            okd = np.isfinite(d) & np.isfinite(ref)
            surf[f"{col}={g}"] = {"train_entries": int(trg.pdb_id.nunique()), "amplitude_sd": float(np.std(d[okd])),
                                  "corr_with_REFMAC": float(np.corrcoef(d[okd], ref[okd])[0, 1]),
                                  "slope_vs_REFMAC": float(np.polyfit(ref[okd], d[okd], 1)[0])}
        r["group_surfaces"] = surf
        results[term] = r
        print(f"{term:15s} conformation {r['gain_conformation_pct']:6.2f}%  neighbors +{r['gain_neighbors_pct']:5.2f}%  "
              f"i±2 +{r['gain_second_neighbors_pct']:5.2f}%   ({time.time()-t0:.0f}s)", flush=True)

    (out / "signal_vs_noise_summary.json").write_text(json.dumps(results, indent=1))
    rows = []
    for t, r in results.items():
        for s, v in r["strata"].items():
            rows.append({"term": t, "stratum": s, "entries": v["entries"], "gain_conformation_pct": v["gain_conformation_pct"],
                         "gain_neighbors_pct": v["gain_neighbors_pct"], "gain_second_neighbors_pct": v["gain_second_neighbors_pct"],
                         "amplitude_sd": v["amplitude_sd_M1_minus_M0"], "residual_sd": v["residual_sd_M1"]})
    st = pd.DataFrame(rows); st.to_csv(out / "signal_vs_noise_strata.tsv", sep="\t", index=False)
    print("\nConformation gain (% of M0 MSE) by held-out stratum:")
    print(st.pivot(index="term", columns="stratum", values="gain_conformation_pct").round(2).to_string())
    print("\nGroup-trained conformation surfaces vs REFMAC-trained (slope / correlation):")
    print(pd.DataFrame({t: {k: f"{v['slope_vs_REFMAC']:.2f} / {v['corr_with_REFMAC']:.2f}" for k, v in r["group_surfaces"].items()}
                        for t, r in results.items()}).T.to_string())
    print("\nNeighbor gain (% of M0 MSE) by stratum:")
    print(st.pivot(index="term", columns="stratum", values="gain_neighbors_pct").round(2).to_string())
    print("\nCross-group transfer (conformation gain %):")
    print(pd.DataFrame({t: {k: round(v["gain_conformation_pct"], 2) for k, v in r["cross_group"].items()}
                        for t, r in results.items()}).T.to_string())
    print(f"\nWrote {out}/signal_vs_noise_summary.json and signal_vs_noise_strata.tsv  ({time.time()-t0:.0f}s)")


if __name__ == "__main__":
    main()
