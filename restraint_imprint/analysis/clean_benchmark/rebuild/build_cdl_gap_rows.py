#!/usr/bin/env python3
"""
build_cdl_gap_rows.py  (v2 -- grid-alignment variants)
======================================================
Builds long-format holdout rows (pre-2020-trained MechLib vs cctbx CDL v1.2 vs fixed
AMBER, ten shared terms) for cdl_gap_decomposition.py, under three lookup variants
written from a single pass over the feature CSV:

  published  MechLib: 10-deg bins [-180,-170),... (pd.cut right=False), value = bin
             mean, which sits at the cell centre (-175, -165, ...).
             CDL: nearest node (cdl_utils.round_to_ten), nodes at -180, -170, ...
             -> the two libraries are evaluated on grids offset by 5 deg.
  same_grid  MechLib re-binned on CDL's cells: bins [-185,-175), ... centred on
             multiples of 10. Both libraries then use the SAME cell for every
             residue, both piecewise-constant.
  interp_prepro3 / interp_prepro_all
             As 'interp', but MechLib is conditioned on whether the next residue
             is Pro: for the three peptide-unit terms at C(i) (CaCN, CA-C-O, C=O)
             or for all ten terms. Non-xpro grids use non-xpro training residues
             only; xpro grids fall back residue -> CDL-style class -> non-xpro
             value plus a class-level mean pre-Pro offset.
  interp     Both libraries interpolated to the residue's exact (phi, psi) with
             periodic Catmull-Rom bicubic interpolation -- the scheme cctbx uses
             for CDL with interpolate=True (mmtbx/.../utils.interpolate_2d).
             MechLib values placed at their true cell centres, CDL at its nodes.
             This is also the representation that matters for MD.

MechLib grid construction (all variants): residue-type bin mean if >= min_count
training observations, else pooled (phi,psi) bin mean, else fixed AMBER.

Sanity gate: 'published' should reproduce the corrected nearest-node run
(MechLib 43.29%, CDL ~45.7%).
"""
import argparse, sys
from pathlib import Path
import numpy as np
import pandas as pd

AMBER = {'tau_deg': (110.10, 63.0), 'angle_N_CA_CB': (109.70, 80.0),
         'angle_C_CA_CB': (111.10, 63.0), 'angle_CaCN': (116.6, 70.0),
         'angle_CNCa': (121.9, 50.0), 'angle_CA_C_O': (120.4, 80.0),
         'bond_N_CA': (1.449, 337.0), 'bond_CA_C': (1.522, 317.0),
         'bond_C_O': (1.229, 570.0), 'bond_C_N_next': (1.335, 490.0),
         'bond_CA_CB': (1.526, 317.0)}
CDL_MAP = {'tau_deg': 'mNAC', 'angle_N_CA_CB': 'mNAB', 'angle_C_CA_CB': 'mBAC',
           'angle_CaCN': 'mACN', 'angle_CNCa': 'mCNA', 'angle_CA_C_O': 'mACO',
           'bond_N_CA': 'mNA', 'bond_CA_C': 'mAC', 'bond_C_O': 'mCO', 'bond_CA_CB': 'mAB'}
TERMS = list(CDL_MAP)
NONPGIV = {"ALA","ARG","ASN","ASP","CYS","GLN","GLU","HIS","LEU","LYS",
           "MET","PHE","SER","THR","TRP","TYR"}
RES20 = sorted(NONPGIV | {"ILE", "VAL", "GLY", "PRO"})
B = 36
VARIANTS = ("published", "same_grid", "interp", "interp_prepro3", "interp_prepro_all")
PREPRO3 = ("angle_CaCN", "angle_CA_C_O", "bond_C_O")      # peptide-unit terms at C(i)
BASE_CLASS = {r: ("NonPGIV" if r in NONPGIV else "IleVal" if r in ("ILE", "VAL")
                  else "Gly" if r == "GLY" else "Pro") for r in RES20}

def cdl_group(res, nxt):
    res = str(res).upper()
    g = "NonPGIV" if res in NONPGIV else "IleVal" if res in ("ILE","VAL") else \
        "Gly" if res == "GLY" else "Pro" if res == "PRO" else None
    return None if g is None else g + ("_xpro" if str(nxt).upper() == "PRO" else "_nonxpro")

# ---------------------------------------------------------------- grid helpers
def cell_index(x, origin):
    """Index of the 10-deg cell [origin+10i, origin+10i+10) containing x (periodic)."""
    return (np.floor((np.asarray(x, float) - origin) / 10.0).astype(int)) % B

def nearest_node_index(x):
    """cctbx cdl_utils.round_to_ten -> index on nodes -180..170."""
    t = (np.round(np.asarray(x, float) / 10.0) * 10).astype(int)
    t = np.where(t >= 180, t - 360, t)
    return ((t + 180) // 10) % B

def catmull_rom_2d(G, g, x, y, x0):
    """Periodic Catmull-Rom on grid G[g, i, j] whose node i sits at x0 + 10 i."""
    u = (np.asarray(x, float) - x0) / 10.0
    v = (np.asarray(y, float) - x0) / 10.0
    i0 = np.floor(u).astype(int); j0 = np.floor(v).astype(int)
    tx, ty = u - i0, v - j0
    def w(t):
        t2, t3 = t * t, t * t * t
        return [0.5 * (-t3 + 2*t2 - t), 0.5 * (3*t3 - 5*t2 + 2),
                0.5 * (-3*t3 + 4*t2 + t), 0.5 * (t3 - t2)]
    wx, wy = w(tx), w(ty)
    out = np.zeros(len(u))
    for a in range(4):
        ia = (i0 + a - 1) % B
        for b in range(4):
            jb = (j0 + b - 1) % B
            out += wx[a] * wy[b] * G[g, ia, jb]
    return out

# ---------------------------------------------------------------- libraries
def mechlib_grid(train, term, origin, min_count):
    """Return G[20 residues, 36, 36] of targets and N[...] residue-bin counts."""
    eq = AMBER[term][0]
    t = train.dropna(subset=[term])
    pb, qb = cell_index(t["phi_deg"], origin), cell_index(t["psi_deg"], origin)
    ri = t["res_name"].map({r: k for k, r in enumerate(RES20)}).to_numpy(float)
    ok = ~np.isnan(ri); ri = ri[ok].astype(int); pb, qb = pb[ok], qb[ok]
    v = t[term].to_numpy()[ok]
    S = np.zeros((len(RES20), B, B)); N = np.zeros_like(S)
    np.add.at(S, (ri, pb, qb), v); np.add.at(N, (ri, pb, qb), 1)
    PS, PN = S.sum(0), N.sum(0)
    pooled = np.where(PN > 0, PS / np.maximum(PN, 1), eq)
    G = np.where(N >= min_count, S / np.maximum(N, 1), pooled[None, :, :])
    return G, N

def _accumulate(t, term, origin):
    pb, qb = cell_index(t["phi_deg"], origin), cell_index(t["psi_deg"], origin)
    ri = t["res_name"].map({r: k for k, r in enumerate(RES20)}).to_numpy(float)
    ok = ~np.isnan(ri) & np.isfinite(t[term].to_numpy(float))
    ri = ri[ok].astype(int)
    S = np.zeros((len(RES20), B, B)); N = np.zeros_like(S)
    np.add.at(S, (ri, pb[ok], qb[ok]), t[term].to_numpy(float)[ok])
    np.add.at(N, (ri, pb[ok], qb[ok]), 1)
    return S, N

def mechlib_prepro_grid(train, term, origin, min_count):
    """Pre-Pro-conditioned MechLib: G[40,36,36]; rows 0-19 = next residue not Pro,
    rows 20-39 = next residue Pro.  Non-xpro grid is built from non-xpro residues only.
    xpro fallback: residue xpro bin (n>=min) -> CDL-style class xpro bin (n>=min)
    -> residue non-xpro value + class-level mean xpro offset."""
    xp = train["next_resname"].astype(str).str.upper().eq("PRO")
    G_non, N_non = mechlib_grid(train[~xp], term, origin, min_count)
    S, N = _accumulate(train[xp], term, origin)
    cls = np.array([BASE_CLASS[r] for r in RES20])
    CS, CN = np.zeros_like(S), np.zeros_like(N)
    for c in set(cls):
        m = cls == c
        CS[m] = S[m].sum(0); CN[m] = N[m].sum(0)
    # class-level constant offset for cells with too few xpro observations:
    # mean over the class's xpro training residues of (observed - non-xpro target)
    tx = train[xp].dropna(subset=[term])
    tx = tx[tx["res_name"].isin(RES20)]
    ri = tx["res_name"].map({r: k for k, r in enumerate(RES20)}).to_numpy(int)
    resid = tx[term].to_numpy(float) - G_non[ri, cell_index(tx["phi_deg"], origin),
                                              cell_index(tx["psi_deg"], origin)]
    tcls = np.array([BASE_CLASS[r] for r in tx["res_name"]])
    offset = {c: (resid[tcls == c].mean() if (tcls == c).sum() >= min_count else 0.0) for c in set(cls)}
    OFF = np.array([offset[c] for c in cls])[:, None, None]
    G_x = np.where(N >= min_count, S / np.maximum(N, 1),
          np.where(CN >= min_count, CS / np.maximum(CN, 1), G_non + OFF))
    N_x = np.where(N >= min_count, N, np.where(CN >= min_count, CN, N_non))
    return np.concatenate([G_non, G_x]), np.concatenate([N_non, N_x])

def load_cdl(path):
    cdl = pd.read_csv(path)
    groups = sorted(cdl["cdl_group"].unique())
    G = {term: np.full((len(groups), B, B), np.nan) for term in TERMS}
    gi = cdl["cdl_group"].map({g: k for k, g in enumerate(groups)}).to_numpy()
    pi, qi = ((cdl["phi"] + 180) // 10).to_numpy(int), ((cdl["psi"] + 180) // 10).to_numpy(int)
    for term, col in CDL_MAP.items():
        G[term][gi, pi, qi] = cdl[col].to_numpy(float)
    return G, groups

# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--csv", default="features_lj_FINAL_CLEAN.csv")
    ap.add_argument("--holdout-ids", default="holdout_2020_2026_pdb_ids.txt")
    ap.add_argument("--release-dates", default="release_dates_cache.csv")
    ap.add_argument("--cdl-table", default="cdl_v1.2_targets.csv")
    ap.add_argument("--min-count", type=int, default=10)
    ap.add_argument("--variants", default=",".join(VARIANTS))
    ap.add_argument("--out-prefix", default="holdout_cdl_gap_rows")
    ap.add_argument("--train-ids-out", default="train_pre2020_pdb_ids.txt")
    args = ap.parse_args()
    variants = [v.strip() for v in args.variants.split(",") if v.strip()]
    bad = [v for v in variants if v not in VARIANTS]
    if bad:
        sys.exit(f"unknown variants {bad}; choose from {VARIANTS}")

    head = pd.read_csv(args.csv, nrows=0).columns
    chain_col = next((c for c in ["chain_id", "chain", "auth_asym_id"] if c in head), None)
    use = ["pdb_id", "res_idx", "res_name", "phi_deg", "psi_deg"] + TERMS + ([chain_col] if chain_col else [])
    miss = [c for c in use if c not in head]
    if miss:
        sys.exit(f"feature CSV lacks columns {miss}")
    print(f"reading {args.csv} ...")
    df = pd.read_csv(args.csv, usecols=use, low_memory=False)
    df = df[df["res_name"].isin(RES20)].dropna(subset=["phi_deg", "psi_deg"]).copy()
    df["pdb_id"] = df["pdb_id"].astype(str)
    df = df.sort_values(["pdb_id", "res_idx"]).reset_index(drop=True)
    ok = df.groupby("pdb_id")["res_idx"].shift(-1) == df["res_idx"] + 1
    if chain_col:
        ok &= df.groupby("pdb_id")[chain_col].shift(-1) == df[chain_col]
    df["next_resname"] = df.groupby("pdb_id")["res_name"].shift(-1).where(ok)

    hold = {l.strip().upper() for l in open(args.holdout_ids) if l.strip()}
    test_mask = df["pdb_id"].str.upper().isin(hold)
    train, test = df[~test_mask], df[test_mask].reset_index(drop=True)
    print(f"train {train.pdb_id.nunique():,} structures / {len(train):,} residues;  "
          f"test {test.pdb_id.nunique():,} / {len(test):,}")
    Path(args.train_ids_out).write_text("\n".join(sorted(train.pdb_id.unique())) + "\n")

    CG, groups = load_cdl(args.cdl_table)
    grp = pd.Series([cdl_group(r, n) for r, n in zip(test["res_name"], test["next_resname"])])
    gidx = grp.map({g: k for k, g in enumerate(groups)})
    if gidx.isna().any():
        sys.exit("unmapped CDL class")
    gidx = gidx.to_numpy(int)
    ridx = test["res_name"].map({r: k for k, r in enumerate(RES20)}).to_numpy(int)
    phi, psi = test["phi_deg"].to_numpy(float), test["psi_deg"].to_numpy(float)
    test_xpro = test["next_resname"].astype(str).str.upper().eq("PRO").to_numpy().astype(int)
    print(f"pre-Pro residues: train {train['next_resname'].astype(str).str.upper().eq('PRO').mean():.2%}, "
          f"test {test_xpro.mean():.2%}")

    year = None
    if Path(args.release_dates).exists():
        rd = pd.read_csv(args.release_dates)
        dcol = next((c for c in rd.columns if "date" in c.lower()), None)
        idc = next((c for c in rd.columns if "pdb" in c.lower()), rd.columns[0])
        if dcol:
            yr = pd.to_datetime(rd[dcol], utc=True, errors="coerce").dt.year
            year = test["pdb_id"].str.upper().map(dict(zip(rd[idc].astype(str).str.upper(), yr)))

    grids = {}   # (origin, term) -> (G, N)
    summary = []
    for var in variants:
        long = []
        m_origin = -185.0 if var == "same_grid" else -180.0
        for term in TERMS:
            eq, k = AMBER[term]
            conditioned = (var == "interp_prepro_all") or (var == "interp_prepro3" and term in PREPRO3)
            gkey = (m_origin, term, conditioned)
            if gkey not in grids:
                grids[gkey] = (mechlib_prepro_grid(train, term, m_origin, args.min_count) if conditioned
                               else mechlib_grid(train, term, m_origin, args.min_count))
            MG, MN = grids[gkey]
            gi = ridx + len(RES20) * test_xpro if conditioned else ridx
            mi, mj = cell_index(phi, m_origin), cell_index(psi, m_origin)
            n_cell = MN[gi, mi, mj]
            if var.startswith("interp"):
                t_mech = catmull_rom_2d(MG, gi, phi, psi, m_origin + 5.0)     # cell centres
                t_cdl = catmull_rom_2d(CG[term], gidx, phi, psi, -180.0)      # CDL nodes
            else:
                t_mech = MG[gi, mi, mj]
                t_cdl = CG[term][gidx, nearest_node_index(phi), nearest_node_index(psi)]
            obs = test[term].to_numpy(float)
            keep = np.isfinite(obs) & np.isfinite(t_cdl) & np.isfinite(t_mech)
            out = pd.DataFrame({
                "pdb_id": test["pdb_id"].values[keep], "res_idx": test["res_idx"].values[keep],
                "resname": test["res_name"].values[keep], "next_resname": test["next_resname"].values[keep],
                "phi": phi[keep], "psi": psi[keep], "term": term, "observed": obs[keep], "k": k,
                "t_amber": eq, "t_mechlib": t_mech[keep], "t_cdl": t_cdl[keep],
                "mechlib_n": n_cell[keep].astype(int)})
            if year is not None:
                out["year"] = year.values[keep]
            long.append(out)
        rows = pd.concat(long, ignore_index=True)
        path = f"{args.out_prefix}_{var}.csv.gz"
        rows.to_csv(path, index=False)
        conv = np.where(rows["observed"].abs() > 10, np.pi / 180, 1.0)
        e = lambda t: (rows["k"] * ((rows["observed"] - rows[t]) * conv) ** 2).sum()
        ea, em, ec = e("t_amber"), e("t_mechlib"), e("t_cdl")
        summary.append((var, 100 * (1 - em / ea), 100 * (1 - ec / ea)))
        print(f"wrote {len(rows):,} rows -> {path}")

    print("\nvariant      MechLib%   CDL%    gap(CDL-MechLib)")
    for var, m, c in summary:
        print(f"{var:11s} {m:8.3f} {c:7.3f} {c-m:+8.3f}")
    print("\nSANITY GATE: 'published' should read MechLib ~43.29%, CDL ~45.71%; 'interp' 43.865 / 45.848.")

if __name__ == "__main__":
    main()
