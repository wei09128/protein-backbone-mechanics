#!/usr/bin/env python3
"""TC-S15a refinement: the full-text query 'amyloid fibril' (4,887 entries) included non-fibril structures (alpha corner
windows held thousands of alanines; implausible for cross-beta fibrils). Re-select from the cached mmCIF headers, no new
downloads. Rules fixed before any refined count was seen (01 Dec 2026):
  PRIMARY     _struct_keywords.pdbx_keywords contains FIBRIL or AMYLOID (deposited classification)
  SENSITIVITY PRIMARY and _exptl.method in {ELECTRON MICROSCOPY, SOLID-STATE NMR}
Counts per corner window as in r22_amyloid_support.py (dedup per entry by residue number decides).
Usage: python -I r22_amyloid_refine.py OUTDIR   (OUTDIR = the folder written by r22_amyloid_support.py)
"""
import csv, gzip, json, os, sys
from collections import Counter

CENTERS = {"alpha": (-60.0, -40.0), "beta": (-120.0, 130.0), "ppii": (-75.0, 145.0)}
CORNERS = [(10, 10), (10, -10), (-10, 10), (-10, -10)]
MIN_RES, MIN_ENT = 50, 20
EM_SSNMR = {"ELECTRON MICROSCOPY", "SOLID-STATE NMR"}


def header(path):
    """(pdbx_keywords, set of methods) from an mmCIF; handles single-value and loop forms and quoted values."""
    kw, methods, in_exptl_loop, cols = "", set(), False, []
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("_atom_site."):
                break
            s = line.strip()
            if s.startswith("_struct_keywords.pdbx_keywords"):
                kw = s.split(None, 1)[1].strip("'\"") if len(s.split(None, 1)) > 1 else next(f).strip().strip(";'\"")
            elif s.startswith("_exptl.method"):
                parts = s.split(None, 1)
                if len(parts) > 1:
                    methods.add(parts[1].strip("'\"").upper())
            elif s == "loop_":
                in_exptl_loop, cols = False, []
            elif s.startswith("_exptl."):
                in_exptl_loop = True; cols.append(s.split()[0])
            elif in_exptl_loop and s and not s.startswith(("_", "#")) and "_exptl.method" in cols:
                import shlex
                try:
                    vals = shlex.split(s)
                except ValueError:
                    vals = s.split()
                i = cols.index("_exptl.method")
                if len(vals) > i:
                    methods.add(vals[i].upper())
            elif in_exptl_loop and (s.startswith("#") or (s.startswith("_") and not s.startswith("_exptl."))):
                in_exptl_loop = False
    return kw.upper(), methods


def wrap(x):
    return (x + 180.0) % 360.0 - 180.0


def count(rows):
    table = []
    for reg, (p0, s0) in CENTERS.items():
        for cp, cs in CORNERS:
            pc, sc = p0 + cp, s0 + cs
            hit = [r for r in rows if -5 <= wrap(r[3] - pc) < 5 and -5 <= wrap(r[4] - sc) < 5]
            table.append(dict(region=reg, offset_phi=cp, offset_psi=cs, residues_all_chains=len(hit),
                              residues_dedup_per_entry=len({(r[0], r[2]) for r in hit}), entries=len({r[0] for r in hit})))
    verdict = {reg: all(x["residues_dedup_per_entry"] >= MIN_RES and x["entries"] >= MIN_ENT
                        for x in table if x["region"] == reg) for reg in CENTERS}
    return table, verdict


def main():
    out = sys.argv[1]
    ids = [l.strip() for l in open(os.path.join(out, "entries.txt")) if l.strip()]
    meta, missing = {}, []
    for pid in ids:
        fn = os.path.join(out, "cif", pid + ".cif.gz")
        if os.path.exists(fn):
            meta[pid] = header(fn)
        else:
            missing.append(pid)
    with open(os.path.join(out, "entry_headers.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["pdb_id", "pdbx_keywords", "methods"])
        for pid, (kw, m) in sorted(meta.items()):
            w.writerow([pid, kw, ";".join(sorted(m))])
    rows = [(r["pdb_id"], r["chain"], r["seq"], float(r["phi"]), float(r["psi"]))
            for r in csv.DictReader(open(os.path.join(out, "ala_phi_psi.csv")))]
    prim = {p for p, (kw, m) in meta.items() if "FIBRIL" in kw or "AMYLOID" in kw}
    sens = {p for p in prim if meta[p][1] & EM_SSNMR}
    print(f"entries {len(ids)}; headers read {len(meta)}; missing files {len(missing)}")
    print("top classifications (all 4,887):", Counter(kw for kw, _ in meta.values()).most_common(8))
    print("methods (primary set):", Counter(m for p in prim for m in meta[p][1]).most_common())
    result = {}
    for name, sel in (("PRIMARY_keyword_fibril_or_amyloid", prim), ("SENSITIVITY_plus_EM_or_ssNMR", sens)):
        sub = [r for r in rows if r[0] in sel]
        table, verdict = count(sub)
        result[name] = dict(entries=len(sel), entries_with_ala=len({r[0] for r in sub}), ala=len(sub), verdict=verdict, table=table)
        print(f"\n== {name}: {len(sel)} entries, {len({r[0] for r in sub})} with ALA phi/psi, {len(sub)} ALA")
        print(f"{'region':6} {'corner':7} {'res(all)':>9} {'res(dedup)':>10} {'entries':>8}")
        for x in table:
            print(f"{x['region']:6} {x['offset_phi']:+d}/{x['offset_psi']:+d}  {x['residues_all_chains']:9d} {x['residues_dedup_per_entry']:10d} {x['entries']:8d}")
        print("verdict (dedup decides):", json.dumps(verdict))
    json.dump(dict(rules={"primary": "pdbx_keywords contains FIBRIL or AMYLOID", "sensitivity": "primary and method EM or solid-state NMR"},
                   threshold=f">= {MIN_RES} dedup residues and >= {MIN_ENT} entries in every corner", **result),
              open(os.path.join(out, "REFINED_SUMMARY.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
