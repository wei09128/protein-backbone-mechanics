#!/usr/bin/env python3
"""TC-S15a: beta passed the pre-set support rule in the PRIMARY amyloid set (weakest corner 52 dedup residues / 50 entries),
so its matched contrast is computed as pre-registered. This extracts phi, psi and tau (N-CA-C) for alanines of PRIMARY
entries inside the four beta corner windows (+/-5 deg around (-120,130) +/-10), from the cached mmCIF files.
Same residue rules as r22_amyloid_support.py (model 1, first altloc, intact peptide links <= 2.0 A).
Usage: python -I r22_amyloid_beta_tau.py OUTDIR    -> OUTDIR/amyloid_beta_windows_tau.csv (upload it)
"""
import csv, gzip, math, os, sys
# helpers copied verbatim from r22_amyloid_support.py so this script runs on its own

def tokenize(line):
    """split an mmCIF data line, honouring single/double quotes"""
    out, i, n = [], 0, len(line)
    while i < n:
        c = line[i]
        if c.isspace():
            i += 1
            continue
        if c in "'\"":
            j = i + 1
            while j < n and not (line[j] == c and (j + 1 == n or line[j + 1].isspace())):
                j += 1
            out.append(line[i + 1:j])
            i = j + 1
        else:
            j = i
            while j < n and not line[j].isspace():
                j += 1
            out.append(line[i:j])
            i = j
    return out


def read_atoms(path):
    """atom_site rows of model 1 as dicts (only fields needed)."""
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt", errors="replace") as f:
        lines = f.read().splitlines()
    cols, rows, i = [], [], 0
    while i < len(lines):
        if lines[i].startswith("_atom_site."):
            while i < len(lines) and lines[i].startswith("_atom_site."):
                cols.append(lines[i].split(".", 1)[1].strip())
                i += 1
            buf = []
            while i < len(lines) and not lines[i].startswith(("loop_", "_", "#")):
                buf += tokenize(lines[i])
                while len(buf) >= len(cols):
                    rows.append(dict(zip(cols, buf[:len(cols)])))
                    buf = buf[len(cols):]
                i += 1
            break
        i += 1
    if not rows:
        return []
    m1 = rows[0].get("pdbx_PDB_model_num", "1")
    return [r for r in rows if r.get("pdbx_PDB_model_num", "1") == m1 and r.get("group_PDB") == "ATOM"]


def dihedral(p0, p1, p2, p3):
    b0 = [p0[k] - p1[k] for k in range(3)]; b1 = [p2[k] - p1[k] for k in range(3)]; b2 = [p3[k] - p2[k] for k in range(3)]
    nb1 = math.sqrt(sum(x * x for x in b1)); b1 = [x / nb1 for x in b1]
    dot = lambda a, b: sum(a[k] * b[k] for k in range(3))
    cross = lambda a, b: [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
    v = [b0[k] - dot(b0, b1) * b1[k] for k in range(3)]; w = [b2[k] - dot(b2, b1) * b1[k] for k in range(3)]
    return math.degrees(math.atan2(dot(cross(b1, v), w), dot(v, w)))


def dist(a, b):
    return math.sqrt(sum((a[k] - b[k]) ** 2 for k in range(3)))


def wrap(x):
    return (x + 180.0) % 360.0 - 180.0


P0, S0 = -120.0, 130.0


def angle(a, b, c):
    u = [a[k] - b[k] for k in range(3)]; v = [c[k] - b[k] for k in range(3)]
    cu = sum(u[k] * v[k] for k in range(3)) / math.sqrt(sum(x * x for x in u) * sum(x * x for x in v))
    return math.degrees(math.acos(max(-1.0, min(1.0, cu))))


def ala_tau(path):
    atoms = read_atoms(path); res, order = {}, {}
    for r in atoms:
        ch = r.get("auth_asym_id") or r.get("label_asym_id")
        key = (ch, r.get("auth_seq_id") or r.get("label_seq_id"), r.get("pdbx_PDB_ins_code", "?"))
        if key not in res:
            res[key] = {"_name": r.get("label_comp_id") or r.get("auth_comp_id")}; order.setdefault(ch, []).append(key)
        nm = r.get("label_atom_id") or r.get("auth_atom_id")
        if nm in ("N", "CA", "C") and nm not in res[key]:
            res[key][nm] = (float(r["Cartn_x"]), float(r["Cartn_y"]), float(r["Cartn_z"]))
    out = []
    for ch, keys in order.items():
        for j in range(1, len(keys) - 1):
            a, b, c = res[keys[j - 1]], res[keys[j]], res[keys[j + 1]]
            if b["_name"] != "ALA" or not all(k in b for k in ("N", "CA", "C")) or "C" not in a or "N" not in c:
                continue
            if dist(a["C"], b["N"]) > 2.0 or dist(b["C"], c["N"]) > 2.0:
                continue
            phi = dihedral(a["C"], b["N"], b["CA"], b["C"]); psi = dihedral(b["N"], b["CA"], b["C"], c["N"])
            out.append((ch, keys[j][1], phi, psi, angle(b["N"], b["CA"], b["C"])))
    return out


def main():
    out = sys.argv[1]
    prim = [r["pdb_id"] for r in csv.DictReader(open(os.path.join(out, "entry_headers.csv")))
            if "FIBRIL" in r["pdbx_keywords"] or "AMYLOID" in r["pdbx_keywords"]]
    rows = []
    for pid in prim:
        for ch, seq, phi, psi, tau in ala_tau(os.path.join(out, "cif", pid + ".cif.gz")):
            for cp in (10, -10):
                for cs in (10, -10):
                    if -5 <= wrap(phi - (P0 + cp)) < 5 and -5 <= wrap(psi - (S0 + cs)) < 5:
                        rows.append((pid, ch, seq, cp, cs, phi, psi, tau))
    fn = os.path.join(out, "amyloid_beta_windows_tau.csv")
    with open(fn, "w", newline="") as f:
        w = csv.writer(f); w.writerow(["pdb_id", "chain", "seq", "offset_phi", "offset_psi", "phi", "psi", "tau"])
        for r in rows:
            w.writerow(list(r[:5]) + [f"{x:.4f}" for x in r[5:]])
    print(f"primary entries {len(prim)}; beta-window ALA rows {len(rows)} in {len({r[0] for r in rows})} entries -> {fn}")
    for cp in (10, -10):
        for cs in (10, -10):
            h = [r for r in rows if r[3] == cp and r[4] == cs]
            print(f"  corner {cp:+d}/{cs:+d}: all-chain {len(h)}, dedup {len({(r[0], r[2]) for r in h})}, entries {len({r[0] for r in h})}")


if __name__ == "__main__":
    main()
