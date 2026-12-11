#!/usr/bin/env python3
"""TC-S15 support check for the amyloid cohort (R2.2): do the alanine corner windows reach >= 50 residues from >= 20 entries?

Selection: RCSB full-text search "amyloid fibril", return_type entry, all hits. Every entry's mmCIF is downloaded
(model 1; first alternate location per atom; standard ALA only). phi/psi need intact C(i-1)-N(i) and C(i)-N(i+1)
peptide links (<= 2.0 A). Windows: half-open +/-5 deg around the +/-10 deg corners of alpha (-60,-40), beta (-120,130),
PPII (-75,145), exactly as in the atlas. Fibrils stack identical chains, so residues are counted over all chains and,
separately, deduplicated per entry by (residue number, sequence) so that a 10-layer stack does not count 10 times.

Usage (WSL, rnaseq_tools):  python -I r22_amyloid_support.py OUTDIR
Writes OUTDIR/entries.txt, OUTDIR/ala_phi_psi.csv, OUTDIR/window_counts.csv, OUTDIR/SUMMARY.json; prints a table.
Resumable: downloaded files in OUTDIR/cif/ are reused.
"""
import json, math, os, sys, time, gzip, urllib.request, urllib.parse
from collections import defaultdict

SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
DOWNLOAD = "https://files.rcsb.org/download/{}.cif.gz"
CENTERS = {"alpha": (-60.0, -40.0), "beta": (-120.0, 130.0), "ppii": (-75.0, 145.0)}
CORNERS = [(10, 10), (10, -10), (-10, 10), (-10, -10)]
MIN_RES, MIN_ENT = 50, 20


def search_entries(query_text):
    q = {"query": {"type": "terminal", "service": "full_text", "parameters": {"value": query_text}},
         "return_type": "entry", "request_options": {"return_all_hits": True}}
    req = urllib.request.Request(SEARCH, data=json.dumps(q).encode(), headers={"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=120) as r:
        body = r.read().decode()
    d = json.loads(body)
    ids = [h["identifier"] for h in d.get("result_set", [])]
    return d.get("total_count"), ids


def fetch(pid, cdir):
    fn = os.path.join(cdir, pid + ".cif.gz")
    if not os.path.exists(fn) or os.path.getsize(fn) == 0:
        for attempt in range(3):
            try:
                urllib.request.urlretrieve(DOWNLOAD.format(pid), fn)
                break
            except Exception as e:
                if attempt == 2:
                    raise
                time.sleep(2)
    return fn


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


def ala_phi_psi(path):
    atoms = read_atoms(path)
    res = {}   # (chain, seq, icode) -> {name: xyz}, resname
    order = defaultdict(list)
    for r in atoms:
        alt = r.get("label_alt_id", ".")
        ch = r.get("auth_asym_id") or r.get("label_asym_id")
        key = (ch, r.get("auth_seq_id") or r.get("label_seq_id"), r.get("pdbx_PDB_ins_code", "?"))
        if key not in res:
            res[key] = {"_name": r.get("label_comp_id") or r.get("auth_comp_id"), "_alts": {}}
            order[ch].append(key)
        nm = r.get("label_atom_id") or r.get("auth_atom_id")
        if nm in ("N", "CA", "C") and nm not in res[key]:
            if alt not in (".", "?") and res[key]["_alts"].get(nm) not in (None, alt):
                continue
            res[key][nm] = (float(r["Cartn_x"]), float(r["Cartn_y"]), float(r["Cartn_z"]))
            res[key]["_alts"][nm] = alt
    out = []
    for ch, keys in order.items():
        for j in range(1, len(keys) - 1):
            a, b, c = res[keys[j - 1]], res[keys[j]], res[keys[j + 1]]
            if b["_name"] != "ALA" or not all(k in b for k in ("N", "CA", "C")) or "C" not in a or "N" not in c:
                continue
            if dist(a["C"], b["N"]) > 2.0 or dist(b["C"], c["N"]) > 2.0:
                continue
            out.append((ch, keys[j][1], dihedral(a["C"], b["N"], b["CA"], b["C"]), dihedral(b["N"], b["CA"], b["C"], c["N"])))
    return out


def wrap(x):
    return (x + 180.0) % 360.0 - 180.0


def main():
    outdir = sys.argv[1]
    cdir = os.path.join(outdir, "cif"); os.makedirs(cdir, exist_ok=True)
    total, ids = search_entries("amyloid fibril")
    print(f"search 'amyloid fibril': total_count {total}, ids returned {len(ids)}", flush=True)
    if not ids:
        sys.exit("no entries returned; paste this output")
    open(os.path.join(outdir, "entries.txt"), "w").write("\n".join(ids) + "\n")
    rows, failed = [], []
    for n, pid in enumerate(ids, 1):
        try:
            for ch, seq, phi, psi in ala_phi_psi(fetch(pid, cdir)):
                rows.append((pid, ch, seq, phi, psi))
        except Exception as e:
            failed.append((pid, str(e)[:80]))
        if n % 50 == 0:
            print(f"  {n}/{len(ids)} entries parsed; {len(rows)} ALA so far", flush=True)
    with open(os.path.join(outdir, "ala_phi_psi.csv"), "w") as f:
        f.write("pdb_id,chain,seq,phi,psi\n" + "".join(f"{a},{b},{c},{d:.3f},{e:.3f}\n" for a, b, c, d, e in rows))
    table = []
    for reg, (p0, s0) in CENTERS.items():
        for cp, cs in CORNERS:
            pc, sc = p0 + cp, s0 + cs
            hit = [r for r in rows if -5 <= wrap(r[3] - pc) < 5 and -5 <= wrap(r[4] - sc) < 5]
            ents = {r[0] for r in hit}
            dedup = {(r[0], r[2]) for r in hit}
            table.append(dict(region=reg, offset_phi=cp, offset_psi=cs, residues_all_chains=len(hit),
                              residues_dedup_per_entry=len(dedup), entries=len(ents)))
    with open(os.path.join(outdir, "window_counts.csv"), "w") as f:
        keys = list(table[0])
        f.write(",".join(keys) + "\n" + "".join(",".join(str(t[k]) for k in keys) + "\n" for t in table))
    verdict = {}
    for reg in CENTERS:
        t = [x for x in table if x["region"] == reg]
        verdict[reg] = {"pass_all_chains": all(x["residues_all_chains"] >= MIN_RES and x["entries"] >= MIN_ENT for x in t),
                        "pass_dedup": all(x["residues_dedup_per_entry"] >= MIN_RES and x["entries"] >= MIN_ENT for x in t)}
    summary = dict(query="amyloid fibril (RCSB full_text)", total_count=total, entries=len(ids), entries_failed=len(failed),
                   failed=failed[:20], ala_residues=len(rows), entries_with_ala=len({r[0] for r in rows}),
                   rule=f">= {MIN_RES} residues and >= {MIN_ENT} entries in every corner of a region", verdict=verdict,
                   retrieved=time.strftime("%Y-%m-%d"))
    json.dump(summary, open(os.path.join(outdir, "SUMMARY.json"), "w"), indent=1)
    print(f"entries {len(ids)} (failed {len(failed)}); ALA with phi/psi {len(rows)} in {summary['entries_with_ala']} entries")
    print(f"{'region':6} {'corner':7} {'res(all)':>9} {'res(dedup)':>10} {'entries':>8}")
    for x in table:
        print(f"{x['region']:6} {x['offset_phi']:+d}/{x['offset_psi']:+d}  {x['residues_all_chains']:9d} {x['residues_dedup_per_entry']:10d} {x['entries']:8d}")
    print("verdict:", json.dumps(verdict))


if __name__ == "__main__":
    main()
