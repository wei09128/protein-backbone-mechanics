#!/usr/bin/env python3
"""TC-S15, R2.2 external cohorts (rules FROZEN 01 Dec 2026, specs/R22_COHORT_SPEC_DRAFT.md).

Stages (run in order; each is resumable and prints what it did):
  list    em|nmr   RCSB search, protein polymer entities grouped at 30% sequence identity; one representative per group
                   (first member as returned; ungrouped entities are their own units). Prints counts to compare with the
                   frozen probe (EM <= 2.5 A: 3,323 groups + 121 ungrouped; NMR: 6,939 + 257) and the first raw group.
  fetch   em|nmr   RCSB ModelServer, representative entity only, model 1 -> OUT/<cohort>/cif/<entry>_<entity>.cif.gz
  extract em|nmr   phi, psi, tau for every standard residue of the first chain of each entity
  afdb    TARFILE  AlphaFold DB human v6 tar (downloaded beforehand), one unit per UniProt accession (all fragments)
Residue rules as for the atlas: highest-occupancy altloc per atom (tie: A, blank, then alphabetical); peptide link
C(i-1)-N(i) and C(i)-N(i+1) <= 2.5 A; >= 10 retained residues per chain. AFDB: residue kept if its CA pLDDT > 70
(the 90 primary cut is applied at analysis; both cuts fixed 01 Dec).
Output per cohort: OUT/<cohort>/residues.csv.gz (unit, entry, entity, chain, resnum, resname, phi, psi, tau, bval)
and OUT/<cohort>/SUMMARY.json; extract/afdb end with the alanine support table (residues and units per corner window).
No tau is summarised here; tau analysis is done from the uploaded residues.csv.gz.
Sensitivity cohorts (spec 'Analysis choices'): em30 = cryo-EM <= 3.0 A (own list); nmrall = the nmr unit list with
all models fetched; every model's first chain contributes residues, so per-unit means average over models.
  nmrall: copy cohorts/nmr/units.csv to cohorts/nmrall/units.csv, then fetch and extract.
Usage (WSL, rnaseq_tools):  python -I r22_cohorts.py list em OUTDIR   (then fetch, extract)
"""
import csv, gzip, io, json, math, os, sys, tarfile, time, urllib.request
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor

SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
MODELSERVER = "https://models.rcsb.org/v1/{}/atoms?label_entity_id={}&model_nums=1&encoding=cif&copy_all_categories=false"
MODELSERVER_ALL = "https://models.rcsb.org/v1/{}/atoms?label_entity_id={}&encoding=cif&copy_all_categories=false"
METHOD = {"em": "ELECTRON MICROSCOPY", "nmr": "SOLUTION NMR", "em30": "ELECTRON MICROSCOPY"}
RESCUT = {"em": 2.5, "em30": 3.0}
FROZEN = {"em": (3323, 121), "nmr": (6939, 257)}
CENTERS = {"alpha": (-60.0, -40.0), "beta": (-120.0, 130.0), "ppii": (-75.0, 145.0)}
CORNERS = [(10, 10), (10, -10), (-10, 10), (-10, -10)]
MIN_RES, MIN_UNITS = 50, 20
STD = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split())


# ---------------------------------------------------------------- RCSB search
def query(cohort, start=0, rows=0, grouped=True):
    nodes = [{"type": "terminal", "service": "text", "parameters": {"attribute": "exptl.method", "operator": "exact_match", "value": METHOD[cohort]}},
             {"type": "terminal", "service": "text", "parameters": {"attribute": "entity_poly.rcsb_entity_polymer_type", "operator": "exact_match", "value": "Protein"}}]
    if cohort in RESCUT:
        nodes.append({"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_entry_info.resolution_combined", "operator": "less_or_equal", "value": RESCUT[cohort]}})
    q = {"query": {"type": "group", "logical_operator": "and", "nodes": nodes}, "return_type": "polymer_entity"}
    if grouped:
        q["request_options"] = {"group_by": {"aggregation_method": "sequence_identity", "similarity_cutoff": 30},
                                "group_by_return_type": "groups", "paginate": {"start": start, "rows": rows}}
    else:
        q["request_options"] = {"return_all_hits": True}
    req = urllib.request.Request(SEARCH, data=json.dumps(q).encode(), headers={"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=180) as r:
        return json.loads(r.read().decode())


def do_list(cohort, out):
    """Groups: representative entity per 30% cluster. Ungrouped entities (not yet clustered; returned only as a count by
    the grouped query) = all matching entities minus every group member; each is its own unit (frozen rule)."""
    units, members, start, rows, first = [], set(), 0, 1000, None
    while True:
        d = query(cohort, start, rows)
        if first is None:
            first = d
            print("total_count:", d.get("total_count"), "| group_by_count:", d.get("group_by_count"), "| ungrouped_count:", d.get("ungrouped_count"))
        gs = d.get("group_set") or []
        for g in gs:
            mem = [r["identifier"] for r in g.get("result_set") or []]
            if len(mem) != g.get("count"):
                sys.exit(f"STOP: group {g.get('identifier')} lists {len(mem)} of {g.get('count')} members; member list incomplete")
            rep = (g.get("representative") or {}).get("identifier") or mem[0]
            units.append((g.get("identifier"), rep, len(mem))); members.update(mem)
        if len(gs) < rows:
            break
        start += rows
    allq = query(cohort, grouped=False)
    all_ids = {r["identifier"] for r in allq.get("result_set") or []}
    ung = sorted(all_ids - members)
    print(f"all matching entities {len(all_ids)} (total_count {allq.get('total_count')}); group members {len(members)}; "
          f"members outside the ungrouped query {len(members - all_ids)}; ungrouped {len(ung)} (service says {first.get('ungrouped_count')})")
    units += [("single:" + i, i, 1) for i in ung]
    os.makedirs(os.path.join(out, cohort), exist_ok=True)
    fn = os.path.join(out, cohort, "units.csv")
    with open(fn, "w", newline="") as f:
        w = csv.writer(f); w.writerow(["unit", "rep_entity", "n_members"]); w.writerows(units)
    grouped = len(units) - len(ung)
    if cohort not in FROZEN:
        print(f"{cohort}: {grouped} groups + {len(ung)} ungrouped = {len(units)} units -> {fn} (no frozen probe for this sensitivity cohort; ungrouped equals service count: {len(ung) == first.get('ungrouped_count')})")
        return
    g0, u0 = FROZEN[cohort]
    rel = abs(grouped + len(ung) - g0 - u0) / (g0 + u0)
    print(f"{cohort}: {grouped} groups + {len(ung)} ungrouped = {len(units)} units -> {fn}")
    print(f"frozen probe (01 Dec): {g0} + {u0} = {g0 + u0}; difference {100 * rel:.2f}% "
          f"-> {'OK (within 2%, archive growth)' if rel <= 0.02 and len(ung) == first.get('ungrouped_count') else 'CHECK: paste this output before fetching'}")


# ---------------------------------------------------------------- fetch
def fetch_one(args):
    ident, cdir, url = args
    entry, ent = ident.split("_")
    fn = os.path.join(cdir, f"{entry}_{ent}.cif.gz")
    if os.path.exists(fn) and os.path.getsize(fn) > 0:
        return ident, "cached"
    for attempt in range(3):
        try:
            with urllib.request.urlopen(url.format(entry, ent), timeout=180) as r:
                body = r.read()
            if not body.startswith(b"data_"):
                return ident, "not_cif"
            with gzip.open(fn + ".part", "wb") as f:
                f.write(body)
            os.replace(fn + ".part", fn)
            return ident, "ok"
        except Exception as e:
            err = str(e)[:80]; time.sleep(3 * (attempt + 1))
    return ident, "error:" + err


def do_fetch(cohort, out):
    cdir = os.path.join(out, cohort, "cif"); os.makedirs(cdir, exist_ok=True)
    reps = [r["rep_entity"] for r in csv.DictReader(open(os.path.join(out, cohort, "units.csv")))]
    stat, t0 = defaultdict(int), time.time()
    with ThreadPoolExecutor(6) as ex:
        for k, (ident, s) in enumerate(ex.map(fetch_one, [(i, cdir, MODELSERVER_ALL if cohort == 'nmrall' else MODELSERVER) for i in reps]), 1):
            stat[s.split(":")[0]] += 1
            if s.startswith("error") or s == "not_cif":
                print(ident, s, flush=True)
            if k % 250 == 0:
                print(f"{k}/{len(reps)} {dict(stat)} {time.time() - t0:.0f}s", flush=True)
    print(f"fetch {cohort}: {dict(stat)} of {len(reps)}")


# ---------------------------------------------------------------- parsing
def tokenize(line):
    out, i, n = [], 0, len(line)
    while i < n:
        c = line[i]
        if c.isspace():
            i += 1; continue
        if c in "'\"":
            j = i + 1
            while j < n and not (line[j] == c and (j + 1 == n or line[j + 1].isspace())):
                j += 1
            out.append(line[i + 1:j]); i = j + 1
        else:
            j = i
            while j < n and not line[j].isspace():
                j += 1
            out.append(line[i:j]); i = j
    return out


def atom_rows(text, all_models=False):
    lines, cols, rows, i = text.splitlines(), [], [], 0
    while i < len(lines):
        if lines[i].startswith("_atom_site."):
            while i < len(lines) and lines[i].startswith("_atom_site."):
                cols.append(lines[i].split(".", 1)[1].strip()); i += 1
            buf = []
            while i < len(lines) and not lines[i].startswith(("loop_", "_", "#")):
                buf += tokenize(lines[i])
                while len(buf) >= len(cols):
                    rows.append(dict(zip(cols, buf[:len(cols)]))); buf = buf[len(cols):]
                i += 1
            break
        i += 1
    if not rows:
        return []
    m1 = rows[0].get("pdbx_PDB_model_num", "1")
    return [r for r in rows if (all_models or r.get("pdbx_PDB_model_num", "1") == m1) and r.get("group_PDB") == "ATOM"]


def alt_rank(r):
    try:
        occ = float(r.get("occupancy", "1"))
    except ValueError:
        occ = 1.0
    a = r.get("label_alt_id", ".")
    a = "" if a in (".", "?") else a
    return (-occ, 0 if a == "A" else 1 if a == "" else 2, a)


def dihedral(p0, p1, p2, p3):
    b0 = [p0[k] - p1[k] for k in range(3)]; b1 = [p2[k] - p1[k] for k in range(3)]; b2 = [p3[k] - p2[k] for k in range(3)]
    nb1 = math.sqrt(sum(x * x for x in b1)); b1 = [x / nb1 for x in b1]
    dot = lambda a, b: sum(a[k] * b[k] for k in range(3))
    cross = lambda a, b: [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
    v = [b0[k] - dot(b0, b1) * b1[k] for k in range(3)]; w = [b2[k] - dot(b2, b1) * b1[k] for k in range(3)]
    return math.degrees(math.atan2(dot(cross(b1, v), w), dot(v, w)))


def dist(a, b):
    return math.sqrt(sum((a[k] - b[k]) ** 2 for k in range(3)))


def angle(a, b, c):
    u = [a[k] - b[k] for k in range(3)]; v = [c[k] - b[k] for k in range(3)]
    cu = sum(u[k] * v[k] for k in range(3)) / math.sqrt(sum(x * x for x in u) * sum(x * x for x in v))
    return math.degrees(math.acos(max(-1.0, min(1.0, cu))))


def residues(text, first_chain_only=True, all_models=False):
    """[(chain, resnum, resname, phi, psi, tau, bval_CA)] for standard residues with intact links."""
    best, order, names, chains = {}, defaultdict(list), {}, []
    for r in atom_rows(text, all_models):
        ch = r.get("label_asym_id") or r.get("auth_asym_id")
        if all_models:                                   # one chain per model: first chain of every model
            ch = ch + "|m" + r.get("pdbx_PDB_model_num", "1")
        if ch not in chains:
            chains.append(ch)
        key = (ch, r.get("auth_seq_id") or r.get("label_seq_id"), r.get("pdbx_PDB_ins_code", "?"))
        nm = r.get("label_atom_id") or r.get("auth_atom_id")
        if key not in names:
            names[key] = r.get("label_comp_id") or r.get("auth_comp_id"); order[ch].append(key)
        if nm in ("N", "CA", "C"):
            k2 = key + (nm,)
            if k2 not in best or alt_rank(r) < alt_rank(best[k2]):
                best[k2] = r
    if all_models and first_chain_only:
        c0 = chains[0].split("|m")[0]
        use = [c for c in chains if c.split("|m")[0] == c0]
    else:
        use = chains[:1] if first_chain_only else chains
    out = []
    for ch in use:
        P = {}
        for key in order[ch]:
            P[key] = {nm: (float(best[key + (nm,)]["Cartn_x"]), float(best[key + (nm,)]["Cartn_y"]), float(best[key + (nm,)]["Cartn_z"]))
                      for nm in ("N", "CA", "C") if key + (nm,) in best}
            ca = best.get(key + ("CA",))
            P[key]["_b"] = float(ca["B_iso_or_equiv"]) if ca is not None and ca.get("B_iso_or_equiv") not in (None, "?", ".") else float("nan")
        keys, rows = order[ch], []
        for j in range(1, len(keys) - 1):
            a, b, c = P[keys[j - 1]], P[keys[j]], P[keys[j + 1]]
            if names[keys[j]] not in STD or not all(k in b for k in ("N", "CA", "C")) or "C" not in a or "N" not in c:
                continue
            if dist(a["C"], b["N"]) > 2.5 or dist(b["C"], c["N"]) > 2.5:
                continue
            rows.append((ch, keys[j][1], names[keys[j]], dihedral(a["C"], b["N"], b["CA"], b["C"]),
                         dihedral(b["N"], b["CA"], b["C"], c["N"]), angle(b["N"], b["CA"], b["C"]), b["_b"]))
        if len(rows) >= 10:
            out += rows
    return out


# ---------------------------------------------------------------- support table (phi/psi only)
def wrap(x):
    return (x + 180.0) % 360.0 - 180.0


def support(rows, plddt_cut=None):
    cnt, units = defaultdict(int), defaultdict(set)
    for unit, entry, ent, ch, rn, name, phi, psi, tau, b in rows:
        if name != "ALA" or (plddt_cut is not None and not b > plddt_cut):
            continue
        for reg, (p0, s0) in CENTERS.items():
            for cp, cs in CORNERS:
                if -5 <= wrap(phi - (p0 + cp)) < 5 and -5 <= wrap(psi - (s0 + cs)) < 5:
                    cnt[(reg, cp, cs)] += 1; units[(reg, cp, cs)].add(unit)
    res = {}
    for reg in CENTERS:
        cells = [(cnt[(reg, cp, cs)], len(units[(reg, cp, cs)])) for cp, cs in CORNERS]
        ok = all(n >= MIN_RES and u >= MIN_UNITS for n, u in cells)
        res[reg] = dict(corners=cells, weakest_res=min(n for n, _ in cells), weakest_units=min(u for _, u in cells), PASS=ok)
        print(f"  {reg:5s} corners (residues, units) {cells}  -> {'PASS' if ok else 'FAIL'}")
    return res


def write_rows(out, cohort, rows):
    fn = os.path.join(out, cohort, "residues.csv.gz")
    with gzip.open(fn, "wt", newline="") as f:
        w = csv.writer(f); w.writerow(["unit", "entry", "entity", "chain", "resnum", "resname", "phi", "psi", "tau", "bval"])
        for r in rows:
            w.writerow(list(r[:6]) + [f"{x:.4f}" for x in r[6:9]] + [f"{r[9]:.2f}"])
    return fn


def do_extract(cohort, out):
    units = list(csv.DictReader(open(os.path.join(out, cohort, "units.csv"))))
    allm = cohort == "nmrall"
    rows, drop = [], defaultdict(int)
    for k, u in enumerate(units, 1):
        entry, ent = u["rep_entity"].split("_")
        fn = os.path.join(out, cohort, "cif", f"{entry}_{ent}.cif.gz")
        if not os.path.exists(fn):
            drop["not_fetched"] += 1; continue
        try:
            rr = residues(gzip.open(fn, "rt", errors="replace").read(), all_models=allm)
        except Exception as e:
            drop["parse_error"] += 1; continue
        if not rr:
            drop["no_residues_after_rules"] += 1; continue
        rows += [(u["unit"], entry, ent) + r for r in rr]
        if k % 1000 == 0:
            print(f"{k}/{len(units)} units, {len(rows)} residues", flush=True)
    fn = write_rows(out, cohort, rows)
    used = len({r[0] for r in rows})
    print(f"\n{cohort}: units listed {len(units)} = used {used} + dropped {sum(drop.values())} {dict(drop)}; residues {len(rows)} -> {fn}")
    print(f"alanine support ({MIN_RES} residues and {MIN_UNITS} units per corner):")
    s = support(rows)
    json.dump(dict(cohort=cohort, units_listed=len(units), units_used=used, dropped=drop, residues=len(rows), support=s),
              open(os.path.join(out, cohort, "SUMMARY.json"), "w"), indent=1, default=str)


def do_afdb(tarpath, out):
    os.makedirs(os.path.join(out, "afdb"), exist_ok=True)
    rows, n_files, drop, t0 = [], 0, defaultdict(int), time.time()
    with tarfile.open(tarpath, "r|") as tf:                 # stream; no extraction to disk
        for m in tf:
            if not (m.isfile() and m.name.endswith(".cif.gz")):
                continue
            n_files += 1
            base = os.path.basename(m.name)                 # AF-<UniProt>-F<n>-model_v6.cif.gz
            parts = base.split("-")
            acc, frag = parts[1], parts[2]
            try:
                text = gzip.decompress(tf.extractfile(m).read()).decode("utf-8", "replace")
                rr = residues(text)
            except Exception:
                drop["parse_error"] += 1; continue
            rr = [r for r in rr if r[6] > 70]
            if not rr:
                drop["no_residue_plddt_gt70"] += 1; continue
            rows += [(acc, f"AF-{acc}-{frag}", frag) + r for r in rr]
            if n_files % 2000 == 0:
                print(f"{n_files} models, {len(rows)} residues, {time.time() - t0:.0f}s", flush=True)
    fn = write_rows(out, "afdb", rows)
    used = len({r[0] for r in rows})
    print(f"\nafdb: model files {n_files}; UniProt units used {used}; dropped files {dict(drop)}; residues (pLDDT > 70) {len(rows)} -> {fn}")
    sup = {}
    for cut in (90, 70):
        print(f"alanine support, pLDDT > {cut}:"); sup[cut] = support(rows, cut)
    json.dump(dict(cohort="afdb", model_files=n_files, units_used=used, dropped=drop, residues=len(rows),
                   support_90=sup[90], support_70=sup[70]), open(os.path.join(out, "afdb", "SUMMARY.json"), "w"), indent=1, default=str)


if __name__ == "__main__":
    stage = sys.argv[1]
    if stage == "afdb":
        do_afdb(sys.argv[2], sys.argv[3])
    else:
        {"list": do_list, "fetch": do_fetch, "extract": do_extract}[stage](sys.argv[2], sys.argv[3])
