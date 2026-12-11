#!/usr/bin/env python3
"""TC-S15a redundancy step (the cohort spec requires redundancy control; the first amyloid count omitted it).
For every PRIMARY fibril entry, map each author chain to its protein identity:
  UniProt accession(s) from _struct_ref (db_name UNP) via _struct_ref_seq.pdbx_strand_id; if none, the entity's canonical
  one-letter sequence (_entity_poly.pdbx_seq_one_letter_code_can) via _entity_poly.pdbx_strand_id.
Rule fixed before any protein count was seen (01 Dec 2026): unit of independence = protein (accession, else exact sequence);
beta corner support needs >= 50 dedup residues and >= 20 distinct proteins; bootstrap resamples proteins.
Usage: python -I r22_amyloid_proteins.py OUTDIR  -> OUTDIR/amyloid_chain_protein.csv (upload with amyloid_beta_windows_tau.csv)
Self-contained (standard library only).
"""
import csv, gzip, os, sys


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


def category(lines, cat):
    """Rows of an mmCIF category (loop or key-value form) as list of dicts; handles ;-delimited text fields."""
    pre = "_" + cat + "."
    for i, l in enumerate(lines):
        if l.startswith(pre):
            break
    else:
        return []
    looped = i > 0 and lines[i - 1].strip() == "loop_"
    cols, vals, j = [], [], i
    if not looped:
        d = {}
        while j < len(lines) and lines[j].startswith(pre):
            parts = lines[j].split(None, 1); key = parts[0][len(pre):]
            if len(parts) > 1:
                d[key] = tokenize(parts[1])[0] if tokenize(parts[1]) else ""
                j += 1
            else:
                j += 1
                if j < len(lines) and lines[j].startswith(";"):
                    txt = [lines[j][1:]]; j += 1
                    while j < len(lines) and not lines[j].startswith(";"):
                        txt.append(lines[j]); j += 1
                    j += 1; d[key] = "".join(t.strip() for t in txt)
                elif j < len(lines):
                    d[key] = (tokenize(lines[j]) or [""])[0]; j += 1
        return [d]
    while j < len(lines) and lines[j].startswith(pre):
        cols.append(lines[j].strip()[len(pre):]); j += 1
    while j < len(lines) and not lines[j].startswith(("loop_", "_", "#")):
        if lines[j].startswith(";"):
            txt = [lines[j][1:]]; j += 1
            while j < len(lines) and not lines[j].startswith(";"):
                txt.append(lines[j]); j += 1
            vals.append("".join(t.strip() for t in txt)); j += 1
        else:
            vals += tokenize(lines[j]); j += 1
    return [dict(zip(cols, vals[k:k + len(cols)])) for k in range(0, len(vals) - len(cols) + 1, len(cols))]


def chain_proteins(path):
    with gzip.open(path, "rt", errors="replace") as f:
        lines = []
        for l in f:
            if l.startswith("_atom_site."):
                break
            lines.append(l.rstrip("\n"))
    acc = {r.get("id"): r.get("pdbx_db_accession") for r in category(lines, "struct_ref") if r.get("db_name") == "UNP"}
    out = {}
    for r in category(lines, "struct_ref_seq"):
        a = acc.get(r.get("ref_id"))
        if a and r.get("pdbx_strand_id"):
            out.setdefault(r["pdbx_strand_id"], set()).add(a)
    for r in category(lines, "entity_poly"):
        seq = (r.get("pdbx_seq_one_letter_code_can") or "").replace(" ", "")
        for ch in (r.get("pdbx_strand_id") or "").split(","):
            ch = ch.strip()
            if ch and ch not in out and seq:
                out[ch] = {"SEQ:" + seq}
    return out


def main():
    out = sys.argv[1]
    prim = [r["pdb_id"] for r in csv.DictReader(open(os.path.join(out, "entry_headers.csv")))
            if "FIBRIL" in r["pdbx_keywords"] or "AMYLOID" in r["pdbx_keywords"]]
    rows, nacc, nseq = [], 0, 0
    for pid in prim:
        for ch, ids in chain_proteins(os.path.join(out, "cif", pid + ".cif.gz")).items():
            pidn = "|".join(sorted(ids))
            nacc += pidn[:4] != "SEQ:"; nseq += pidn[:4] == "SEQ:"
            rows.append((pid, ch, pidn))
    fn = os.path.join(out, "amyloid_chain_protein.csv")
    with open(fn, "w", newline="") as f:
        w = csv.writer(f); w.writerow(["pdb_id", "chain", "protein"]); w.writerows(rows)
    print(f"entries {len(prim)}; chains mapped {len(rows)} ({nacc} by UniProt, {nseq} by sequence); "
          f"distinct proteins {len({r[2] for r in rows})} -> {fn}")


if __name__ == "__main__":
    main()
