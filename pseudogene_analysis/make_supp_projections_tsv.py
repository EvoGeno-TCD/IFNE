#!/usr/bin/env python3
"""
Combine TOGA2 IFNE projection tables into one supplementary TSV, unchanged.

- Keeps TOGA2's columns and values exactly as downloaded.
- Removes only download artefacts: '==> file <==' separators, blank lines,
  repeated header rows and exact duplicate rows.
- Files listed after the first replace the first file's rows for the same
  assembly (used for re-pulled records, e.g. HLmusMusc41, eleEdw1).
- The 'HL' prefix that TOGA2 adds to some assembly names in single-assembly
  downloads (HLmusMusc41) is removed so names match the rest of the table;
  use --keep-hl-prefix to leave it.
- Rows sorted by assembly, then projection name.

Usage
  Run in the folder holding the TOGA2 .tsv files (all *.tsv there are used):
    python3 make_supp_projections_tsv.py
  or name the files explicitly:
    python3 make_supp_projections_tsv.py a_ifne.tsv musMusc41.tsv -o out.tsv

  When several files contain the same assembly, the most recently modified
  file wins (with named files: the later one on the command line).
"""
import argparse, csv, glob, os, re, sys

def read(path):
    header, rows = None, []
    with open(path, newline="") as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if not line.strip() or line.startswith("==>"):
                continue
            f = line.split("\t")
            if f[0] == "species":
                header = header or f
            else:
                rows.append(f)
    return header, rows

ap = argparse.ArgumentParser()
ap.add_argument("tsv", nargs="*")
ap.add_argument("-o", "--out", default="Supplementary_Data_S1_IFNE_TOGA2.tsv")
ap.add_argument("--keep-hl-prefix", action="store_true")
a = ap.parse_args()
if not a.tsv:
    out_abs = os.path.abspath(a.out)
    a.tsv = sorted((p for p in glob.glob("*.tsv") if os.path.abspath(p) != out_abs),
                   key=os.path.getmtime)
    if not a.tsv:
        sys.exit("no .tsv files in this folder")
    print(f"using {len(a.tsv)} .tsv files from {os.getcwd()}")

fix = (lambda s: s) if a.keep_hl_prefix else (lambda s: re.sub(r"^HL(?=[a-z]{3}[A-Z])", "", s))
header, rows = None, []
for p in a.tsv:
    h, r = read(p)
    if h is None:
        print(f"skipping {p}: no TOGA2 header row"); continue
    if header is None:
        header = h
    elif h != header:
        sys.exit(f"{p}: columns differ from {a.tsv[0]}")
    for f in r:
        f[0] = fix(f[0])
    new = {f[0] for f in r}
    old = {}
    for f in rows:
        if f[0] in new:
            old.setdefault(f[0], set()).add(tuple(f))
    newsets = {}
    for f in r:
        newsets.setdefault(f[0], set()).add(tuple(f))
    changed = sorted(k for k in old if old[k] != newsets[k])
    if changed:
        print(f"{p}: replaces earlier records for {', '.join(changed)}")
    rows = [f for f in rows if f[0] not in new]
    rows += r

seen, out = set(), []
for f in rows:
    f = f[:len(header)] + [""] * (len(header) - len(f))
    k = tuple(f)
    if k not in seen:
        seen.add(k); out.append(f)
out.sort(key=lambda f: (f[0], f[4]))

with open(a.out, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE, escapechar="\\")
    w.writerow(header); w.writerows(out)
print(f"{len(out)} projections from {len({f[0] for f in out})} assemblies -> {a.out}")
