#!/usr/bin/env python3
"""
Crop a UCSC MAF to a window defined in reference (hg38) coordinates.

The window can be given directly:
    --start 21481594 --end 21482813            (1-based, inclusive, as in the UCSC position box)
or relative to a gene, which is the recommended way:
    --tss 21482313 --start-codon 21481694 --strand - --upstream 500 --downstream 100
    -> from 500 bp upstream of the TSS to 100 bp past the first base of the start codon.

Every alignment row is cut at the same columns and its start/size are updated,
so the output is a valid MAF that the existing scripts read unchanged.
Rows left with no bases, and 'i', 'e', 'q' annotation lines, are dropped.

Usage (from scripts/):
  python trim_maf.py \
      --maf ../data/mafs/IFNE_hg38_UCSC100Vert_multiz100way.maf \
      --tss 21482313 --start-codon 21481694 --strand - \
      --upstream 500 --downstream 100 \
      --out ../analysis/maf_trimmed/IFNE.maf
"""
import argparse
from pathlib import Path


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--maf", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--ref-species", default="hg38")
    ap.add_argument("--start", type=int, help="Window start, 1-based inclusive.")
    ap.add_argument("--end", type=int, help="Window end, 1-based inclusive.")
    ap.add_argument("--tss", type=int, help="TSS position, 1-based.")
    ap.add_argument("--start-codon", type=int, help="First base of the start codon, 1-based.")
    ap.add_argument("--strand", choices=["+", "-"], help="Gene strand.")
    ap.add_argument("--upstream", type=int, default=500, help="bp upstream of the TSS.")
    ap.add_argument("--downstream", type=int, default=100, help="bp past the start codon.")
    return ap.parse_args()


def window(a):
    if a.start is not None or a.end is not None:
        if a.start is None or a.end is None:
            raise SystemExit("Give both --start and --end.")
        return a.start, a.end
    if None in (a.tss, a.start_codon, a.strand):
        raise SystemExit("Give --start/--end, or --tss, --start-codon and --strand.")
    if a.strand == "+":
        return a.tss - a.upstream, a.start_codon + a.downstream
    return a.start_codon - a.downstream, a.tss + a.upstream


def flush(block, lo, hi, ref, out):
    """Write the part of one block that falls inside [lo, hi] (1-based inclusive)."""
    refrow = next((r for r in block if r[0].split(".")[0] == ref), None)
    if refrow is None:
        return 0
    if refrow[3] != "+":
        raise SystemExit("Reference rows must be on the + strand (UCSC default).")
    pos = refrow[1]                       # 0-based start
    first = last = None
    for i, c in enumerate(refrow[5]):
        if c != "-":
            pos += 1                      # 1-based position of this base
            if lo <= pos <= hi:
                if first is None:
                    first = i
                last = i
    if first is None:
        return 0
    rows = []
    for src, start, size, strand, srcsize, text in block:
        before = sum(1 for c in text[:first] if c != "-")
        piece = text[first:last + 1]
        n = sum(1 for c in piece if c != "-")
        if n == 0:
            continue
        rows.append((src, start + before, n, strand, srcsize, piece))
    if not rows:
        return 0
    w_src = max(len(r[0]) for r in rows)
    out.write("a\n")
    for src, start, n, strand, srcsize, piece in rows:
        out.write(f"s {src:<{w_src}} {start:>12} {n:>6} {strand} {srcsize:>12} {piece}\n")
    out.write("\n")
    return sum(1 for c in rows[0][5] if c != "-") if rows[0][0].split(".")[0] == ref else 0


def main():
    a = parse_args()
    lo, hi = window(a)
    if lo > hi:
        raise SystemExit(f"Empty window: {lo}-{hi}")
    op = Path(a.out).expanduser().resolve()
    op.parent.mkdir(parents=True, exist_ok=True)

    kept = 0
    block = []
    with open(a.maf) as fh, open(op, "w") as out:
        out.write("##maf version=1\n")
        out.write(f"# trimmed to {a.ref_species} {lo}-{hi} (1-based inclusive) from {Path(a.maf).name}\n\n")
        for line in fh:
            if line.startswith("a"):
                if block:
                    kept += flush(block, lo, hi, a.ref_species, out)
                block = []
            elif line.startswith("s "):
                p = line.split()
                block.append((p[1], int(p[2]), int(p[3]), p[4], int(p[5]), p[6]))
        if block:
            kept += flush(block, lo, hi, a.ref_species, out)

    want = hi - lo + 1
    print(f"Window {a.ref_species} {lo}-{hi} ({want} bp); reference bases written: {kept}")
    if kept != want:
        print(f"WARNING: the input MAF covers only {kept} of {want} bp of this window.")
    print(f"Wrote: {op}")


if __name__ == "__main__":
    main()
