#!/usr/bin/env python3
"""
Quantify motif redundancy: how often does a TF's predicted site coincide with
a site predicted for a different TF?

Input is a combined FIMO table from combine_fimo_all_hits.py. For each TF,
overlapping hits (either strand, JASPAR or HOCOMOCO) are first merged into
sites. Two sites from different TFs in the same species count as shared when
they overlap by at least --min-frac of the shorter site (default 0.5).

Per-TF output (<out>):
  n_sites        predicted sites across all species
  pct_shared     % of those sites that coincide with a site of another TF
  top_partner    the other TF sharing most sites
  pct_with_top   % of sites shared with that TF

Pairwise output (<out stem>_pairwise.tsv): row TF, column TF, % of the row
TF's sites that coincide with the column TF's.

Usage (from scripts/):
  python motif_overlap.py \
      --fimo ../analysis/tables/IFNE_fimo_combined.tsv \
      --keep-species ../analysis/qc/ifne_final.kept.txt \
      --out ../analysis/tables/IFNE_motif_overlap.tsv
"""
import argparse
from pathlib import Path

import pandas as pd

from make_promoter_figure import (DEFAULT_MOTIFS, dedupe_hits,
                                  load_species_list, read_fimo_table)


def merge_sites(intervals):
    """Merge overlapping (start, end) intervals; 1-based inclusive."""
    out = []
    for s, e in sorted(intervals):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return [tuple(x) for x in out]


def shared(a, b, min_frac):
    ov = min(a[1], b[1]) - max(a[0], b[0]) + 1
    shorter = min(a[1] - a[0], b[1] - b[0]) + 1
    return ov >= min_frac * shorter


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fimo", required=True)
    ap.add_argument("--keep-species", default=None)
    ap.add_argument("--motifs", nargs="+", default=DEFAULT_MOTIFS)
    ap.add_argument("--min-frac", type=float, default=0.5)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    hits = dedupe_hits(read_fimo_table(a.fimo, no_filter=True))
    hits = hits[hits["motif"].isin(a.motifs)].dropna(subset=["start", "end"])
    if a.keep_species:
        hits = hits[hits["species"].isin(load_species_list(a.keep_species))]

    # sites[tf][species] = merged intervals
    sites = {m: {} for m in a.motifs}
    for (sp, m), g in hits.groupby(["species", "motif"]):
        sites[m][sp] = merge_sites(zip(g["start"].astype(int), g["end"].astype(int)))

    n_sites = {m: sum(len(v) for v in sites[m].values()) for m in a.motifs}
    pair = pd.DataFrame(0.0, index=a.motifs, columns=a.motifs)
    rows = []
    for m in a.motifs:
        any_shared = 0
        with_partner = {o: 0 for o in a.motifs if o != m}
        for sp, ivs in sites[m].items():
            for iv in ivs:
                hit_any = False
                for o in with_partner:
                    if any(shared(iv, jv, a.min_frac) for jv in sites[o].get(sp, [])):
                        with_partner[o] += 1
                        hit_any = True
                any_shared += hit_any
        n = n_sites[m]
        for o, k in with_partner.items():
            pair.loc[m, o] = round(100 * k / n, 1) if n else float("nan")
        pair.loc[m, m] = float("nan")
        top = max(with_partner, key=with_partner.get) if n and any_shared else ""
        rows.append({
            "motif": m,
            "n_sites": n,
            "pct_shared": round(100 * any_shared / n, 1) if n else float("nan"),
            "top_partner": top,
            "pct_with_top": round(100 * with_partner[top] / n, 1) if top else float("nan"),
        })

    out = pd.DataFrame(rows)
    op = Path(a.out).expanduser().resolve()
    op.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(op, sep="\t", index=False)
    pp = op.with_name(op.stem + "_pairwise.tsv")
    pair.to_csv(pp, sep="\t")
    print(out.to_string(index=False))
    print(f"\nWrote: {op}\nWrote: {pp}")


if __name__ == "__main__":
    main()
