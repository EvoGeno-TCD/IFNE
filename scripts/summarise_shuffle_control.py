#!/usr/bin/env python3
"""
Compare real motif prevalence with the shuffled-sequence null.

Inputs are the combined FIMO tables written by combine_fimo_all_hits.py, one
for the real promoters and one for the shuffled promoters (species labels of
the form <species>-s001). Both must be made with the same thresholds.

For each motif it reports:
  observed_prevalence  proportion of species with >=1 significant hit
  expected_prevalence  the same proportion in shuffled sequences
                       (mean over species of the fraction of shuffles with a hit)
  fold_enrichment      observed / expected
  null_p95             95th percentile of prevalence across shuffle replicates
  human_hits           number of hits in the human sequence
  human_p              fraction of human shuffles with at least that many hits

Note: shuffles of different species are independent, real promoters are not
(shared ancestry). So null_p95 shows how often a motif arises by chance in a
sequence of this composition; it is not a test of conservation across species.

Usage (from scripts/):
  python summarise_shuffle_control.py \
      --real-fimo ../analysis/tables/IFNE_fimo_combined.tsv \
      --null-fimo ../analysis/tables/IFNE_shuffle_fimo_combined.tsv \
      --keep-species ../analysis/qc/ifne_final.kept.txt \
      --n-shuffles 100 \
      --out ../analysis/tables/IFNE_shuffle_control.tsv
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from make_promoter_figure import (DEFAULT_MOTIFS, dedupe_hits,
                                  load_species_list, read_fimo_table)


def load_hits(path):
    try:
        return dedupe_hits(read_fimo_table(path, no_filter=True))
    except pd.errors.EmptyDataError:
        return pd.DataFrame(columns=["species", "motif", "start", "end", "p"])


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--real-fimo", required=True)
    ap.add_argument("--null-fimo", required=True)
    ap.add_argument("--keep-species", required=True)
    ap.add_argument("--n-shuffles", type=int, required=True)
    ap.add_argument("--motifs", nargs="+", default=DEFAULT_MOTIFS)
    ap.add_argument("--human", default="hg38")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    species = sorted(load_species_list(a.keep_species))
    n_sp, n_rep = len(species), a.n_shuffles

    real = load_hits(a.real_fimo)
    real = real[real["species"].isin(species)]

    null = load_hits(a.null_fimo)
    parts = null["species"].str.rsplit("-s", n=1, expand=True)
    if len(null):
        null = null.assign(base=parts[0], rep=parts[1].astype(int))
        null = null[null["base"].isin(species)]
        found = null["rep"].max()
        if found > n_rep:
            raise SystemExit(f"Null table has replicate {found} but --n-shuffles is {n_rep}")
    else:
        null = null.assign(base=[], rep=[])

    rows = []
    for motif in a.motifs:
        r = real[real["motif"] == motif]
        z = null[null["motif"] == motif]

        observed = r["species"].nunique() / n_sp

        # species x replicate: does the shuffled sequence have >=1 hit?
        has = np.zeros((n_sp, n_rep), dtype=bool)
        idx = {s: i for i, s in enumerate(species)}
        for s, rep in z[["base", "rep"]].drop_duplicates().itertuples(index=False):
            has[idx[s], rep - 1] = True
        expected = has.mean()
        rep_prev = has.mean(axis=0)            # prevalence in each replicate

        hum_obs = int((r["species"] == a.human).sum())
        if a.human in idx:
            counts = np.zeros(n_rep, dtype=int)
            zh = z[z["base"] == a.human]
            for rep, n in zh.groupby("rep").size().items():
                counts[rep - 1] = n
            human_p = (1 + (counts >= hum_obs).sum()) / (n_rep + 1) if hum_obs else np.nan
        else:
            human_p = np.nan

        rows.append({
            "motif": motif,
            "n_species": n_sp,
            "observed_prevalence": round(observed, 3),
            "expected_prevalence": round(float(expected), 3),
            "fold_enrichment": (round(observed / expected, 2) if expected > 0
                                else (np.inf if observed > 0 else np.nan)),
            "null_p95": round(float(np.percentile(rep_prev, 95)), 3),
            "null_max": round(float(rep_prev.max()), 3),
            "human_hits": hum_obs,
            "human_p": round(float(human_p), 4) if not np.isnan(human_p) else np.nan,
        })

    out = pd.DataFrame(rows)
    op = Path(a.out).expanduser().resolve()
    op.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(op, sep="\t", index=False)
    print(out.to_string(index=False))
    print(f"\nWrote: {op}")


if __name__ == "__main__":
    main()
