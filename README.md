# IFNE promoter motif conservation analysis

Comparative analysis of predicted transcription-factor motifs in orthologous *IFNE*, *IFNA1* and *IFNB* promoter regions across eutherian mammals.

The workflow uses hg38-anchored UCSC Multiz MAF alignments, removes poorly aligned or structurally problematic taxa, scans retained promoter sequences with FIMO, and generates comparative motif prevalence and positional-conservation plots.

## Pipeline

Run the steps below separately for *IFNE*, *IFNA1* and *IFNB*. All commands below should be run from the scripts/ directory.

Before running the pipeline, ensure data/maf/ contains IFNE, IFNA1 and IFNB MAF files, data/trees/ contains the species tree and UCSC genome metadata JSON, and motifs/jaspar/ and motifs/hocomoco/ contain the MEME-format motif files. Generated QC, FASTA, FIMO and table outputs are written under analysis/.

### 1. MAF sanity check

```bash
python maf_check.py ../data/maf/IFNE_100way_vertebrates_hg38.maf \
  --tsv-out ../analysis/qc/IFNE_maf_sanity.tsv
```

Repeat for IFNA1 and IFNB.

`FAIL` taxa are removed downstream. `WARN` taxa are retained.

---

### 2. Promoter alignment QC

```bash
python maf_qc.py \
  --maf ../data/maf/IFNE_100way_vertebrates_hg38.maf \
  --out-prefix ../analysis/qc/ifne_promoter_qc \
  --write-aligned-fasta
```

Current exclusion criteria:

- coverage versus hg38 < 0.50
- N fraction > 0.10
- callable-window fraction < 0.30

Long gaps are recorded but do not automatically cause exclusion.

Repeat for IFNA1 and IFNB.

---

### 3. Build the final species list

The final list contains:

```text
QC-passing species
∩ eutherian mammals
− MAF sanity-check FAIL taxa
```

For IFNE:

```bash
python build_final_keep.py \
  --qc-kept ../analysis/qc/ifne_promoter_qc.kept.txt \
  --keep-list ../config/eutherian_species_hg38_100way.txt \
  --sanity-tsv ../analysis/qc/IFNE_maf_sanity.tsv \
  --out ../analysis/qc/ifne_final.kept.txt
```

Repeat for IFNA1 and IFNB using their corresponding QC and sanity-check files.

---

### 4. Extract promoter FASTAs

```bash
python parse_maf.py \
  -i ../data/maf/IFNE_100way_vertebrates_hg38.maf \
  -o ../analysis/fasta/IFNE \
  --keep-species ../analysis/qc/ifne_final.kept.txt
```

Repeat for IFNA1 and IFNB.

`parse_maf.py` deletes and recreates the output directory before writing FASTAs, so old excluded species cannot remain from previous runs.

---

### 5. Run FIMO

Motif files are stored under:

```text
motifs/jaspar/
motifs/hocomoco/
```

Run:

```bash
bash scan_all_filtered.sh \
  ../analysis/fasta/IFNE \
  ../analysis/fimo_out/IFNE
```

Repeat for IFNA1 and IFNB.

Use the same motif set and FIMO settings for all three promoters.

---

### 6. Combine significant FIMO hits

```bash
python combine_fimo_all_hits.py \
  --fimo-dir ../analysis/fimo_out/IFNE \
  --out ../analysis/tables/IFNE_fimo_combined.tsv \
  --config ../config/config.yaml
```

Repeat for IFNA1 and IFNB.

This script:

- uses FIMO's own p- and q-values;
- applies the thresholds defined in `config/config.yaml`;
- retains all significant positional hits;
- removes only exact duplicate calls.

Current main significance threshold:

```text
q <= 0.05
```

---

### 7. Comparative IFN figure

```bash
python make_promoter_figure.py \
  --config ../config/config.yaml \
  --ifne-maf ../data/maf/IFNE_100way_vertebrates_hg38.maf \
  --ifne-fimo ../analysis/tables/IFNE_fimo_combined.tsv \
  --ifne-keep-species ../analysis/qc/ifne_final.kept.txt \
  --ifna-maf ../data/maf/IFNA1_100way_vertebrates_hg38.maf \
  --ifna-fimo ../analysis/tables/IFNA1_fimo_combined.tsv \
  --ifna-keep-species ../analysis/qc/ifna_final.kept.txt \
  --ifnb-maf ../data/maf/IFNB_100way_vertebrates_hg38.maf \
  --ifnb-fimo ../analysis/tables/IFNB_fimo_combined.tsv \
  --ifnb-keep-species ../analysis/qc/ifnb_final.kept.txt \
  --tree ../data/trees/hg38_100way.nh \
  --ucsc-json ../data/trees/ucsc_genomes_official.json \
  --out-prefix ../analysis/figures/IFNE_promoter_figure
```

### 8. Motif redundancy (shared sites)

Similar motifs (for example ELF1, ELF3, ELF5 and ETS1, or PGR and AR) can score at the same site. Here we test how often that happens.

```bash
python motif_overlap.py \
  --fimo ../analysis/tables/IFNE_fimo_combined.tsv \
  --keep-species ../analysis/qc/ifne_final.kept.txt \
  --out ../analysis/tables/IFNE_motif_overlap.tsv
```

Repeated for IFNA1 and IFNB.

For each TF, overlapping hits (either strand, either database) are first merged into sites. A site is counted as shared when it overlaps a site of another TF in the same species by at least half the length of the shorter site (`--min-frac`, default 0.5).

Outputs:

- `IFNE_motif_overlap.tsv`: per TF, the number of sites (`n_sites`), percentage shared with any other TF (`pct_shared`), TF sharing most sites (`top_partner`) and percentage shared with it (`pct_with_top`).
- `IFNE_motif_overlap_pairwise.tsv`: for each row TF, the percentage of its sites shared with each column TF. This table is not symmetric.

---

### 9. Shuffled-sequence control (chance rate)

This step estimates how often each motif is found by chance in sequence with the same composition as the real promoters.

```bash
# a) shuffle each species' promoter 100 times
python make_shuffled_fastas.py \
  --fasta-dir ../analysis/fasta/IFNE \
  --out-dir ../analysis/shuffle/IFNE/fasta \
  --n 100 --seed 1

# b) scan the shuffles (last argument = number of parallel jobs)
bash scan_shuffled.sh \
  ../analysis/fasta/IFNE \
  ../analysis/shuffle/IFNE/fasta \
  ../analysis/shuffle/IFNE/fimo_out 8

# c) combine, with the same thresholds as the real scan
python combine_fimo_all_hits.py \
  --fimo-dir ../analysis/shuffle/IFNE/fimo_out \
  --out ../analysis/tables/IFNE_shuffle_fimo_combined.tsv \
  --config ../config/config.yaml

# d) compare real and shuffled
python summarise_shuffle_control.py \
  --real-fimo ../analysis/tables/IFNE_fimo_combined.tsv \
  --null-fimo ../analysis/tables/IFNE_shuffle_fimo_combined.tsv \
  --keep-species ../analysis/qc/ifne_final.kept.txt \
  --n-shuffles 100 \
  --out ../analysis/tables/IFNE_shuffle_control.tsv
```

Repeated for IFNA1 and IFNB.

- Each shuffle keeps the exact dinucleotide counts of the original sequence (Altschul and Erickson 1985); length, base composition and first-order background are unchanged.
- Shuffles are scanned through `run_fimo.sh`, one motif file against one sequence, with each species' real background file. The FIMO call and thresholds are therefore identical to the real scan.
- With 100 shuffles this is a large number of short FIMO runs per gene. Users can use `--n 20` for a quick first look.

Columns of `IFNE_shuffle_control.tsv`:

| Column | Meaning |
|---|---|
| `observed_prevalence` | proportion of species with at least one significant hit |
| `expected_prevalence` | the same proportion in shuffled sequences (the chance rate) |
| `fold_enrichment` | observed / expected |
| `null_p95`, `null_max` | 95th percentile and maximum of prevalence across shuffle replicates |
| `human_hits` | number of hits in the human sequence |
| `human_p` | fraction of human shuffles with at least that many hits |

## Notes

Promoter coordinates are defined relative to the human hg38 interval and compared across homologous Multiz alignment positions. Motif hits represent **predicted cis-regulatory motifs**, not demonstrated transcription-factor binding.


*Last updated: 2026-11-19*
