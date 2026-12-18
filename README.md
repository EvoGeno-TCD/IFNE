# IFN promoter motif conservation analysis

Comparative analysis of predicted transcription-factor motifs in orthologous *IFNE*, *IFNA1*, *IFNB1* and *IFNK* promoter regions across eutherian mammals.

The workflow uses hg38-anchored UCSC Multiz MAF alignments, trims them to a common promoter window, removes poorly aligned or structurally problematic taxa, scans retained promoter sequences with FIMO, and generates comparative motif prevalence and positional-conservation plots.

## Inputs

All commands below should be run from the `scripts/` directory. Generated files are written under `analysis/`.

- `data/mafs/` — one Multiz 100-way MAF per gene (UCSC Table Browser, hg38, table `multiz100way`), covering 1,000 bp upstream of the TSS to 100 bp past the start codon.
- `data/trees/` — the species tree and UCSC genome metadata JSON.
- `data/motifs/jaspar/` and `data/motifs/hocomoco/` — MEME-format motif files.

Gene coordinates (hg38, MANE Select transcripts; positions are 1-based):

| Gene | Strand | TSS | Start codon | MAF file |
|---|---|---|---|---|
| *IFNE* | − | 21482313 | 21481694 | `IFNE_hg38_UCSC100Vert_multiz100way.maf` |
| *IFNA1* | + | 21440439 | 21440508 | `IFNA1_hg38_UCSC100Vert_multiz100way.maf` |
| *IFNB1* | − | 21077942 | 21077869 | `IFNB1_hg38_UCSC100Vert_multiz100way.maf` |
| *IFNK* | + | 27524290 | 27524337 | `IFNK_hg38_UCSC100Vert_multiz100way.maf` |

## Promoter window

The analysed window runs from **300 bp upstream of the TSS to 100 bp downstream of the start codon**, in human coordinates, for every gene.

The upstream limit was set from the alignments. Upstream of about −300, the human *IFNA1* and *IFNB1* sequences consist of transposable-element insertions that do not align outside primates. With a −1000 limit, only 10 species (all primates) pass QC for *IFNE*, *IFNA1* and *IFNB1* together; with −300, 41 do, and a shorter window adds none.

## Pipeline

Run steps 1 to 6 and 8 to 9 separately for each gene. The examples show *IFNE*.

### 1. Trim the alignment to the promoter window

```bash
python trim_maf.py \
  --maf ../data/mafs/IFNE_hg38_UCSC100Vert_multiz100way.maf \
  --tss 21482313 --start-codon 21481694 --strand - \
  --upstream 300 --downstream 100 \
  --out ../analysis/maf_trimmed/IFNE.maf
```

Repeat for the other genes with the values in the table above. Every later step uses the trimmed file, so the window is defined in one place.

`trim_maf.py` cuts every alignment row at the same columns and updates its coordinates. It prints a warning if the input MAF does not cover the whole window.

---

### 2. MAF sanity check

```bash
python maf_check.py ../analysis/maf_trimmed/IFNE.maf \
  --tsv-out ../analysis/qc/IFNE_maf_sanity.tsv
```

`FAIL` taxa are removed downstream. `WARN` taxa are retained.

---

### 3. Promoter alignment QC

```bash
python maf_qc.py \
  --maf ../analysis/maf_trimmed/IFNE.maf \
  --out-prefix ../analysis/qc/ifne_promoter_qc \
  --write-aligned-fasta
```

Current exclusion criteria:

- coverage versus hg38 < 0.50
- N fraction > 0.10
- callable-window fraction < 0.30

Long gaps are recorded but do not automatically cause exclusion.

---

### 4. Build the final species list

The final list contains:

```text
QC-passing species
∩ eutherian mammals
− MAF sanity-check FAIL taxa
```

```bash
python build_final_keep.py \
  --qc-kept ../analysis/qc/ifne_promoter_qc.kept.txt \
  --keep-list ../config/eutherian_species_hg38_100way.txt \
  --sanity-tsv ../analysis/qc/IFNE_maf_sanity.tsv \
  --out ../analysis/qc/ifne_final.kept.txt
```

---

### 5. Extract promoter FASTAs

```bash
python parse_maf.py \
  -i ../analysis/maf_trimmed/IFNE.maf \
  -o ../analysis/fasta/IFNE \
  --keep-species ../analysis/qc/ifne_final.kept.txt
```

`parse_maf.py` deletes and recreates the output directory before writing FASTAs, so old excluded species cannot remain from previous runs.

---

### 6. Run FIMO and combine significant hits

```bash
bash scan_all_filtered.sh \
  ../analysis/fasta/IFNE \
  ../analysis/fimo_out/IFNE

python combine_fimo_all_hits.py \
  --fimo-dir ../analysis/fimo_out/IFNE \
  --out ../analysis/tables/IFNE_fimo_combined.tsv \
  --config ../config/config.yaml
```

`scan_all_filtered.sh` reads motifs from `data/motifs/jaspar/` and `data/motifs/hocomoco/`, and stops with an error if it finds none. Use the same motif set and FIMO settings for all genes.

`combine_fimo_all_hits.py`:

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
  --ifne-maf ../analysis/maf_trimmed/IFNE.maf \
  --ifne-fimo ../analysis/tables/IFNE_fimo_combined.tsv \
  --ifne-keep-species ../analysis/qc/ifne_final.kept.txt \
  --ifna-maf ../analysis/maf_trimmed/IFNA1.maf \
  --ifna-fimo ../analysis/tables/IFNA1_fimo_combined.tsv \
  --ifna-keep-species ../analysis/qc/ifna_final.kept.txt \
  --ifnb-maf ../analysis/maf_trimmed/IFNB1.maf \
  --ifnb-fimo ../analysis/tables/IFNB1_fimo_combined.tsv \
  --ifnb-keep-species ../analysis/qc/ifnb_final.kept.txt \
  --tree ../data/trees/hg38_100way.nh \
  --ucsc-json ../data/trees/ucsc_genomes_official.json \
  --ifne-tss 21482313 --ifne-strand - --ifne-start-codon 21481694 \
  --out-prefix ../analysis/figures/IFNE_promoter_figure
```

Figure contains:

- **Panel A:** motif prevalence across *IFNE*, *IFNA1* and *IFNB1*
- **Panel B:** phylogenetic motif presence/absence matrices
- **Panel C:** positional motif conservation within the *IFNE* promoter window

Panels A and B use species shared across all three final keep-lists. Panel C uses all species in the *IFNE* final keep-list.

With `--ifne-tss` and `--ifne-strand`, the panel C axis is labelled in human coordinates relative to the TSS and drawn with upstream on the left; the TSS and start codon are marked. Without them the axis shows alignment columns.

A retained species with no significant motif hit remains in the analysis and is scored as motif absence.

The figure script takes three genes. *IFNK* goes through steps 1 to 6, 8 and 9 and is reported from its tables.

---

### 8. Motif redundancy (shared sites)

Similar motifs (for example ELF1, ELF3, ELF5 and ETS1, or PGR and AR) can score at the same site. Here we test how often that happens.

```bash
python motif_overlap.py \
  --fimo ../analysis/tables/IFNE_fimo_combined.tsv \
  --keep-species ../analysis/qc/ifne_final.kept.txt \
  --out ../analysis/tables/IFNE_motif_overlap.tsv
```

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

The windows differ in length between genes (*IFNE* is longer because of its 619 bp 5′ UTR), so a longer window collects more chance hits. Compare genes on `fold_enrichment` or against `expected_prevalence`, not on raw prevalence alone.

Shuffles of different species are independent of each other, whereas real promoters share ancestry. This control shows whether a motif occurs more often than expected by chance in sequence of this composition; it is not a test of conservation across species.

## Notes

Promoter windows are defined in human hg38 coordinates (TSS −300 to start codon +100) and compared across homologous Multiz alignment positions. Sequences are taken from the forward strand of hg38 for every gene; FIMO scans both strands, and the strand it reports is relative to the genome, not to the gene.

Motif hits represent **predicted cis-regulatory motifs**, not demonstrated transcription-factor binding. Motifs from the same family can match the same site, so a hit does not identify which family member binds.

*Last updated: 2026-12-18*
