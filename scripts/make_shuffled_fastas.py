#!/usr/bin/env python3
"""
Make dinucleotide-preserving shuffles of each promoter FASTA (null control).

Each shuffle keeps the exact dinucleotide counts of the original sequence
(Altschul & Erickson 1985), so it has the same length, base composition and
first-order Markov background as the real promoter, but no real motifs.

One output file per species and replicate:  <species>-s001.fa, <species>-s002.fa ...

Usage (from scripts/):
  python make_shuffled_fastas.py \
      --fasta-dir ../analysis/fasta/IFNE \
      --out-dir   ../analysis/shuffle/IFNE/fasta \
      --n 100 --seed 1
"""
import argparse
import random
import shutil
from pathlib import Path


def read_fasta(path):
    name, seq = None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    raise ValueError(f"{path}: expected one sequence per file")
                name = line[1:].split()[0]
            else:
                seq.append(line)
    if name is None:
        raise ValueError(f"{path}: no FASTA record found")
    return name, "".join(seq).upper().replace("-", "")


def dinuc_shuffle(seq, rng):
    """Random sequence with the same dinucleotide counts, first and last base."""
    if len(seq) < 3:
        return seq
    first, last = seq[0], seq[-1]
    edges = {}
    for a, b in zip(seq, seq[1:]):
        edges.setdefault(a, []).append(b)
    letters = list(edges)

    # Choose, for every letter except the last one, a final outgoing edge so
    # that all letters can still reach the last base (keeps the walk valid).
    while True:
        last_edge = {}
        for a in letters:
            if a != last:
                last_edge[a] = rng.choice(edges[a])
        ok = True
        for a in letters:
            seen, cur = set(), a
            while cur != last:
                if cur in seen or cur not in last_edge:
                    ok = False
                    break
                seen.add(cur)
                cur = last_edge[cur]
            if not ok:
                break
        if ok:
            break

    order = {}
    for a in letters:
        rest = list(edges[a])
        if a in last_edge:
            rest.remove(last_edge[a])
        rng.shuffle(rest)
        if a in last_edge:
            rest.append(last_edge[a])
        order[a] = rest

    out, cur, idx = [first], first, {a: 0 for a in letters}
    for _ in range(len(seq) - 1):
        nxt = order[cur][idx[cur]]
        idx[cur] += 1
        out.append(nxt)
        cur = nxt
    return "".join(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--n", type=int, default=100, help="Shuffles per species (default 100).")
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()

    src = Path(a.fasta_dir).expanduser().resolve()
    out = Path(a.out_dir).expanduser().resolve()
    if out.exists():
        shutil.rmtree(out)
    out.mkdir(parents=True)

    fastas = sorted(list(src.glob("*.fa")) + list(src.glob("*.fasta")))
    if not fastas:
        raise SystemExit(f"No FASTA files in {src}")

    rng = random.Random(a.seed)
    for fa in fastas:
        species = fa.name.split(".")[0]
        if "_" in species or "-s" in species:
            raise SystemExit(f"Species ID '{species}' contains '_' or '-s'; rename before shuffling.")
        _, seq = read_fasta(fa)
        for i in range(1, a.n + 1):
            label = f"{species}-s{i:03d}"
            shuf = dinuc_shuffle(seq, rng)
            with open(out / f"{label}.fa", "w") as fh:
                fh.write(f">{label}\n")
                for j in range(0, len(shuf), 60):
                    fh.write(shuf[j:j + 60] + "\n")
    print(f"Wrote {a.n} shuffles for each of {len(fastas)} species to {out}")


if __name__ == "__main__":
    main()
