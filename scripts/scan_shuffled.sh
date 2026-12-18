#!/usr/bin/env bash
# Scan shuffled promoters with exactly the same FIMO call as the real scan
# (run_fimo.sh, one motif file x one sequence, same thresholds), using each
# species' REAL background file so the null and the real scan share a model.
#
# Usage (from scripts/):
#   bash scan_shuffled.sh <real_fasta_dir> <shuffled_fasta_dir> <null_fimo_out_dir> [jobs]
# Example:
#   bash scan_shuffled.sh ../analysis/fasta/IFNE \
#        ../analysis/shuffle/IFNE/fasta ../analysis/shuffle/IFNE/fimo_out 8
set -euo pipefail
if [[ $# -lt 3 ]]; then
  echo "Usage: $0 <real_fasta_dir> <shuffled_fasta_dir> <null_fimo_out_dir> [jobs]" >&2
  exit 2
fi
REAL_DIR="$1"; SHUF_DIR="$2"; OUT_DIR="$3"; JOBS="${4:-4}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BG_DIR="${OUT_DIR}/background"
mkdir -p "${OUT_DIR}" "${BG_DIR}"

# Motif folder: data/motifs/ (or motifs/ at the top level), holding jaspar/ and hocomoco/.
# Folder names are matched without regard to case (JASPAR, Jaspar, jaspar ...).
MOTIF_DIR="${MOTIF_DIR:-${SCRIPT_DIR}/../data/motifs}"
[[ -d "${MOTIF_DIR}" ]] || MOTIF_DIR="${SCRIPT_DIR}/../motifs"
MOTIF_LIST="$(mktemp)"
for dir in "${MOTIF_DIR}"/*/; do
  [[ -d "$dir" ]] || continue
  source="$(basename "$dir" | tr '[:upper:]' '[:lower:]')"
  [[ "$source" == jaspar || "$source" == hocomoco ]] || continue
  for motif in "${dir}"*.meme; do
    [[ -e "$motif" ]] || continue
    printf '%s\t%s\n' "$source" "$motif" >> "${MOTIF_LIST}"
  done
done

# 1) One background per real species (first-order, as in run_fimo.sh).
for fasta in "${REAL_DIR}"/*.fa "${REAL_DIR}"/*.fasta; do
  [[ -e "$fasta" ]] || continue
  species="$(basename "$fasta")"; species="${species%%.*}"
  [[ -f "${BG_DIR}/${species}.bg" ]] || fasta-get-markov -m 1 "$fasta" "${BG_DIR}/${species}.bg" >/dev/null
done

# 2) Job list: label, source, motif file, shuffled fasta, background.
JOBLIST="$(mktemp)"
trap 'rm -f "${JOBLIST}" "${MOTIF_LIST}"' EXIT
for fasta in "${SHUF_DIR}"/*.fa; do
  [[ -e "$fasta" ]] || continue
  label="$(basename "$fasta" .fa)"      # e.g. hg38-s001
  species="${label%-s*}"
  bg="${BG_DIR}/${species}.bg"
  [[ -f "$bg" ]] || { echo "Missing background for ${species}" >&2; exit 1; }
  while IFS=$'\t' read -r source motif; do
    printf '%s\t%s\t%s\t%s\t%s\n' "$label" "$source" "$motif" "$fasta" "$bg" >> "${JOBLIST}"
  done < "${MOTIF_LIST}"
done
if [[ ! -s "${JOBLIST}" ]]; then
  echo "[scan_shuffled] ERROR: nothing to run; check ${SHUF_DIR} and ${MOTIF_DIR}/jaspar, ${MOTIF_DIR}/hocomoco" >&2
  exit 1
fi
echo "[scan_shuffled] $(wc -l < "${JOBLIST}") FIMO runs, ${JOBS} at a time"

# 3) Run in parallel.
export SCRIPT_DIR OUT_DIR
tr '\t\n' '\0\0' < "${JOBLIST}" | xargs -0 -n 5 -P "${JOBS}" \
  bash -c 'bash "${SCRIPT_DIR}/run_fimo.sh" "$0" "$1" "$2" "$3" "${OUT_DIR}" "$4" >/dev/null'
echo "[scan_shuffled] done: ${OUT_DIR}"
