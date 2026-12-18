#!/usr/bin/env bash
set -euo pipefail
if [[ $# -lt 2 ]]; then
  echo "Usage: $0 <fasta_dir> <fimo_out_dir>" >&2
  exit 2
fi
FASTA_DIR="$1"
FIMO_DIR="$2"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BG_DIR="${FIMO_DIR}/background"
mkdir -p "${FIMO_DIR}" "${BG_DIR}"

# Motif folder: data/motifs/ (or motifs/ at the top level), holding jaspar/ and hocomoco/.
MOTIF_DIR="${MOTIF_DIR:-${SCRIPT_DIR}/../data/motifs}"
[[ -d "${MOTIF_DIR}/jaspar" || -d "${MOTIF_DIR}/hocomoco" ]] || MOTIF_DIR="${SCRIPT_DIR}/../motifs"
n_motifs=0
for source in jaspar hocomoco; do
  for motif in "${MOTIF_DIR}/${source}"/*.meme; do
    [[ -e "$motif" ]] && n_motifs=$((n_motifs + 1))
  done
done
if [[ "${n_motifs}" -eq 0 ]]; then
  echo "[scan_all_filtered] ERROR: no .meme files in ${MOTIF_DIR}/jaspar or ${MOTIF_DIR}/hocomoco" >&2
  exit 1
fi
echo "[scan_all_filtered] ${n_motifs} motif files from ${MOTIF_DIR}"
for fasta in "${FASTA_DIR}"/*.fa "${FASTA_DIR}"/*.fasta; do
  [[ -e "$fasta" ]] || continue
  species="$(basename "$fasta")"; species="${species%%.*}"
  for source in jaspar hocomoco; do
    for motif in "${MOTIF_DIR}/${source}"/*.meme; do
      [[ -e "$motif" ]] || continue
      bg_file="${BG_DIR}/${species}.bg"
      bash "${SCRIPT_DIR}/run_fimo.sh" "${species}" "${source}" "${motif}" "${fasta}" "${FIMO_DIR}" "${bg_file}"
    done
  done
done
