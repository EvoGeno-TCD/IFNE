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
# Folder names are matched without regard to case (JASPAR, Jaspar, jaspar ...).
MOTIF_DIR="${MOTIF_DIR:-${SCRIPT_DIR}/../data/motifs}"
[[ -d "${MOTIF_DIR}" ]] || MOTIF_DIR="${SCRIPT_DIR}/../motifs"
MOTIF_LIST="$(mktemp)"
trap 'rm -f "${MOTIF_LIST}"' EXIT
for dir in "${MOTIF_DIR}"/*/; do
  [[ -d "$dir" ]] || continue
  source="$(basename "$dir" | tr '[:upper:]' '[:lower:]')"
  [[ "$source" == jaspar || "$source" == hocomoco ]] || continue
  for motif in "${dir}"*.meme; do
    [[ -e "$motif" ]] || continue
    printf '%s\t%s\n' "$source" "$motif" >> "${MOTIF_LIST}"
  done
done
if [[ ! -s "${MOTIF_LIST}" ]]; then
  echo "[scan_all_filtered] ERROR: no .meme files in ${MOTIF_DIR}/jaspar or ${MOTIF_DIR}/hocomoco" >&2
  exit 1
fi
echo "[scan_all_filtered] $(wc -l < "${MOTIF_LIST}") motif files from ${MOTIF_DIR}"
for fasta in "${FASTA_DIR}"/*.fa "${FASTA_DIR}"/*.fasta; do
  [[ -e "$fasta" ]] || continue
  species="$(basename "$fasta")"; species="${species%%.*}"
  while IFS=$'\t' read -r source motif; do
    bg_file="${BG_DIR}/${species}.bg"
    bash "${SCRIPT_DIR}/run_fimo.sh" "${species}" "${source}" "${motif}" "${fasta}" "${FIMO_DIR}" "${bg_file}" < /dev/null
  done < "${MOTIF_LIST}"
done
