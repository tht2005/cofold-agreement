#!/usr/bin/env bash
# Fetch each Thal-Kak archive, keep only what S2 needs, then delete the archive.
# Kept: for FoldBench protein-protein entries, seeds 1-5 (25 PDBs per target) plus all
# non-image files; for every target, the confidence CSV (the release has no method logs).
# Usage: s2_get_predictions.sh <project_dir> <model> [<model> ...]
set -euo pipefail
S=$1; shift
export TMPDIR=$S/tmp
Z=https://zenodo.org/records/21947699/files
declare -A MD5=(
  [boltz2]=b63a5b2a16e49f4ddb63077ef97b289f
  [chai1]=98fb0f8e9e09c87fe148f852e5aa48bd
  [protenix_v1_base]=1af0fa384959395f1fdb447cba5589e1
  [protenix_v2]=c9999514208e43c530037da4dac7f20e
  [esmfold2]=19ad02b709309ef8c0a9b8a0878c2523
)
ids=$(tail -n +2 "${FOLDBENCH_PPI_CSV:-$S/downloads/foldbench_github_2026-10-20/interface_protein_protein.csv}" | cut -d, -f1 | sort -u)
for m in "$@"; do
  arc=${ZENODO_DIR:-$S/downloads/thalkak_zenodo_21947699}/${m}_foldbench.tar.gz
  out=${ZENODO_DIR:-$S/downloads/thalkak_zenodo_21947699}/extracted
  mkdir -p "$out"
  [ -f "$arc.done" ] && { echo "$m already extracted"; continue; }
  bash "$S/scripts/s2_zenodo_fetch.sh" "$Z/${m}_foldbench.tar.gz?download=1" "$arc" "${MD5[$m]}" 16 256
  tar -tzf "$arc" > "$out/${m}_listing.txt"
  pats=()
  for t in $ids; do pats+=("*_results_${t}_foldbench*/common/*"); done  # also matches _foldbench_chain_ligand
  pats+=("*/common/*_results_summary.csv")
  tar -xzf "$arc" -C "$out" --wildcards \
      --exclude='*_seed_[6-9]_sample_*' --exclude='*_seed_[1-4][0-9]_sample_*' --exclude='*.png' \
      "${pats[@]}" 2> "$out/${m}_tar_warnings.txt" || true
  echo "$(date -Is) $m: extracted $(find "$out/$m" -name '*.pdb' | wc -l) PDBs, $(du -sh "$out/$m" | cut -f1)"
  md5sum "$arc" > "$arc.done" && rm -f "$arc"
done
