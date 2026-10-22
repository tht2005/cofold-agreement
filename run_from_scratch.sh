#!/usr/bin/env bash
# Rebuild the low-homology results from public sources (CPU only): Thal-Kak predictions from Zenodo, FoldBench's
# interface list and reference structures, RCSB metadata, the PDB seqres file. Results go to $WORK/data/ (same layout
# as data/), so `python -I scripts/compare_with_shipped.py $WORK` compares them with the shipped files afterwards.
#
# Stages (run all, or name some):
#   predictions  download and unpack the Boltz-2, Chai-1 and Protenix-v1 archives (Zenodo 21947699, ~30 GB moved)
#   targets      RCSB metadata, hetero/homo classes, the target list           -> data/s2_targets.csv
#   homologs     MMseqs2 search against the PDB, release dates, novelty labels -> data/novelty_labels.csv
#   prep         prepared natives and predictions                               -> data/prep/
#   score        DockQ: native, within-model and between-model (hours on 32 cores) -> data/scores/
#   endpoints    E1-E3 for the primary analysis and its variants               -> data/endpoints/
#
# Inputs (environment variables; defaults in brackets):
#   S2_BASE            project directory holding downloads/ and tmp/                      [this repository]
#   WORK               output directory                                                    [$S2_BASE/scratch]
#   FOLDBENCH_PPI_CSV  FoldBench's interface_protein_protein.csv (github.com/BEAM-Labs/FoldBench)
#   FOLDBENCH_REF      FoldBench's reference CIFs (ground_truth_20250520, linked from its README)
#   ZENODO_DIR         where the archives are unpacked                       [$S2_BASE/downloads/thalkak_zenodo_21947699]
#   PDB_SEQRES         pdb_seqres.txt.gz (files.wwpdb.org/pub/pdb/derived_data/)
#   MMSEQS             MMseqs2 binary                                                       [mmseqs]
#   PY [python3], NPROC [32]
#   SUBSET             keep only the first N entries of the target list (a smoke test; endpoints will then differ)
# Usage: bash run_from_scratch.sh [stage ...]
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
export S2_BASE=${S2_BASE:-$HERE}
WORK=${WORK:-$S2_BASE/scratch}; PY=${PY:-python3}; NPROC=${NPROC:-32}; S=$HERE/scripts
export ZENODO_DIR=${ZENODO_DIR:-$S2_BASE/downloads/thalkak_zenodo_21947699}
export TMPDIR=${TMPDIR:-$S2_BASE/tmp}
W=$WORK/data; mkdir -p "$W" "$TMPDIR"
need() { for v in "$@"; do [ -n "${!v:-}" ] || { echo "set $v (see the header of run_from_scratch.sh)" >&2; exit 1; }; done; }
stages=("$@"); [ ${#stages[@]} -eq 0 ] && stages=(predictions targets homologs prep score endpoints)

for st in "${stages[@]}"; do
  echo "$(date -Is) stage $st"
  case $st in
    predictions)
      need FOLDBENCH_PPI_CSV
      mkdir -p "$HERE/tmp"; FOLDBENCH_PPI_CSV=$FOLDBENCH_PPI_CSV bash "$S/s2_get_predictions.sh" "$HERE" boltz2 chai1 protenix_v1_base ;;
    targets)
      need FOLDBENCH_PPI_CSV FOLDBENCH_REF
      mkdir -p "$WORK/rcsb_meta"
      $PY -I "$S/s2_fetch_rcsb_meta.py" "$FOLDBENCH_PPI_CSV" "$WORK/rcsb_meta"
      $PY -I "$S/s2_classify_targets.py" "$FOLDBENCH_PPI_CSV" "$WORK/rcsb_meta" "$W/foldbench_ppi_classified.csv"
      $PY -I "$S/s2_build_targets.py" "$W/foldbench_ppi_classified.csv" "$ZENODO_DIR/extracted" "$FOLDBENCH_REF" "$W/s2_targets.csv"
      if [ -n "${SUBSET:-}" ]; then
        $PY -I - "$W/s2_targets.csv" "$SUBSET" <<'EOF'
import csv, sys
p, n = sys.argv[1], int(sys.argv[2])
rows = list(csv.DictReader(open(p)))
keep = sorted({r["pdb_id"] for r in rows})[:n]
with open(p, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(r for r in rows if r["pdb_id"] in keep)
print(f"SUBSET: kept {len(keep)} entries")
EOF
      fi ;;
    homologs)
      need PDB_SEQRES
      $PY -I "$S/s2_homologs.py" fasta "$W/s2_targets.csv" "$PDB_SEQRES" "$WORK/homologs"
      $PY -I "$S/s2_homologs.py" search "${MMSEQS:-mmseqs}" "$WORK/homologs" "$NPROC"
      $PY -I "$S/s2_homologs.py" dates "$WORK/homologs" "$WORK/homologs"
      $PY -I "$S/s2_homologs.py" label "$W/s2_targets.csv" "$WORK/homologs" "$WORK/homologs" "$W/novelty_labels.csv" ;;
    prep)
      need FOLDBENCH_REF
      $PY -I "$S/s2_prep_structures.py" "$W/s2_targets.csv" "$FOLDBENCH_REF" "$W/prep" "$NPROC" ;;
    score)
      $PY -I "$S/s2_score_dockq.py" "$W/prep" "$W/scores" "$NPROC" nat,C5,A5,C25,A25 ;;
    endpoints)
      L="$W/prep $W/scores $W/s2_targets.csv $W/novelty_labels.csv $W/endpoints"
      ep() { $PY -I "$S/s2_endpoints.py" "$@" > /dev/null; }
      ep $L --K 5 --tag primary
      ep $L --K 5 --kind hetero --tag hetero
      ep $L --K 5 --kind homo --tag homo
      ep $L --K 25 --tag K25
      ep $L --K 5 --success 0.49 --tag medium ;;
    *) echo "unknown stage $st" >&2; exit 1 ;;
  esac
done
echo "$(date -Is) done; compare with: $PY -I scripts/compare_with_shipped.py $WORK"
