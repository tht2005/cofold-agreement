#!/usr/bin/env bash
# Whole-assembly agreement robustness check on both arms: agreement scores, then s2_endpoints.py on the same
# subset with interface agreement (tag *_iface) and whole-assembly agreement (tag *_assembly).
# Usage: bash s2_assembly_check.sh [n_proc]
set -eu
B=${S2_BASE:?set S2_BASE to the project directory}; cd $B
export TMPDIR=$B/tmp
N=${1:-32}; PY=${PY:-$B/venv/bin/python}; F=data/eplus/final_2026-10-22
run() {  # name prep scores targets novelty
  local O=data/assembly_check/$1
  echo "$(date -Is) agreement $1"
  $PY -I scripts/s2_assembly_agreement.py $2 $3 $4 $O $N
  $PY -I scripts/s2_endpoints.py $2 $3 $O/targets_kept.csv $5 $O/endpoints --K 5 --tag ${1}_iface
  $PY -I scripts/s2_endpoints.py $2 $O $O/targets_kept.csv $5 $O/endpoints --K 5 --tag ${1}_assembly
}
run core data/prep data/scores data/s2_targets.csv data/novelty_labels.csv
run familiar $F/prep_familiar $F/scores_familiar $F/familiar_targets.csv $F/novelty_familiar.csv
echo "$(date -Is) ASSEMBLY_CHECK_DONE"
