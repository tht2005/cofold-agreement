#!/usr/bin/env bash
# Score the finished E+ run (CPU only): collect, then per arm prep, DockQ (nat,C5,A5) and endpoints E1-E3 at K=5;
# then the full bridge check against the release (A8 step 1). Steps as in s2e_collect.py's docstring and
# the interim bridge run of 21 Oct.
# Usage: bash s2e_score_all.sh <out_dir> [n_proc]
set -eu
B=${S2_BASE:?set S2_BASE to the project directory}; cd $B
export TMPDIR=$B/tmp
O=$1; N=${2:-32}
PY=${PY:-$B/venv/bin/python}
mkdir -p $O
echo "$(date -Is) collect"
$PY -I scripts/s2e_collect.py data/eplus/eplus_targets.csv data/s2_targets.csv data/novelty_labels.csv ${RUN_DIR:-runs_eplus_v2} $O
for arm in bridge familiar; do
  ref=$O/ref; [ $arm = bridge ] && ref=${FOLDBENCH_REF:-downloads/foldbench_ref_cifs_2026-10-20/ground_truth_20250520}
  echo "$(date -Is) prep $arm"
  S2_N_SEEDS=1 $PY -I scripts/s2_prep_structures.py $O/${arm}_targets.csv $ref $O/prep_$arm $N
  echo "$(date -Is) score $arm"
  $PY -I scripts/s2_score_dockq.py $O/prep_$arm $O/scores_$arm $N nat,C5,A5
  echo "$(date -Is) endpoints $arm"
  $PY -I scripts/s2_endpoints.py $O/prep_$arm $O/scores_$arm $O/${arm}_targets.csv $O/novelty_$arm.csv $O/endpoints_$arm \
    --K 5 --tag eplus_$arm
done
echo "$(date -Is) bridge check"
$PY -I scripts/s2e_bridge.py data/prep data/scores $O/prep_bridge $O/scores_bridge $O/bridge_final.csv
echo "$(date -Is) SCORE_ALL_DONE"
