#!/usr/bin/env bash
# A13(h): score the finished ligand reruns (CPU only): collect, prep, DockQ (nat,C5,A5), endpoints at K=5, then
# chain-pair ipTM of the predicted interface from each model's confidence files. Rerunnable after the retry pass.
# Needs FOLDBENCH_REF (FoldBench's reference structures) as in the README's rebuild section.
# Usage: [RUN_DIR=runs_ligand] [PY=python3] bash s2l_score.sh <out_dir> [n_proc]
set -eu
B=${S2_BASE:?set S2_BASE to the project directory}; cd $B
O=$1; N=${2:-32}
PY=${PY:-$B/venv/bin/python}
REF=${FOLDBENCH_REF:?set FOLDBENCH_REF to the FoldBench reference structures}
RUN=${RUN_DIR:-runs_ligand}
mkdir -p $O
echo "$(date -Is) collect"
$PY -I scripts/s2l_collect.py data/s2_targets.csv data/novelty_labels.csv $RUN $O
echo "$(date -Is) prep"
S2_N_SEEDS=1 $PY -I scripts/s2_prep_structures.py $O/ligand_targets.csv $REF $O/prep_ligand $N
echo "$(date -Is) score"
$PY -I scripts/s2_score_dockq.py $O/prep_ligand $O/scores_ligand $N nat,C5,A5
echo "$(date -Is) endpoints"
$PY -I scripts/s2_endpoints.py $O/prep_ligand $O/scores_ligand $O/ligand_targets.csv $O/novelty_ligand.csv \
  $O/endpoints_ligand --K 5 --tag ligand
echo "$(date -Is) pair ipTM"
$PY -I scripts/s2_pair_iptm.py $O/prep_ligand/predictions.csv $O/ligand_targets.csv $B $O/pair_iptm_ligand.csv
echo "$(date -Is) SCORE_LIGAND_DONE"
