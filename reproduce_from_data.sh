#!/usr/bin/env bash
# Recompute the paper's results from the tables shipped in data/ (prepared-structure tables and DockQ scores), on CPU,
# then compare every recomputed file with the shipped one (scripts/compare_with_shipped.py).
# <out_dir>/data/ mirrors the layout of data/. Nothing in data/ is written.
# Independent steps run in parallel, JOBS at a time (default: number of cores, at most 8); each step is a separate
# process with its own fixed bootstrap seed, so the results do not depend on JOBS.
# Usage: [PY=python3] [JOBS=n] bash reproduce_from_data.sh [out_dir=repro_out]
# Needs the packages in requirements.txt.
set -euo pipefail
cd "$(dirname "$0")"
PY=${PY:-python3}
O=${1:-repro_out}
JOBS=${JOBS:-$(nproc 2>/dev/null || echo 4)}; [ "$JOBS" -gt 8 ] && JOBS=8
D=data; F=$D/eplus/final_2026-10-22; S=scripts
R=$O/data; RF=$R/eplus/final_2026-10-22
G=$D/a13_checks_2026-10-23; RG=$R/a13_checks_2026-10-23; RW=$R/weakpoints_2026-10-31; RI=$R/iptm_level_2026-10-22
RS=$R/flags_seeds_2026-11-09
mkdir -p "$R/endpoints" "$RF/endpoints_familiar" "$RF/endpoints_bridge" "$R/extra_checks_2026-10-22" "$RG/ligand/endpoints_ligand" \
  "$RW" "$RI" "$RS" "$O/figures" "$O/logs"

pids=(); names=()
run() {  # run <name> <command...>: in the background, at most JOBS at a time; output to $O/logs/<name>.log
  local name=$1; shift
  while [ "$(jobs -rp | wc -l)" -ge "$JOBS" ]; do sleep 1; done
  "$@" > "$O/logs/$name.log" 2>&1 &
  pids+=($!); names+=("$name")
}
finish() {  # wait for every started step; stop if one failed
  local i bad=0
  for i in "${!pids[@]}"; do
    if wait "${pids[$i]}"; then echo "  done   ${names[$i]}"; else echo "  FAILED ${names[$i]} (see $O/logs/${names[$i]}.log)"; bad=1; fi
  done
  pids=(); names=()
  [ $bad = 0 ] || exit 1
}
ep() { $PY -I $S/s2_endpoints.py "$@"; }

echo "Stage 1: endpoints and checks ($JOBS at a time)"
L="$D/prep $D/scores $D/s2_targets.csv $D/novelty_labels.csv $R/endpoints"
run primary ep $L --K 5 --tag primary
run hetero  ep $L --K 5 --kind hetero --tag hetero
run homo    ep $L --K 5 --kind homo --tag homo
run K25     ep $L --K 25 --tag K25
run medium  ep $L --K 5 --success 0.49 --tag medium
L="$F/prep_familiar $F/scores_familiar $F/familiar_targets.csv $F/novelty_familiar.csv $RF/endpoints_familiar"
run familiar        ep $L --K 5 --tag eplus_familiar
run familiar_hetero ep $L --K 5 --kind hetero --tag eplus_familiar_hetero
run familiar_homo   ep $L --K 5 --kind homo --tag eplus_familiar_homo
run bridge_endpoints ep $F/prep_bridge $F/scores_bridge $F/bridge_targets.csv $F/novelty_bridge.csv $RF/endpoints_bridge \
  --K 5 --tag eplus_bridge
# A13(h): ligand-bearing entries rerun with their ligands (chain-pair ipTM available)
run ligand_endpoints ep $G/ligand/prep_ligand $G/ligand/scores_ligand $G/ligand/ligand_targets.csv $G/ligand/novelty_ligand.csv \
  $RG/ligand/endpoints_ligand --K 5 --tag ligand
run bridge_check $PY -I $S/s2e_bridge.py $D/prep $D/scores $F/prep_bridge $F/scores_bridge $RF/bridge_final.csv
# familiar vs low-homology, size-matched and ligand-free checks; its printout is a shipped file too
run arm_checks sh -c "$PY -I $S/s2e_arm_checks.py $D/prep $D/scores $D/s2_targets.csv $D/novelty_labels.csv \
  $F/prep_familiar $F/scores_familiar $F/familiar_targets.csv $F/novelty_familiar.csv $RF/arm_checks.json \
  $F/entry_features.csv > $RF/arm_checks.txt"
# whole-assembly agreement: endpoints from the shipped assembly DockQ scores, next to the arm's own nat and C5 scores
for a in core familiar; do
  if [ $a = core ]; then P=$D/prep; SC=$D/scores; N=$D/novelty_labels.csv
  else P=$F/prep_familiar; SC=$F/scores_familiar; N=$F/novelty_familiar.csv; fi
  A=$D/assembly_check/$a; RA=$R/assembly_check/$a; mkdir -p $RA/endpoints "$O/tmp/assembly_scores_$a"
  cp $A/dockq_A5.csv $SC/dockq_nat.csv $SC/dockq_C5.csv "$O/tmp/assembly_scores_$a/"
  run ${a}_iface    ep $P $SC $A/targets_kept.csv $N $RA/endpoints --K 5 --tag ${a}_iface
  run ${a}_assembly ep $P "$O/tmp/assembly_scores_$a" $A/targets_kept.csv $N $RA/endpoints --K 5 --tag ${a}_assembly
done
finish
rm -r "$O/tmp"

echo "Stage 2: post-hoc checks, figures and tables -> $O/figures/"
run extra_checks $PY -I $S/s2_extra_checks.py $R/endpoints/per_target_primary.csv \
  $RF/endpoints_familiar/per_target_eplus_familiar.csv $R/extra_checks_2026-10-22
run figure1 env MPLBACKEND=Agg $PY -I $S/s2_figure1.py $R/endpoints $O/figures/figure1
run figure2 env MPLBACKEND=Agg $PY -I $S/s2e_figure2.py $RF/arm_checks.json $O/figures/figure2
run tables  $PY -I $S/s2_tables.py $R/endpoints $O/figures/tables.tex
# A13(g): A against ipTM and against C directly, pooled and per model
run direct_contrasts $PY -I $S/s2_direct_contrasts.py $R/endpoints/per_target_primary.csv $RG/direct_contrasts.json
# A13(h): chain-pair ipTM (+) A on the ligand reruns, and pooled with the ligand-free reruns (bridge)
run ligand_stats $PY -I $S/s2l_stats.py $RG/ligand/endpoints_ligand/per_target_ligand.csv $G/ligand/pair_iptm_ligand.csv \
  $G/ligand/prep_ligand/predictions.csv $RF/endpoints_bridge/per_target_eplus_bridge.csv $G/pair_iptm_bridge.csv \
  $F/prep_bridge/predictions.csv $R/endpoints/per_target_primary.csv $RG/ligand/a13h_stats.json
# post hoc (31 Oct), no rule written first: per-model gains, the gain without Boltz-2, shared failures by kind;
# its printout is a shipped file too
run weakpoints sh -c "$PY -I $S/s2_weakpoints.py $R/endpoints/per_target_primary.csv $D/a12_checks_2026-10-23/label_support.csv \
  $RW/weakpoints.json $RG/ligand/endpoints_ligand/per_target_ligand.csv $G/ligand/pair_iptm_ligand.csv \
  $G/ligand/prep_ligand/predictions.csv $RF/endpoints_bridge/per_target_eplus_bridge.csv $G/pair_iptm_bridge.csv \
  $F/prep_bridge/predictions.csv > $RW/weakpoints.txt"
# post hoc (22 Oct), no rule written first: AUROCs and delta1 by number of protein chains and ligands (with two protein
# chains and no ligands, complex ipTM is the interface's own); its printout is the shipped file
run iptm_subsets sh -c "$PY -I $S/s2_check_iptm_subsets.py $D/prep/predictions.csv $F/entry_features.csv \
  $R/endpoints/per_target_primary.csv > $RI/check_a_subsets.txt"
# a flag count that needs no labels (top-1s agreeing with neither other model) against ipTM, r_m and C at the same
# count; joint failure of two seeds of one model against two models; its printout is a shipped file too
run flags_seeds sh -c "$PY -I $S/s2_flags_seeds.py $R/endpoints/per_target_primary.csv $D/prep/predictions.csv \
  $D/scores/dockq_nat.csv $D/a12_checks_2026-10-23/same_way_pairs.csv $RS/flags_seeds.json > $RS/flags_seeds.txt"
finish

echo
$PY -I $S/compare_with_shipped.py "$O" "$D"
