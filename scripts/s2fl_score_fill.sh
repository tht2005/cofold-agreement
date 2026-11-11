#!/usr/bin/env bash
# Score the familiar control with ligands (CPU only): collect (s2fl_collect_fill.py: each entry with ligands from the
# main run when it is complete there, else whole from its fill run listed in FILLS; MAIN_ONLY=1 leaves out the entries
# the main run did not complete) -> prep with one seed -> DockQ nat, C5, A5 -> endpoints at K=5 (all, hetero, homo)
# -> entry features -> familiar-vs-low-homology checks (s2e_arm_checks.py) -> size-matched pairs.
# Gates, each fatal:
#   G1  for the 11 entries without ligands, every DockQ row (nat, C5, A5) equals the shipped ligand-free row;
#   G2  the low-homology rows of the new entry_features.csv equal the shipped rows.
# Needs EPLUS_OUT, the output of s2e_score_all.sh (familiar_targets.csv and ref/), and MAIN_PREP, the prepared
# low-homology structures of run_from_scratch.sh (scratch/data/prep).
# Usage: FILLS=<fills.txt> [MAIN_ONLY=1] bash s2fl_score_fill.sh <main_run_dir> <out_dir> [n_proc=32]
set -eu
B=${S2_BASE:?set S2_BASE to the project directory}; cd "$B"
export TMPDIR=$B/tmp OMP_NUM_THREADS=1
RUN=$(realpath "$1"); O=$(realpath -m "${2:?out dir}"); N=${3:-32}
PY=${PY:-$B/venv/bin/python}
S=$B/scripts
D=$B/data; F=$D/eplus/final_2026-10-22
E=$(realpath "${EPLUS_OUT:-eplus_out}"); MP=$(realpath "${MAIN_PREP:-scratch/data/prep}")
mkdir -p "$O"
echo "$(date -Is) collect"
$PY -I scripts/s2fl_collect_fill.py "$E/familiar_targets.csv" "$RUN" "$B" "${FILLS:?fills list}" "$O/familiar_targets.csv" ${MAIN_ONLY:+--main-only}
cp "$F/novelty_familiar.csv" "$O/novelty_familiar.csv"
echo "$(date -Is) prep"
S2_N_SEEDS=1 $PY -I $S/s2_prep_structures.py "$O/familiar_targets.csv" "$E/ref" "$O/prep_familiar" "$N"
echo "$(date -Is) DockQ"
$PY -I $S/s2_score_dockq.py "$O/prep_familiar" "$O/scores_familiar" "$N" nat,C5,A5
echo "$(date -Is) gate G1: unchanged entries reproduce the shipped DockQ rows"
$PY -I - "$RUN/famlig_entries.csv" "$F/scores_familiar" "$O/scores_familiar" <<'EOF'
import csv, sys
lig = {r["pdb_id"]: r["ligands"] for r in csv.DictReader(open(sys.argv[1]))}
keep = {p for p, l in lig.items() if not l}
for kind in ("nat", "C5", "A5"):
    def rows(d):
        return sorted(tuple(r.values()) for r in csv.DictReader(open(f"{d}/dockq_{kind}.csv"))
                      if r["iface"].rsplit("_", 2)[0] in keep)
    a, b = rows(sys.argv[2]), rows(sys.argv[3])
    assert a == b and a, f"G1 failed for {kind}: {len(a)} release rows, {len(b)} new rows"
    print(f"G1 {kind}: {len(a)} rows of the {len(keep)} unchanged entries identical")
EOF
echo "$(date -Is) endpoints"
L="$O/prep_familiar $O/scores_familiar $O/familiar_targets.csv $O/novelty_familiar.csv $O/endpoints_familiar"
$PY -I $S/s2_endpoints.py $L --K 5 --tag famlig
$PY -I $S/s2_endpoints.py $L --K 5 --kind hetero --tag famlig_hetero
$PY -I $S/s2_endpoints.py $L --K 5 --kind homo --tag famlig_homo
echo "$(date -Is) entry features"
$PY -I $S/s2e_entry_features.py "$MP" "$D/s2_targets.csv" "$O/prep_familiar" "$O/familiar_targets.csv" \
  "$O/entry_features.csv"
echo "$(date -Is) gate G2: low-homology entry features equal the shipped ones"
$PY -I - "$F/entry_features.csv" "$O/entry_features.csv" <<'EOF'
import csv, sys
a = sorted(tuple(r.values()) for r in csv.DictReader(open(sys.argv[1])) if r["arm"] == "core")
b = sorted(tuple(r.values()) for r in csv.DictReader(open(sys.argv[2])) if r["arm"] == "core")
assert a == b and a, f"G2 failed: {len(a)} release rows, {len(b)} new rows"
print(f"G2: {len(a)} main-set rows identical")
EOF
echo "$(date -Is) familiar-vs-main checks"
$PY -I $S/s2e_arm_checks.py "$D/prep" "$D/scores" "$D/s2_targets.csv" "$D/novelty_labels.csv" \
  "$O/prep_familiar" "$O/scores_familiar" "$O/familiar_targets.csv" "$O/novelty_familiar.csv" "$O/arm_checks.json" \
  "$O/entry_features.csv" > "$O/arm_checks.txt"
$PY -I $S/s2e_matched_pairs.py "$D/prep" "$D/scores" "$D/s2_targets.csv" "$D/novelty_labels.csv" \
  "$O/prep_familiar" "$O/scores_familiar" "$O/familiar_targets.csv" "$O/novelty_familiar.csv" "$O/entry_features.csv" \
  "$O/size_matched_pairs.csv"
sha256sum "$O"/*.csv "$O"/*.json "$O"/*.txt "$O"/endpoints_familiar/* > "$O/checksums.txt"
echo "$(date -Is) SCORE_FAMLIG_DONE"
