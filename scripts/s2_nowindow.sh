#!/usr/bin/env bash
# The main analysis without the 5 main-set interfaces whose homologous complex was released only inside Boltz-2's
# training window (novelty_labels.csv, W = 1), with the release's own scripts and shipped tables (CPU only).
#   Gate G0: the same steps on the full target list reproduce the shipped endpoints_primary.json and
#            per_target_primary.csv byte for byte (so the scripts and tables are the paper's).
#   Then: s2_endpoints.py at K = 5 on the 117 remaining interfaces (ranks of ipTM taken within that set, as the
#   script always does), and s2_flags_seeds.py and s2_extra_checks.check_d (flagging as many top-1s as fail) on its
#   per-target table.
# Usage: bash s2_nowindow.sh <release_dir: scripts/ and data/> <out_dir> [python]
set -eu
R=$(realpath "$1"); O=$2; PY=${3:-python3}
S=$R/scripts; D=$R/data
mkdir -p "$O/endpoints"
$PY -I - "$D/s2_targets.csv" "$D/novelty_labels.csv" "$O/targets_nowindow.csv" <<'EOF'
import csv, sys
w = {r["iface"] for r in csv.DictReader(open(sys.argv[2])) if r["W"] == "1"}
rows = list(csv.DictReader(open(sys.argv[1])))
keep = [r for r in rows if f"{r['pdb_id']}_{r['chain_1']}_{r['chain_2']}" not in w]
assert len(w) == 5 and len(rows) - len(keep) == 5, (len(w), len(rows), len(keep))
with open(sys.argv[3], "w", newline="") as fh:
    out = csv.DictWriter(fh, fieldnames=list(rows[0])); out.writeheader(); out.writerows(keep)
print(f"dropped {sorted(w)}; {len(keep)} interfaces in {len({r['pdb_id'] for r in keep})} entries")
EOF
echo "G0: full target list"
$PY -I $S/s2_endpoints.py $D/prep $D/scores $D/s2_targets.csv $D/novelty_labels.csv "$O/endpoints" --K 5 --tag primary \
  > "$O/endpoints_primary.log"
cmp "$O/endpoints/per_target_primary.csv" "$D/endpoints/per_target_primary.csv"
cmp "$O/endpoints/endpoints_primary.json" "$D/endpoints/endpoints_primary.json"
echo "G0 passed: per_target_primary.csv and endpoints_primary.json identical to the shipped files"
$PY -I $S/s2_endpoints.py $D/prep $D/scores "$O/targets_nowindow.csv" $D/novelty_labels.csv "$O/endpoints" --K 5 \
  --tag nowindow > "$O/endpoints_nowindow.txt"
$PY -I $S/s2_flags_seeds.py "$O/endpoints/per_target_nowindow.csv" $D/prep/predictions.csv $D/scores/dockq_nat.csv \
  $D/a12_checks_2026-10-23/same_way_pairs.csv "$O/flags_seeds_nowindow.json" > "$O/flags_seeds_nowindow.txt"
# flagging as many top-1s as fail: the release's check_d (s2_extra_checks.py) on the reduced table; its main()
# asserts the full set's AUROCs as a reproduction gate, so the function is called directly, as s2_per_seed.py does
$PY -I - "$S/s2_extra_checks.py" "$O/endpoints/per_target_nowindow.csv" "$O/decision_nowindow.json" <<'EOF2'
import importlib.util, json, sys
import numpy as np
spec = importlib.util.spec_from_file_location("ec", sys.argv[1]); ec = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ec)
T = ec.load(sys.argv[2])
d = ec.check_d(T, np.random.default_rng(ec.SEED))
json.dump(d, open(sys.argv[3], "w"), indent=1)
f0 = f"{d['f0']:.3f}"
print("f0", f0, "n_flagged", d["rates"][f0]["A"]["n_flagged"], "recall A", round(d["rates"][f0]["A"]["recall"], 3),
      "recall ipTM", round(d["rates"][f0]["iptm"]["recall"], 3), "A - ipTM", d["recall_A_minus_iptm_at_f0"],
      "A - r", d["recall_A_minus_r_at_f0"])
EOF2
echo "done"
