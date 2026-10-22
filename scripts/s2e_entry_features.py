"""Per-entry features that s2e_arm_checks.py reads from structure files, written to one CSV so the check can be rerun
from data/ alone (s2e_arm_checks.py ... <features.csv>).

  size     CA count of Boltz-2's prepared seed-1 sample-0 whole assembly (s2e_arm_checks.size)
  ligands  1 if the raw Boltz-2 seed-1 sample-0 prediction has a non-water HETATM (s2e_arm_checks.had_ligands);
           core arm only, the only arm the check uses it for

Usage: python -I s2e_entry_features.py <core_prep> <s2_targets.csv> <fam_prep> <familiar_targets.csv> <out.csv>
Run from the project directory (run_B2 paths in the target lists are relative to it).
"""
import csv
import importlib.util
import os
import sys

spec = importlib.util.spec_from_file_location("ac", os.path.join(os.path.dirname(os.path.abspath(__file__)), "s2e_arm_checks.py"))
ac = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ac)


def main():
    core_prep, core_targets, fam_prep, fam_targets, out_csv = sys.argv[1:6]
    rows = []
    for arm, prep, targets in (("core", core_prep, core_targets), ("familiar", fam_prep, fam_targets)):
        runs = {r["pdb_id"]: r["run_B2"] for r in csv.DictReader(open(targets))}
        for entry in sorted(runs):
            lig = int(ac.had_ligands(runs[entry], entry)) if arm == "core" else ""
            rows.append({"arm": arm, "entry": entry, "size": ac.size(prep, entry), "ligands": lig})
    with open(out_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["arm", "entry", "size", "ligands"])
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} entries; core with ligands: {sum(r['ligands'] == 1 for r in rows)}")


if __name__ == "__main__":
    main()
