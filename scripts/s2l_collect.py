"""A13(h): collect the finished ligand reruns into target tables that the core scripts read unchanged (as the bridge
arm in s2e_collect.py): the core interfaces (rows of s2_targets.csv) of the ligand entries whose three runs are
complete, with run_* pointing at the reruns; natives stay FoldBench's reference files.

Writes <out_dir>/ligand_targets.csv and <out_dir>/novelty_ligand.csv (rows of novelty_labels.csv).
Then:  S2_N_SEEDS=1 python -I s2_prep_structures.py ligand_targets.csv <foldbench ref dir> <prep_dir>
       python -I s2_score_dockq.py <prep_dir> <scores_dir> 32 nat,C5,A5
       python -I s2_endpoints.py ... --K 5 --tag ligand
       python -I s2_pair_iptm.py <prep_dir>/predictions.csv ligand_targets.csv <S2 base> <out.csv>
Usage: python -I s2l_collect.py <s2_targets.csv> <novelty_labels.csv> <run_dir> <out_dir>
"""
import csv
import glob
import os
import sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # our own scripts dir; -I leaves it out
from s2e_collect import run_dirs, write  # noqa: E402


def main():
    s2_csv, novelty_csv, run_dir, out_dir = sys.argv[1:]
    os.makedirs(out_dir, exist_ok=True)
    ids = {os.path.basename(p)[:-5] for p in glob.glob(os.path.join(run_dir, "inputs", "ligand", "*.yaml"))}
    rows, why, missing = [], Counter(), set()
    for r in csv.DictReader(open(s2_csv)):
        if r["pdb_id"] not in ids:
            continue
        runs = run_dirs(run_dir, "ligand", r["pdb_id"])
        if None in runs.values():
            why["incomplete"] += 1
            missing.add(r["pdb_id"])
            continue
        rows.append({**r, **runs})
    core_nov = {r["iface"]: r for r in csv.DictReader(open(novelty_csv))}
    write(rows, os.path.join(out_dir, "ligand_targets.csv"))
    write([core_nov[f"{r['pdb_id']}_{r['chain_1']}_{r['chain_2']}"] for r in rows],
          os.path.join(out_dir, "novelty_ligand.csv"))
    print(f"ligand interfaces {len(rows)} in {len({r['pdb_id'] for r in rows})} entries; skipped {dict(why)} "
          f"({' '.join(sorted(missing))})")


if __name__ == "__main__":
    main()
