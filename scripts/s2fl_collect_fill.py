"""Collect the familiar control with ligands from the main run, plus fill runs for the entries it did not complete.

Same output as s2fl_collect.py, except where an entry with ligands takes its runs from:
  - the main run first: if <main_run> has a complete attempt of all three models (s2e_collect.run_dirs), those are used,
    even when a fill run exists;
  - otherwise the entry must be listed in <fills> (lines `<pdb_id> <fill_run>`), and all three models come from that
    one fill run (an entry is never mixed across runs); a fill run lacking any model is an error;
  - an entry with ligands that is complete nowhere is an error, unless --main-only is given: then every entry the main
    run did not complete is left out, and fills are ignored.
The fill runs used the same software, weights, inputs and settings on other GPUs (data/famlig_2026-11-10/platforms.csv
gives each entry's run and GPU). Entries without ligands keep their familiar runs. Writes <out_familiar_targets.csv>
and, next to it, runs.csv (pdb_id, platform, run) for every entry with ligands that was written.
Usage: python -I s2fl_collect_fill.py <familiar_targets.csv> <main_run> <S2 base> <fills.txt> <out_familiar_targets.csv>
       [--main-only]
"""
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # our own scripts dir; -I leaves it out
from s2e_collect import run_dirs  # noqa: E402


def main():
    args = sys.argv[1:]
    main_only = "--main-only" in args
    if main_only:
        args.remove("--main-only")
    fam_csv, main_run, base, fills_txt, out = args
    main_run, base = os.path.abspath(main_run), os.path.abspath(base)
    lig = {r["pdb_id"]: r["ligands"] for r in csv.DictReader(open(os.path.join(main_run, "famlig_entries.csv")))}
    fills = {}
    for line in open(fills_txt):
        if line.strip() and not line.startswith("#"):
            p, run = line.split()
            fills[p] = os.path.abspath(run)
    rows, plat, errors, left_out = [], [], [], []
    for r in csv.DictReader(open(fam_csv)):
        p = r["pdb_id"]
        if lig[p]:
            runs = run_dirs(main_run, "familiar", p)
            src = "main"
            if None in runs.values():
                if main_only:
                    left_out.append(p)
                    continue
                if p not in fills:
                    errors.append(f"{p}: incomplete in the main run and no fill")
                    continue
                runs = run_dirs(fills[p], "familiar", p)
                src = fills[p]
                if None in runs.values():
                    errors.append(f"{p}: fill run {src} lacks {[k for k, v in runs.items() if v is None]}")
                    continue
            r = {**r, **{k: os.path.relpath(v, base) for k, v in runs.items()}}
            plat.append({"pdb_id": p, "platform": "main" if src == "main" else os.path.basename(src),
                         "run": os.path.relpath(main_run if src == "main" else src, base)})
        rows.append(r)
    if errors:
        sys.exit("collect failed: " + "; ".join(errors))
    unused = [] if main_only else sorted(p for p in fills if p not in {x["pdb_id"] for x in plat if x["platform"] != "main"})
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    with open(os.path.join(os.path.dirname(os.path.abspath(out)), "runs.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["pdb_id", "platform", "run"])
        w.writeheader()
        w.writerows(plat)
    n_fill = sum(x["platform"] != "main" for x in plat)
    print(f"{len(rows)} interfaces; {len(plat)} with ligand runs ({len(plat) - n_fill} main run, {n_fill} fills: "
          f"{', '.join(x['pdb_id'] + '<-' + x['platform'] for x in plat if x['platform'] != 'main') or 'none'}); "
          f"left out (main-only): {', '.join(left_out) or 'none'}; listed fills not used (main run complete): "
          f"{'(ignored: --main-only)' if main_only else ', '.join(unused) or 'none'}")


if __name__ == "__main__":
    main()
