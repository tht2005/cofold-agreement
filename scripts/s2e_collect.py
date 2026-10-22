"""Collect finished E+ runs into target tables that the core scripts read unchanged.

  familiar  <out_dir>/familiar_targets.csv: rows of eplus_targets.csv whose three runs are complete;
            natives are the RCSB assembly-1 files, unpacked to <out_dir>/ref/<pdb_id>.cif.
  bridge    <out_dir>/bridge_targets.csv: the core interfaces (rows of s2_targets.csv) of the bridge
            entries, with run_* pointing at our runs; natives stay FoldBench's reference files.
  novelty   <out_dir>/novelty_familiar.csv and novelty_bridge.csv in the layout of
            novelty_labels.csv (s2_endpoints.py needs one; E4 is not computed for E+).

Then, per arm:  S2_N_SEEDS=1 python -I s2_prep_structures.py <arm>_targets.csv <ref_dir> <prep_dir>
                python -I s2_score_dockq.py <prep_dir> <scores_dir> 32 nat,C5,A5
                python -I s2_endpoints.py ... --K 5 --tag eplus_<arm>

Usage: python -I s2e_collect.py <eplus_targets.csv> <s2_targets.csv> <novelty_labels.csv> <run_dir> <out_dir>
"""
import csv
import glob
import gzip
import os
import shutil
import sys
from collections import Counter

MODELS = {"B2": "boltz_results_{p}_colab_boltz2", "C1": "chai-1_results_{p}_colab_chai1",
          "P1": "protenix_v1_results_{p}_colab_protenix_v1"}


def whole_pdb(path):  # a file cut short (e.g. /data filled up mid-write) has no final END record
    if not os.path.exists(path):
        return False
    with open(path, "rb") as fh:
        fh.seek(max(0, os.path.getsize(path) - 400))
        lines = [l.strip() for l in fh.read().split(b"\n") if l.strip()]
    return bool(lines) and lines[-1].startswith(b"END")


def complete(d, pdb_id):
    summ = glob.glob(os.path.join(d, "*_results_summary.csv"))
    return all(whole_pdb(os.path.join(d, f"{pdb_id}_seed_1_sample_{k}.pdb")) for k in range(5)) \
        and bool(summ) and sum(1 for l in open(summ[0]) if l.strip()) >= 6  # header + 5 samples


def run_dirs(run_dir, arm, pdb_id):
    """Per model, the newest complete attempt. A rerun of a target does not overwrite: Thal-Kak writes each model
    to <name>_YYYY_MM_DD_HH_MM_SS when <name> exists, and a model that ran out of memory leaves a summary but no
    samples. Attempts are ordered by that timestamp (the first attempt has none), never by their scores."""
    out = {}
    for m, pat in MODELS.items():
        base = os.path.join(run_dir, "outputs", arm, pdb_id, "structure", pat.format(p=pdb_id))
        tries = sorted(glob.glob(base + "_20[0-9][0-9]_*"), reverse=True) + [base]
        out[f"run_{m}"] = next((os.path.join(t, "common") for t in tries if complete(os.path.join(t, "common"), pdb_id)),
                               None)
    return out


def write(rows, path):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def main():
    eplus_csv, s2_csv, novelty_csv, run_dir, out_dir = sys.argv[1:]
    os.makedirs(os.path.join(out_dir, "ref"), exist_ok=True)
    nov_fields = list(next(csv.DictReader(open(novelty_csv))).keys())

    def nov_row(iface, kind, n_chain):
        r = {k: "" for k in nov_fields}
        r.update({"iface": iface, "kind": kind, "hom_pre_1": int(n_chain > 0), "hom_pre_2": int(n_chain > 1),
                  "N_chain": n_chain, "W": 0})
        return r

    fam, why = [], Counter()
    for r in csv.DictReader(open(eplus_csv)):
        runs = run_dirs(run_dir, "familiar", r["pdb_id"])
        if None in runs.values():
            why["familiar incomplete"] += 1
            continue
        ref = os.path.join(out_dir, "ref", f"{r['pdb_id']}.cif")
        if not os.path.exists(ref):
            with gzip.open(r["native_cif"], "rb") as src, open(ref, "wb") as dst:
                shutil.copyfileobj(src, dst)
        fam.append({**r, **runs})
    bridge_ids = {os.path.basename(p)[:-5] for p in glob.glob(os.path.join(run_dir, "inputs", "bridge", "*.yaml"))}
    bri = []
    for r in csv.DictReader(open(s2_csv)):
        if r["pdb_id"] not in bridge_ids:
            continue
        runs = run_dirs(run_dir, "bridge", r["pdb_id"])
        if None in runs.values():
            why["bridge incomplete"] += 1
            continue
        bri.append({**r, **runs})
    core_nov = {r["iface"]: r for r in csv.DictReader(open(novelty_csv))}
    if fam:
        write(fam, os.path.join(out_dir, "familiar_targets.csv"))
        write([nov_row(f"{r['pdb_id']}_{r['chain_1']}_{r['chain_2']}", r["kind"], 2) for r in fam],
              os.path.join(out_dir, "novelty_familiar.csv"))
    if bri:
        write(bri, os.path.join(out_dir, "bridge_targets.csv"))
        write([core_nov[f"{r['pdb_id']}_{r['chain_1']}_{r['chain_2']}"] for r in bri],
              os.path.join(out_dir, "novelty_bridge.csv"))
    print(f"familiar interfaces {len(fam)} ({dict(Counter(r['kind'] for r in fam))}); "
          f"bridge interfaces {len(bri)} in {len({r['pdb_id'] for r in bri})} entries; skipped {dict(why)}")


if __name__ == "__main__":
    main()
