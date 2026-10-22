"""Robustness check: between-model agreement on the whole assembly instead of the predicted interface.

For each entry and ordered model pair (m, n), the DockQ GlobalDockQ (mean DockQ over all interfaces of the
reference) of m's seed-1 top-1 whole assembly against n's, maximised over every chain mapping as DockQ's own main()
does (up to 20 sequence mismatches allowed if no exact match). A reference without an interface scores 0 (A4).
Entries with more than MAX_MAPS chain mappings are left out and listed (exhaustive search is infeasible there).

Writes <out_dir>/dockq_A5.csv in the layout of s2_score_dockq.py (dockq = GlobalDockQ, one row per interface of the
entry, since the top-1s are per entry), next to symlinks to the arm's dockq_nat.csv and dockq_C5.csv, so that
s2_endpoints.py can read <out_dir> as a scores dir. Also writes <out_dir>/targets_kept.csv (targets minus left-out
entries) for running s2_endpoints.py on the same subset with either agreement.
Usage: python -I s2_assembly_agreement.py <prep_dir> <scores_dir> <targets.csv> <out_dir> [n_proc]
"""
import csv
import itertools
import logging
import math
import os
import sys
from collections import Counter
from multiprocessing import Pool

import gemmi
from DockQ.DockQ import get_all_chain_maps, group_chains, load_PDB, run_on_all_native_interfaces

logging.disable(logging.CRITICAL)
MODELS = ("B2", "C1", "P1")
MAX_MAPS = 5040
FIELDS = ["kind", "iface", "model_x", "x", "model_y", "y", "dockq", "fnat", "irmsd", "lrmsd",
          "mapping", "n_maps", "mismatch_allowed", "ca_rmsd_A", "ca_cov_A", "ca_rmsd_B", "ca_cov_B", "error"]


def n_maps(path):
    st = gemmi.read_structure(path)
    seqs = Counter(gemmi.one_letter_code([r.name for r in ch]) for ch in st[0])
    return math.prod(math.factorial(k) for k in seqs.values())


def global_dockq(job):
    entry, mx, x, my, y, xpath, ypath = job
    try:
        model, native = load_PDB(xpath), load_PDB(ypath)
        mch, nch = [c.id for c in model], [c.id for c in native]
        clusters = None
        for allowed in (0, 20):
            try:
                clusters, reverse = group_chains(model, native, mch, nch, allowed)
                break
            except SystemExit:
                continue
        if clusters is None:
            raise RuntimeError("no model chain matches a native chain")
        best, count = (-1.0, None), 0
        for cmap in get_all_chain_maps(clusters, {}, reverse, mch, nch):
            count += 1
            res, total = run_on_all_native_interfaces(model, native, chain_map=cmap)
            if res and total > best[0]:
                best = (total, res)
        if best[1] is None:  # the reference has no interface: A4
            return entry, mx, x, my, y, 0.0, count, allowed, "no native interface"
        return entry, mx, x, my, y, best[0] / len(best[1]), count, allowed, ""
    except Exception as e:  # recorded, never dropped
        return entry, mx, x, my, y, 0.0, 0, "", f"{type(e).__name__}: {e}"[:200]


def main():
    prep, scores, targets, out = sys.argv[1:5]
    n_proc = int(sys.argv[5]) if len(sys.argv) > 5 else 16
    os.makedirs(out, exist_ok=True)
    preds = list(csv.DictReader(open(os.path.join(prep, "predictions.csv"))))
    top, ifaces = {}, {}
    for p in preds:
        if p["seed"] != "1":
            continue
        k = (p["model"], p["pdb_id"])
        if k not in top or (float(p["ranking_score"]), -int(p["sample"])) > (float(top[k]["ranking_score"]), -int(top[k]["sample"])):
            top[k] = p
        ifaces.setdefault(p["pdb_id"], set()).add(p["iface"])
    path = lambda m, e: os.path.join(prep, "pred", m, e, f"s1_{top[(m, e)]['sample']}.pdb")
    left_out = sorted(e for e in ifaces if n_maps(path("B2", e)) > MAX_MAPS)
    jobs = [(e, m, f"s1_{top[(m, e)]['sample']}", n, f"s1_{top[(n, e)]['sample']}", path(m, e), path(n, e))
            for e in sorted(ifaces) if e not in left_out for m, n in itertools.permutations(MODELS, 2)]
    with Pool(n_proc) as pool:
        res = pool.map(global_dockq, jobs, chunksize=1)
    rows = []
    for e, mx, x, my, y, g, count, allowed, err in res:
        for i in sorted(ifaces[e]):
            rows.append({"kind": "A5", "iface": i, "model_x": mx, "x": x, "model_y": my, "y": y, "dockq": f"{g:.4f}",
                         "n_maps": count, "mismatch_allowed": allowed,
                         "error": "" if err == "no native interface" else err})
    with open(os.path.join(out, "dockq_A5.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(rows)
    for k in ("nat", "C5"):
        link = os.path.join(out, f"dockq_{k}.csv")
        if not os.path.lexists(link):
            os.symlink(os.path.abspath(os.path.join(scores, f"dockq_{k}.csv")), link)
    kept = [r for r in csv.DictReader(open(targets)) if r["pdb_id"] not in left_out]
    with open(os.path.join(out, "targets_kept.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(kept[0]))
        w.writeheader()
        w.writerows(kept)
    n_err = sum(1 for r in res if r[8] and r[8] != "no native interface")
    n_none = sum(1 for r in res if r[8] == "no native interface")
    print(f"entries {len(ifaces)}, left out (> {MAX_MAPS} chain maps): {left_out}; jobs {len(jobs)}, errors {n_err}, "
          f"reference without interface {n_none}, mismatches allowed {sum(1 for r in res if r[7] == 20)}; "
          f"interfaces kept {len(kept)}")


if __name__ == "__main__":
    main()
