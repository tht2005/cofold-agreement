"""List the size-matched pairs of the familiar-control comparison, and the interfaces the matching leaves out.

Uses the same rows, sizes and matching rule as s2e_arm_checks.py (within each kind, 1:1 nearest neighbour on
log(size), without replacement, greedy smallest gap first, caliper 0.2), so its 73 pairs are the ones behind
the size-matched comparison in arm_checks.json.

Usage: python -I s2e_matched_pairs.py <core_prep> <core_scores> <s2_targets.csv> <novelty_labels.csv>
                                      <fam_prep> <fam_scores> <familiar_targets.csv> <novelty_familiar.csv>
                                      <entry_features.csv> <out_csv>
Writes one row per main-set or familiar interface: arm, interface, kind, size, matched (1/0), partner, and the
absolute difference of natural-log sizes for matched rows.
"""
import csv
import importlib.util
import os
import sys

import numpy as np

spec = importlib.util.spec_from_file_location(
    "ac", os.path.join(os.path.dirname(os.path.abspath(__file__)), "s2e_arm_checks.py"))
ac = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ac)


def main():
    cp, cs, ct, cn, fp, fs, ft, fn, feats_csv, out_csv = sys.argv[1:11]
    feats = {"core": {}, "familiar": {}}
    for r in csv.DictReader(open(feats_csv)):
        feats[r["arm"]][r["entry"]] = r
    core, fam = ac.arm(cp, cs, ct, cn, feats["core"]), ac.arm(fp, fs, ft, fn, feats["familiar"])
    rows = []
    for kind in ("hetero", "homo"):
        nov = [r for r in core if r["kind"] == kind]
        fam_k = [r for r in fam if r["kind"] == kind]
        mn, mf = ac.match(nov, fam_k)
        partner = {id(a): b for a, b in zip(mn, mf)}
        partner.update({id(b): a for a, b in zip(mn, mf)})
        for arm_name, group in (("main", nov), ("familiar", fam_k)):
            for r in group:
                p = partner.get(id(r))
                rows.append({"arm": arm_name, "iface": r["iface"], "kind": kind, "size": r["size"],
                             "matched": int(p is not None), "partner": p["iface"] if p else "",
                             "log_size_gap": f"{abs(np.log(r['size']) - np.log(p['size'])):.4f}" if p else ""})
    with open(out_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for kind in ("hetero", "homo"):
        for arm_name in ("main", "familiar"):
            g = [r for r in rows if r["kind"] == kind and r["arm"] == arm_name]
            m = [r["size"] for r in g if r["matched"]]
            print(f"{kind:6s} {arm_name:8s} {len(m):3d} of {len(g):3d} matched; median size of matched "
                  f"{np.median(m):.0f}, of all {np.median([r['size'] for r in g]):.0f}")


if __name__ == "__main__":
    main()
