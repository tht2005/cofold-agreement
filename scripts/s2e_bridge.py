"""E+ bridge check (A8, analysis step 1): our re-runs of core entries against the release, on the same interfaces.

Per model: top-1 of seed 1 (K=5, highest ranking_score; ties: lowest sample) scored against the native, ours and the
release's. Pass if our success rate (DockQ >= 0.23) is within 10 points of the release's (G2's tolerance).
Also reported: per-interface agreement of the success labels, and the Spearman correlation of the top-1 DockQs.

Usage: python -I s2e_bridge.py <release_prep> <release_scores> <bridge_prep> <bridge_scores> [out_csv]
"""
import csv
import os
import sys

from scipy.stats import spearmanr

MODELS = ("B2", "C1", "P1")
SUCCESS = 0.23
TOL = 10.0


def top1_dockq(prep, scores):
    """{(model, iface): (dockq, kind)} for the seed-1 top-1; an interface whose top-1 has no score is left out."""
    nat = {(r["model_x"], r["iface"], r["x"]): r for r in csv.DictReader(open(os.path.join(scores, "dockq_nat.csv")))}
    by = {}
    for p in csv.DictReader(open(os.path.join(prep, "predictions.csv"))):
        if p["seed"] == "1":
            by.setdefault((p["model"], p["iface"]), []).append(p)
    out = {}
    for key, ps in by.items():
        t = max(ps, key=lambda p: (float(p["ranking_score"]), -int(p["sample"])))
        r = nat.get((key[0], key[1], f"s1_{t['sample']}"))
        if r is not None and r["dockq"] != "":
            out[key] = (float(r["dockq"]), t["kind"])
    return out


def main():
    rel_prep, rel_scores, our_prep, our_scores = sys.argv[1:5]
    out_csv = sys.argv[5] if len(sys.argv) > 5 else None
    rel, ours = top1_dockq(rel_prep, rel_scores), top1_dockq(our_prep, our_scores)
    rows, ok_all = [], True
    for m in MODELS:
        keys = sorted(k for k in ours if k[0] == m and k in rel)
        if not keys:
            print(f"{m}: no shared interfaces")
            continue
        yr = [rel[k][0] >= SUCCESS for k in keys]
        yo = [ours[k][0] >= SUCCESS for k in keys]
        n = len(keys)
        rr, ro = 100 * sum(yr) / n, 100 * sum(yo) / n
        agree = sum(a == b for a, b in zip(yr, yo))
        rho = spearmanr([rel[k][0] for k in keys], [ours[k][0] for k in keys]).statistic if n > 2 else float("nan")
        ok = abs(ro - rr) <= TOL
        ok_all &= ok
        print(f"{m}: n={n} release {rr:.1f}% ({sum(yr)}/{n})  ours {ro:.1f}% ({sum(yo)}/{n})  diff {ro - rr:+.1f}  "
              f"{'PASS' if ok else 'FAIL'}  labels agree {agree}/{n} (release-only success {sum(a and not b for a, b in zip(yr, yo))}, "
              f"ours-only {sum(b and not a for a, b in zip(yr, yo))})  Spearman {rho:.2f}")
        for k, a, b in zip(keys, yr, yo):
            rows.append({"model": m, "iface": k[1], "kind": rel[k][1], "dockq_release": f"{rel[k][0]:.4f}",
                         "dockq_ours": f"{ours[k][0]:.4f}", "success_release": int(a), "success_ours": int(b)})
    missing = sorted({k for k in ours if k not in rel})
    if missing:
        print(f"interfaces scored by us but not in the release scores: {missing}")
    print(f"bridge {'PASS' if ok_all else 'FAIL'} on {len({k[1] for k in ours})} interfaces")
    if out_csv and rows:
        with open(out_csv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)


if __name__ == "__main__":
    main()
