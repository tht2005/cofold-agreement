"""Gate G2: top-1 success rates (DockQ >= 0.23) against FoldBench's published numbers.

FoldBench (README, "Results on targets released after 2024-01", protein-protein): Boltz-2 70.54%,
Chai-1 66.95%, Protenix 64.80% (an older Protenix than v1). FoldBench ranks 5 seeds x 5 samples,
so K=25 is the like-for-like number; K=5 (seed 1) is what S2 uses. Pass: Boltz-2 within 10 points.

Usage: python -I s2_gate_g2.py <prep_dir> <scores_dir>
"""
import csv
import os
import sys

FOLDBENCH = {"B2": 70.54, "C1": 66.95, "P1": 64.80}
SUCCESS = 0.23


def main():
    prep, scores = sys.argv[1:3]
    preds = list(csv.DictReader(open(os.path.join(prep, "predictions.csv"))))
    nat = {(r["model_x"], r["iface"], r["x"]): r for r in csv.DictReader(open(os.path.join(scores, "dockq_nat.csv")))}
    by = {}
    for p in preds:
        by.setdefault((p["model"], p["iface"]), []).append(p)
    ifaces = sorted({p["iface"] for p in preds})
    kinds = {p["iface"]: p["kind"] for p in preds}
    print(f"{len(ifaces)} interfaces")
    for m in ("B2", "C1", "P1"):
        line = [m]
        for K, seeds in ((5, {1}), (25, set(range(1, 6)))):
            ok, ok_kind = 0, {"hetero": [0, 0], "homo": [0, 0]}
            for i in ifaces:
                cand = [p for p in by[(m, i)] if int(p["seed"]) in seeds]
                t = max(cand, key=lambda p: (float(p["ranking_score"]), -int(p["seed"]), -int(p["sample"])))
                s = float(nat[(m, i, f"s{t['seed']}_{t['sample']}")]["dockq"]) >= SUCCESS
                ok += s
                ok_kind[kinds[i]][0] += s
                ok_kind[kinds[i]][1] += 1
            rate = 100 * ok / len(ifaces)
            line.append(f"K={K}: {rate:.1f}% ({ok}/{len(ifaces)}; hetero {ok_kind['hetero'][0]}/{ok_kind['hetero'][1]}, "
                        f"homo {ok_kind['homo'][0]}/{ok_kind['homo'][1]})")
            if K == 25:
                line.append(f"FoldBench {FOLDBENCH[m]:.1f}% (diff {rate - FOLDBENCH[m]:+.1f})")
        print("  ".join(line))
    top0 = sum(1 for (m, i), ps in by.items()
               if max([p for p in ps if p["seed"] == "1"], key=lambda p: float(p["ranking_score"]))["sample"] == "0")
    print(f"seed-1 top-1 is sample_0 in {top0}/{len(by)} model-interface pairs")


if __name__ == "__main__":
    main()
