"""Side-by-side of the core (novel) and E+ familiar endpoints, per kind; descriptive only (no between-arm test).
Usage: python -I s2e_side_by_side.py <core_endpoints_dir> <familiar_endpoints_dir>
"""
import json
import os
import sys

core, fam = sys.argv[1:3]
ARMS = [("novel all", core, "primary"), ("familiar all", fam, "eplus_familiar"),
        ("novel hetero", core, "hetero"), ("familiar hetero", fam, "eplus_familiar_hetero"),
        ("novel homo", core, "homo"), ("familiar homo", fam, "eplus_familiar_homo")]


def f(x):
    return f"{x['est']:.3f} [{x['lo']:.3f}, {x['hi']:.3f}]"


print("arm | n | success B2/C1/P1 | E1 joint fail (mean of pairs) | all three fail | AUROC ipTM | AUROC A | "
      "delta1 (ipTM+A - ipTM) | E3 medoid - max rank-ipTM")
for name, d, tag in ARMS:
    p = os.path.join(d, f"endpoints_{tag}.json")
    if not os.path.exists(p):
        print(name, "| missing"); continue
    j = json.load(open(p))
    s = "/".join(f"{j['success_rate'][m]['est']:.2f}" for m in ("B2", "C1", "P1"))
    jf = sum(j["E1"][k]["joint_failure"]["est"] for k in ("B2-C1", "B2-P1", "C1-P1")) / 3
    a3 = j["E1"]["all_three_fail"]
    a3 = a3["est"] if isinstance(a3, dict) and "est" in a3 else a3
    print(f"{name} | {j['n_interfaces']} | {s} | {jf:.3f} | {json.dumps(a3, default=str)[:60]} | "
          f"{f(j['E2']['auroc']['iptm'])} | {f(j['E2']['auroc']['A'])} | {f(j['E2']['delta1_iptmA_minus_iptm'])} | "
          f"{f(j['E3']['medoid_minus_max_rank_iptm'])}")
