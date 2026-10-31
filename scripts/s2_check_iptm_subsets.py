"""Post-hoc check of the ipTM level by subset (computed 22 Oct 2026 with no rule written first; protocol note N2).

The release gives only complex-level ipTM (all inter-chain pairs of the predicted complex), while correctness and A
concern one chain pair. When a run has two protein chains and no ligands, complex ipTM is the interface's own ipTM
(one such entry, 9C68, also holds a 6-nucleotide RNA, which the protein-chain count does not see). This script
recomputes E2's AUROCs, Delta1 = AUROC(ipTM + A) - AUROC(ipTM) and AUROC(A) - AUROC(ipTM) on all 122 interfaces and
on five subsets by number of protein chains and presence of ligands. The paper quotes the "2 chains, no ligands"
block: AUROC 0.920 for ipTM and 0.926 for A, and Delta1 +0.039 [-0.009, 0.093].

Chains: the most protein chains among an interface's seed-1 predictions (predictions.csv n_chains). Ligands: the
entry's release run has a non-water HETATM residue (entry_features.csv, core arm). + is the rank average over the
pooled predictions of each subset, as in E2. CIs: 95% percentile bootstrap over PDB entries, 10,000 draws; the
generator is seeded with 1 for every subset, as in the 22 Oct run (the other post-hoc checks use 20261023).

Usage: python -I s2_check_iptm_subsets.py <prep/predictions.csv> <entry_features.csv> <per_target_primary.csv>
Prints the six blocks to stdout.
"""
import collections
import csv
import os
import sys

import numpy as np
from scipy.stats import rankdata

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # our own scripts dir; -I leaves it out
import s2_endpoints as ep  # noqa: E402

MODELS = ("B2", "C1", "P1")
SEED = 1  # as in the 22 Oct run


def main():
    pred_csv, features_csv, per_target_csv = sys.argv[1:4]
    nc = collections.defaultdict(int)
    for r in csv.DictReader(open(pred_csv)):
        if r["seed"] == "1":
            nc[r["iface"]] = max(nc[r["iface"]], int(r["n_chains"]))
    lig = {r["entry"]: int(r["ligands"]) for r in csv.DictReader(open(features_csv)) if r["arm"] == "core"}
    T = list(csv.DictReader(open(per_target_csv)))

    def fmt(d):
        return f"{d['est']:.3f} [{d['lo']:.3f}, {d['hi']:.3f}]"

    def run(name, keep):
        S = [t for t in T if keep(t)]
        rows = [(t, m) for t in S for m in MODELS]
        y = np.array([int(t[f"y_{m}"]) for t, m in rows])
        sig = {s: np.array([float(t[f"{s}_{m}"]) for t, m in rows]) for s in ("iptm", "r", "A", "C")}
        pr = {s: rankdata(v) / len(v) for s, v in sig.items()}
        sig["iptm+A"] = (pr["iptm"] + pr["A"]) / 2
        ent = np.array([t["entry"] for t, m in rows])
        groups = {e: np.flatnonzero(ent == e) for e in sorted(set(ent))}
        rng = np.random.default_rng(SEED)
        out = {s: fmt(ep.ci(lambda ix, s=s: ep.auroc(y[ix], sig[s][ix]), groups, rng)) for s in ("iptm", "r", "C", "A")}
        d1 = fmt(ep.ci(lambda ix: ep.auroc(y[ix], sig["iptm+A"][ix]) - ep.auroc(y[ix], sig["iptm"][ix]), groups, rng))
        dA = fmt(ep.ci(lambda ix: ep.auroc(y[ix], sig["A"][ix]) - ep.auroc(y[ix], sig["iptm"][ix]), groups, rng))
        print(f"{name}: {len(S)} interfaces, {len(groups)} entries, {len(y)} predictions, {int((y == 0).sum())} failures")
        for k, v in out.items():
            print(f"   AUROC {k:5s} {v}")
        print(f"   delta1 (ipTM+A - ipTM) {d1}\n   A - ipTM               {dA}")

    run("all 122", lambda t: True)
    run("2 chains, no ligands", lambda t: nc[t["iface"]] == 2 and lig[t["entry"]] == 0)
    run("2 chains, any ligands", lambda t: nc[t["iface"]] == 2)
    run("no ligands, any chains", lambda t: lig[t["entry"]] == 0)
    run("more than 2 chains, no ligands", lambda t: nc[t["iface"]] > 2 and lig[t["entry"]] == 0)
    run("more than 2 chains, any ligands", lambda t: nc[t["iface"]] > 2)


if __name__ == "__main__":
    main()
