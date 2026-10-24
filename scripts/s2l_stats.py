"""Amendment A13(h) of the analysis protocol: chain-pair ipTM on the ligand reruns.

On the ligand-rerun interfaces, and pooled with the bridge interfaces (ligand-free reruns): AUROC of complex ipTM,
chain-pair ipTM of the predicted interface (pair) and A; Delta1_pair = AUROC(pair (+) A) - AUROC(pair), with
Delta1 = AUROC(ipTM (+) A) - AUROC(ipTM) and pair - ipTM, A - pair beside it. (+) is the rank average over the pooled
predictions of the set analysed, as in E2. Then each model's rerun top-1 success against the release's on the same
interfaces (paired). CIs: 95% percentile bootstrap over PDB entries, 10,000 draws, seed 20261023.

The top-1 is s2_endpoints' rule (highest ranking score, then lowest sample); its complex ipTM must equal the one in
the per-target table.

Usage: python -I s2l_stats.py <per_target_ligand.csv> <pair_iptm_ligand.csv> <prep_ligand/predictions.csv>
                              <per_target_eplus_bridge.csv> <pair_iptm_bridge.csv> <prep_bridge/predictions.csv>
                              <per_target_primary.csv> <out.json>
"""
import csv
import json
import os
import sys
from collections import defaultdict

import numpy as np
from scipy.stats import rankdata

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # our own scripts dir; -I leaves it out
from s2_extra_checks import MODELS, auroc, ci  # noqa: E402

SEED = 20261023


def rows(pt_csv, pair_csv, prep_csv, arm):
    """One row per model-interface pair: y, complex ipTM, pair ipTM of the top-1, A; n = protein chains of the top-1."""
    pair = {(r["model"], r["iface"], int(r["sample"])): r for r in csv.DictReader(open(pair_csv))}
    prep = defaultdict(list)
    for r in csv.DictReader(open(prep_csv)):
        if r["seed"] == "1":
            prep[(r["model"], r["iface"])].append(r)
    R = []
    for t in csv.DictReader(open(pt_csv)):
        for m in MODELS:
            top = max(prep[(m, t["iface"])], key=lambda p: (float(p["ranking_score"]), -int(p["sample"])))
            pr = pair[(m, t["iface"], int(top["sample"]))]
            assert abs(float(pr["iptm_release_csv"]) - float(t[f"iptm_{m}"])) < 1e-6, (m, t["iface"])
            R.append(dict(arm=arm, iface=t["iface"], entry=t["entry"], m=m, y=int(t[f"y_{m}"]),
                          iptm=float(t[f"iptm_{m}"]), pair=float(pr["pair_iptm"]), A=float(t[f"A_{m}"]),
                          n=int(top["n_chains"])))
    return R


def signals(R):
    y = np.array([r["y"] for r in R])
    S = {s: np.array([r[s] for r in R], float) for s in ("iptm", "pair", "A")}
    rk = {s: rankdata(v) / len(v) for s, v in S.items()}
    S["iptm+A"] = (rk["iptm"] + rk["A"]) / 2
    S["pair+A"] = (rk["pair"] + rk["A"]) / 2
    ent = np.array([r["entry"] for r in R])
    return y, S, {e: np.flatnonzero(ent == e) for e in sorted(set(ent))}


def analyse(R):
    y, S, groups = signals(R)
    out = {"n_interfaces": len(R) // 3, "n_entries": len(groups), "n_predictions": len(y),
           "n_failures": int((y == 0).sum()), "n_multichain": sum(r["n"] > 2 for r in R) // 3}
    for s in ("iptm", "pair", "A", "iptm+A", "pair+A"):
        out[f"auroc_{s}"] = ci(lambda ix, s=s: auroc(y[ix], S[s][ix]), groups, np.random.default_rng(SEED))
    for name, a, b in (("delta1_pair", "pair+A", "pair"), ("delta1", "iptm+A", "iptm"),
                       ("pair_minus_iptm", "pair", "iptm"), ("A_minus_pair", "A", "pair")):
        out[name] = ci(lambda ix, a=a, b=b: auroc(y[ix], S[a][ix]) - auroc(y[ix], S[b][ix]), groups,
                       np.random.default_rng(SEED))
    return out


def rerun_vs_release(pt_csv, primary_csv):
    rel = {r["iface"]: r for r in csv.DictReader(open(primary_csv))}
    T = list(csv.DictReader(open(pt_csv)))
    assert all(t["iface"] in rel for t in T)
    ent = np.array([t["entry"] for t in T])
    groups = {e: np.flatnonzero(ent == e) for e in sorted(set(ent))}
    out = {}
    for m in MODELS:
        a = np.array([int(t[f"y_{m}"]) for t in T])
        b = np.array([int(rel[t["iface"]][f"y_{m}"]) for t in T])
        out[m] = {"rerun": float(a.mean()), "release": float(b.mean()),
                  "n_rerun_only": int(((a == 1) & (b == 0)).sum()), "n_release_only": int(((a == 0) & (b == 1)).sum()),
                  "diff": ci(lambda ix: a[ix].mean() - b[ix].mean(), groups, np.random.default_rng(SEED))}
    return out


def main():
    lig_pt, lig_pair, lig_prep, br_pt, br_pair, br_prep, primary, out_json = sys.argv[1:]
    L = rows(lig_pt, lig_pair, lig_prep, "ligand")
    B = rows(br_pt, br_pair, br_prep, "bridge")
    shared = {r["iface"] for r in L} & {r["iface"] for r in B}
    assert not shared, shared
    res = {"ligand": analyse(L), "ligand_multichain": analyse([r for r in L if r["n"] > 2]),
           "pooled": analyse(L + B), "rerun_vs_release": rerun_vs_release(lig_pt, primary)}
    json.dump(res, open(out_json, "w"), indent=1)
    f = lambda d: f"{d['est']:+.3f} [{d['lo']:+.3f}, {d['hi']:+.3f}]"  # noqa: E731
    for k in ("ligand", "ligand_multichain", "pooled"):
        d = res[k]
        print(f"{k}: {d['n_interfaces']} interfaces, {d['n_entries']} entries, {d['n_predictions']} predictions, "
              f"{d['n_failures']} failures, {d['n_multichain']} interfaces with >2 protein chains")
        for s in ("iptm", "pair", "A", "iptm+A", "pair+A"):
            print(f"   AUROC {s:7s} {f(d[f'auroc_{s}'])}")
        for s in ("delta1_pair", "delta1", "pair_minus_iptm", "A_minus_pair"):
            print(f"   {s:16s} {f(d[s])}")
    for m, d in res["rerun_vs_release"].items():
        print(f"top-1 success {m}: rerun {d['rerun']:.3f}, release {d['release']:.3f}, diff {f(d['diff'])} "
              f"(rerun only {d['n_rerun_only']}, release only {d['n_release_only']})")


if __name__ == "__main__":
    main()
