"""Post-hoc check of two weak points raised by mock reviewers (31 Oct 2026), computed with no rule written first.
The paper quotes one number from it: Delta1 without Boltz-2 (w1.pooled_without_B2.delta1).

W1: the gain of agreement A over ipTM is clear per model only for Boltz-2.
W2: "the models fail together" rests on homomeric interfaces.

Reuses the AUROC, entry-bootstrap CI and pooling code of s2_extra_checks.py (10,000 entry draws, seed 20261023 for
every statistic, as s2_direct_contrasts.py). First reproduces published numbers as a check.

Usage: python -I s2_weakpoints.py <per_target_primary.csv> <label_support.csv> <out.json>
       [<per_target_ligand.csv> <pair_iptm_ligand.csv> <prep_ligand/predictions.csv>
        <per_target_eplus_bridge.csv> <pair_iptm_bridge.csv> <prep_bridge/predictions.csv>]
The optional six files add W1 per model on the reruns (ligand + bridge) with chain-pair ipTM, via s2l_stats.rows.
"""
import csv
import itertools
import json
import os
import sys

import numpy as np
from scipy.stats import binom, rankdata

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # our own scripts dir; -I leaves it out
from s2_extra_checks import MODELS, auroc, ci, load, pooled  # noqa: E402

SEED = 20261023
AGREE = 0.23


def f3(v):
    return f"{v['est']:+.3f} [{v['lo']:+.3f}, {v['hi']:+.3f}]"


def model_groups(T):
    entries = sorted({r["entry"] for r in T})
    return {e: np.array([k for k, r in enumerate(T) if r["entry"] == e]) for e in entries}


def w1(T):
    res = {}
    P, groups, y, S = pooled(T)
    # check: published pooled numbers
    assert abs(auroc(y, S["iptm+A"]) - auroc(y, S["iptm"]) - 0.092) < 1e-3
    # (a) per model, within-model ranks as in s2_endpoints E2 per_model
    g = model_groups(T)
    per = {}
    for m in MODELS:
        ym = np.array([r[f"y_{m}"] for r in T])
        sm = {s: np.array([r[f"{s}_{m}"] for r in T], float) for s in ("iptm", "A", "r")}
        sm["O"] = np.array([np.mean([r[f"r_{n}"] for n in MODELS if n != m]) for r in T])
        rk = {s: rankdata(v) for s, v in sm.items()}
        sm["iptm+A"] = rk["iptm"] + rk["A"]
        sm["iptm+O"] = rk["iptm"] + rk["O"]
        au = {s: auroc(ym, v) for s, v in sm.items()}
        d = lambda a, b: ci(lambda ix: auroc(ym[ix], sm[a][ix]) - auroc(ym[ix], sm[b][ix]), g,
                            np.random.default_rng(SEED))
        per[m] = {"n_fail": int((1 - ym).sum()), "auroc": au,
                  "misranked": {s: 1 - au[s] for s in ("iptm", "A", "iptm+A")},
                  "share_of_iptm_misranking_removed_by_iptm+A": (au["iptm+A"] - au["iptm"]) / (1 - au["iptm"]),
                  "A_minus_iptm": d("A", "iptm"), "delta1": d("iptm+A", "iptm"),
                  "A_minus_O": d("A", "O"), "iptmA_minus_iptmO": d("iptm+A", "iptm+O")}
        # confident failures: failures whose ipTM is above the median ipTM of the model's successes
        med = np.median(sm["iptm"][ym == 1])
        conf = [k for k in range(len(T)) if ym[k] == 0 and sm["iptm"][k] >= med]
        per[m]["confident_failures"] = {"median_success_iptm": float(med), "n": len(conf),
                                        "n_homo": sum(T[k]["kind"] == "homo" for k in conf),
                                        "n_low_A": sum(sm["A"][k] < AGREE for k in conf)}
        per[m]["auroc_iptm_by_kind"] = {kd: auroc(ym[[r["kind"] == kd for r in T]],
                                                  sm["iptm"][[r["kind"] == kd for r in T]]) for kd in ("homo", "hetero")}
    res["per_model"] = per
    # (b) pooled without Boltz-2: ranks recomputed on the Chai-1 + Protenix-v1 pairs
    keep = np.array([m != "B2" for _, m in P])
    idx = np.where(keep)[0]
    pos = {j: i for i, j in enumerate(idx)}
    g2 = {e: np.array([pos[j] for j in ix if j in pos]) for e, ix in groups.items()}
    y2 = y[idx]
    S2 = {s: S[s][idx] for s in ("iptm", "A", "r")}
    pr = {s: rankdata(v) / len(v) for s, v in S2.items()}
    S2["iptm+A"] = (pr["iptm"] + pr["A"]) / 2
    S2["r+A"] = (pr["r"] + pr["A"]) / 2
    rng = lambda: np.random.default_rng(SEED)
    res["pooled_without_B2"] = {
        "n_pairs": len(idx), "n_fail": int((1 - y2).sum()),
        "auroc": {s: auroc(y2, v) for s, v in S2.items()},
        "delta1": ci(lambda ix: auroc(y2[ix], S2["iptm+A"][ix]) - auroc(y2[ix], S2["iptm"][ix]), g2, rng()),
        "delta1_rank_iptm": ci(lambda ix: auroc(y2[ix], S2["r+A"][ix]) - auroc(y2[ix], S2["r"][ix]), g2, rng())}
    # (c) all three models, with rank-transformed ipTM r in place of raw ipTM
    prr = {s: rankdata(S[s]) / len(S[s]) for s in ("r", "A")}
    rA = (prr["r"] + prr["A"]) / 2
    res["pooled_rank_iptm"] = {"auroc_r": auroc(y, S["r"]), "auroc_r+A": auroc(y, rA),
                               "delta1_r": ci(lambda ix: auroc(y[ix], rA[ix]) - auroc(y[ix], S["r"][ix]), groups, rng())}
    return res


def w2(T, support):
    res = {}
    for kd in ("homo", "hetero"):
        Tk = [r for r in T if r["kind"] == kd]
        n = len(Tk)
        fails = {m: sum(1 - r[f"y_{m}"] for r in Tk) for m in MODELS}
        pairs = {}
        shared_num = shared_den = 0
        for m, o in itertools.combinations(MODELS, 2):
            j = sum((1 - r[f"y_{m}"]) * (1 - r[f"y_{o}"]) for r in Tk)
            agree = sum((1 - r[f"y_{m}"]) * (1 - r[f"y_{o}"]) * (r[f"A_{m}{o}"] >= AGREE) for r in Tk)
            pairs[f"{m}-{o}"] = {"joint": j, "expected_if_independent": fails[m] * fails[o] / n, "same_wrong": agree}
            shared_num += 2 * j
            shared_den += fails[m] + fails[o]
        res[kd] = {"n": n, "fails": fails, "pairs": pairs, "shared_fraction": shared_num / shared_den,
                   "all_three_fail": sum(all(1 - r[f"y_{m}"] for m in MODELS) for r in Tk)}
    # bootstrap CI of the shared fraction in each kind (entries resampled within kind)
    for kd in ("homo", "hetero"):
        Tk = [r for r in T if r["kind"] == kd]
        F = np.array([[1 - r[f"y_{m}"] for m in MODELS] for r in Tk], float)
        g = model_groups(Tk)

        def shared(ix):
            num = den = 0.0
            for a, b in itertools.combinations(range(3), 2):
                num += 2 * np.sum(F[ix, a] * F[ix, b])
                den += np.sum(F[ix, a]) + np.sum(F[ix, b])
            return num / den if den else np.nan
        res[kd]["shared_fraction_ci"] = ci(shared, g, np.random.default_rng(SEED))
    # heteromer joint failures if heteromers shared failures as homomers do: J ~ Binomial(f_m, p_homo) per pair
    p = res["homo"]["shared_fraction"]
    het = res["hetero"]
    res["hetero_if_homo_like"] = {}
    for key, v in het["pairs"].items():
        m, o = key.split("-")
        k = min(het["fails"][m], het["fails"][o])
        res["hetero_if_homo_like"][key] = {"expected": k * p, "P(J<=obs)": float(binom.cdf(v["joint"], k, p))}
    # label support (PISA-stable and in the depositors' assembly, or EM) among homomers
    sup = {r["iface"]: r["support"] for r in csv.DictReader(open(support))}
    for lab in ("supported", "other"):
        Tk = [r for r in T if r["kind"] == "homo" and ((sup.get(r["iface"]) == "supported") == (lab == "supported"))]
        n = len(Tk)
        fails = {m: sum(1 - r[f"y_{m}"] for r in Tk) for m in MODELS}
        num = den = 0
        for m, o in itertools.combinations(MODELS, 2):
            j = sum((1 - r[f"y_{m}"]) * (1 - r[f"y_{o}"]) for r in Tk)
            num += 2 * j
            den += fails[m] + fails[o]
        res[f"homo_{lab}"] = {"n": n, "fails": fails, "shared_fraction": num / den if den else None,
                              "all_three_fail": sum(all(1 - r[f"y_{m}"] for m in MODELS) for r in Tk)}
    res["support_values"] = sorted(set(sup.values()))
    return res


def w1_reruns(args):
    """Per model on the reruns (ligand + bridge): complex ipTM, chain-pair ipTM of the top-1, A; pair+A - pair."""
    from s2l_stats import rows
    R = rows(*args[0:3], "ligand") + rows(*args[3:6], "bridge")
    res = {}
    for m in MODELS:
        Rm = [r for r in R if r["m"] == m]
        y = np.array([r["y"] for r in Rm])
        S = {s: np.array([r[s] for r in Rm], float) for s in ("iptm", "pair", "A")}
        rk = {s: rankdata(v) for s, v in S.items()}
        S["pair+A"] = rk["pair"] + rk["A"]
        ent = np.array([r["entry"] for r in Rm])
        g = {e: np.flatnonzero(ent == e) for e in sorted(set(ent))}
        d = lambda a, b: ci(lambda ix: auroc(y[ix], S[a][ix]) - auroc(y[ix], S[b][ix]), g, np.random.default_rng(SEED))
        res[m] = {"n": len(Rm), "n_fail": int((y == 0).sum()), "auroc": {s: auroc(y, v) for s, v in S.items()},
                  "pair_minus_iptm": d("pair", "iptm"), "A_minus_pair": d("A", "pair"), "delta1_pair": d("pair+A", "pair")}
    return res


def main():
    T = load(sys.argv[1])
    out = {"w1": w1(T), "w2": w2(T, sys.argv[2])}
    if len(sys.argv) == 10:
        out["w1_reruns"] = w1_reruns(sys.argv[4:10])
    json.dump(out, open(sys.argv[3], "w"), indent=1, default=float)
    a = out["w1"]
    print("W1 per model: AUROC ipTM / A / ipTM+A | A - ipTM | delta1 (ipTM+A - ipTM) | share of ipTM misranking removed")
    for m, v in a["per_model"].items():
        au = v["auroc"]
        print(f"  {m} (fail {v['n_fail']}): {au['iptm']:.3f} / {au['A']:.3f} / {au['iptm+A']:.3f} | {f3(v['A_minus_iptm'])}"
              f" | {f3(v['delta1'])} | {v['share_of_iptm_misranking_removed_by_iptm+A']:.0%}")
        print(f"     O (others' rank ipTM) {au['O']:.3f}; A - O {f3(v['A_minus_O'])}; ipTM+A - ipTM+O {f3(v['iptmA_minus_iptmO'])}")
        print(f"     ipTM AUROC homo {v['auroc_iptm_by_kind']['homo']:.3f}, hetero {v['auroc_iptm_by_kind']['hetero']:.3f};"
              f" confident failures {v['confident_failures']}")
    b = a["pooled_without_B2"]
    print(f"W1 pooled without B2 ({b['n_pairs']} pairs, {b['n_fail']} fail): AUROC {json.dumps({k: round(x, 3) for k, x in b['auroc'].items()})};"
          f" delta1 {f3(b['delta1'])}; with rank ipTM {f3(b['delta1_rank_iptm'])}")
    c = a["pooled_rank_iptm"]
    print(f"W1 pooled, rank ipTM: AUROC r {c['auroc_r']:.3f}, r+A {c['auroc_r+A']:.3f}; delta1_r {f3(c['delta1_r'])}")
    w = out["w2"]
    for kd in ("homo", "hetero"):
        v = w[kd]
        print(f"W2 {kd}: n {v['n']}, fails {v['fails']}, all three fail {v['all_three_fail']},"
              f" shared fraction {v['shared_fraction']:.2f} CI {f3(v['shared_fraction_ci'])}")
        for key, p in v["pairs"].items():
            print(f"     {key}: joint {p['joint']} (independent {p['expected_if_independent']:.2f}), same wrong {p['same_wrong']}")
    print("W2 hetero if homo-like sharing:", json.dumps(w["hetero_if_homo_like"]))
    for lab in ("supported", "other"):
        print(f"W2 homo {lab}:", json.dumps(w[f"homo_{lab}"]))
    print("support values:", w["support_values"])
    for m, v in out.get("w1_reruns", {}).items():
        au = v["auroc"]
        print(f"W1 reruns {m} ({v['n']} interfaces, {v['n_fail']} fail): AUROC complex ipTM {au['iptm']:.3f}, pair ipTM {au['pair']:.3f},"
              f" A {au['A']:.3f}, pair+A {au['pair+A']:.3f} | pair - ipTM {f3(v['pair_minus_iptm'])} | A - pair {f3(v['A_minus_pair'])}"
              f" | pair+A - pair {f3(v['delta1_pair'])}")


if __name__ == "__main__":
    main()
