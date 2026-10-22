"""Amendment A11 (docs/report/s2_protocol.tex): four post-hoc checks asked for by mock reviewers.

Rules were fixed in the protocol before any of these numbers was computed. All CIs: 95% percentile bootstrap over PDB
entries (10,000 draws; an entry's interfaces move together), seed 20261022.

(a) Equal-information baseline: O = mean of the other two models' rank-transformed ipTM r_n (sensitivity: their
    minimum, and the mean of their raw ipTM). AUROC(A) - AUROC(O) and the primary
    D_eq = AUROC(ipTM (+) A) - AUROC(ipTM (+) O), pooled pairs, ranks pooled as in E2. Core and familiar sets.
(b) Agreement threshold tau in {0.10, 0.23, 0.49}: agreeing joint failures, triple failures agreeing in all pairs,
    fraction correct among top-1s that agree with at least one other model. Descriptive.
(c) Doubtful labels: drop 8JYV A-A-2 and 8J49 B-C; recompute the main endpoints with r_m re-ranked within the set.
(d) Decision view: flag the round(f N) pooled predictions with the lowest signal (ties by one fixed random order),
    f in {0.10, 0.20, f0 = pooled failure rate}; precision and recall; primary recall(A) - recall(ipTM) at f0.

Before anything new, the script reproduces E2's AUROCs, Delta1 and the 15 of 93 count on the full core set.

Usage: python -I s2_extra_checks.py <per_target_primary.csv> <per_target_eplus_familiar.csv> <out_dir>
Writes <out_dir>/extra_checks.json and prints a summary.
"""
import csv
import itertools
import json
import os
import sys

import numpy as np
from scipy.stats import rankdata

MODELS = ("B2", "C1", "P1")
PAIRS = list(itertools.combinations(MODELS, 2))
N_BOOT = 10_000
SEED = 20261022
SUCCESS = 0.23
DOUBTFUL = {"8jyv-assembly1_A_A-2", "8j49-assembly1_B_C"}
NUM = ("q", "iptm", "C", "A", "r", "y")


def auroc(y, s):
    y = np.asarray(y, bool)
    n1, n0 = y.sum(), (~y).sum()
    if n1 == 0 or n0 == 0:
        return np.nan
    r = rankdata(s)
    return (r[y].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def ci(stat_fn, groups, rng, n_boot=N_BOOT):
    keys = list(groups)
    point = stat_fn(np.concatenate([groups[k] for k in keys]))
    vals = []
    for _ in range(n_boot):
        pick = rng.integers(0, len(keys), len(keys))
        vals.append(stat_fn(np.concatenate([groups[keys[j]] for j in pick])))
    lo, hi = np.nanpercentile(np.asarray(vals, float), [2.5, 97.5])
    return {"est": float(point), "lo": float(lo), "hi": float(hi)}


def load(path):
    T = []
    for row in csv.DictReader(open(path)):
        r = {"iface": row["iface"], "entry": row["entry"], "kind": row["kind"]}
        for k, v in row.items():
            if k.split("_")[0] in NUM and k not in ("iface", "entry", "kind"):
                r[k] = float(v)
        T.append(r)
    return T


def rerank(T):
    """r_m = empirical CDF of model m's ipTM within the set analysed (as in s2_endpoints)."""
    for m in MODELS:
        v = np.array([r[f"iptm_{m}"] for r in T])
        ecdf = np.array([(v <= x).mean() for x in v])
        for r, e in zip(T, ecdf):
            r[f"r_{m}"] = float(e)


def pooled(T):
    """Pooled model-interface pairs in s2_endpoints order, with signals and pooled ranks."""
    P = [(k, m) for k in range(len(T)) for m in MODELS]
    entries = sorted({r["entry"] for r in T})
    groups = {e: np.array([j for j, (k, _) in enumerate(P) if T[k]["entry"] == e]) for e in entries}
    y = np.array([T[k][f"y_{m}"] for k, m in P]).astype(int)
    S = {s: np.array([T[k][f"{s}_{m}"] for k, m in P], float) for s in ("iptm", "C", "A", "r")}
    others = lambda k, m: [n for n in MODELS if n != m]
    S["O_mean_r"] = np.array([np.mean([T[k][f"r_{n}"] for n in others(k, m)]) for k, m in P])
    S["O_min_r"] = np.array([np.min([T[k][f"r_{n}"] for n in others(k, m)]) for k, m in P])
    S["O_mean_iptm"] = np.array([np.mean([T[k][f"iptm_{n}"] for n in others(k, m)]) for k, m in P])
    pr = {s: rankdata(v) / len(v) for s, v in S.items()}
    S["iptm+A"] = (pr["iptm"] + pr["A"]) / 2
    S["iptm+C"] = (pr["iptm"] + pr["C"]) / 2
    for o in ("O_mean_r", "O_min_r", "O_mean_iptm"):
        S[f"iptm+{o}"] = (pr["iptm"] + pr[o]) / 2
    return P, groups, y, S


def tgroups(T):
    entries = sorted({r["entry"] for r in T})
    return {e: np.array([k for k, r in enumerate(T) if r["entry"] == e]) for e in entries}


def agree_counts(T, tau):
    out, tot_a, tot_b = {}, 0, 0
    for m, n in PAIRS:
        both = [r for r in T if not r[f"y_{m}"] and not r[f"y_{n}"]]
        a = sum(r[f"A_{m}{n}"] >= tau for r in both)
        out[f"{m}-{n}"] = f"{a}/{len(both)}"
        tot_a, tot_b = tot_a + a, tot_b + len(both)
    triple = [r for r in T if not any(r[f"y_{m}"] for m in MODELS)]
    out["summed"] = f"{tot_a}/{tot_b}"
    out["triple_fail_all_pairs_agree"] = f"{sum(all(r[f'A_{m}{n}'] >= tau for m, n in PAIRS) for r in triple)}/{len(triple)}"
    return out, tot_a, tot_b


def check_a(T, rng):
    P, groups, y, S = pooled(T)
    res = {"n_pairs": len(P), "n_fail": int((1 - y).sum()),
           "auroc": {s: ci(lambda ix, s=s: auroc(y[ix], S[s][ix]), groups, rng)
                     for s in ("iptm", "r", "A", "O_mean_r", "O_min_r", "O_mean_iptm", "iptm+A",
                               "iptm+O_mean_r", "iptm+O_min_r", "iptm+O_mean_iptm")}}
    for o in ("O_mean_r", "O_min_r", "O_mean_iptm"):
        res[f"A_minus_{o}"] = ci(lambda ix, o=o: auroc(y[ix], S["A"][ix]) - auroc(y[ix], S[o][ix]), groups, rng)
        res[f"Deq_{o}"] = ci(lambda ix, o=o: auroc(y[ix], S["iptm+A"][ix]) - auroc(y[ix], S[f"iptm+{o}"][ix]),
                             groups, rng)
    return res


def check_c(T, rng):
    rerank(T)
    tg = tgroups(T)
    col = lambda name, ix: np.array([T[k][name] for k in ix], float)
    res = {"n_interfaces": len(T), "n_entries": len(tg),
           "success": {m: float(np.mean([r[f"y_{m}"] for r in T])) for m in MODELS}}
    for m, n in PAIRS:
        fm, fn = 1 - col(f"y_{m}", range(len(T))), 1 - col(f"y_{n}", range(len(T)))
        res[f"joint_{m}-{n}"] = float(np.mean(fm * fn))
        res[f"product_{m}-{n}"] = float(fm.mean() * fn.mean())
    counts, a, b = agree_counts(T, SUCCESS)
    res["agree_on_wrong"] = counts
    res["n_triple_fail"] = sum(not any(r[f"y_{m}"] for m in MODELS) for r in T)
    P, groups, y, S = pooled(T)
    res["auroc"] = {s: ci(lambda ix, s=s: auroc(y[ix], S[s][ix]), groups, rng) for s in ("iptm", "C", "A")}
    res["delta1"] = ci(lambda ix: auroc(y[ix], S["iptm+A"][ix]) - auroc(y[ix], S["iptm"][ix]), groups, rng)
    res["delta2"] = ci(lambda ix: auroc(y[ix], S["iptm+A"][ix]) - auroc(y[ix], S["iptm+C"][ix]), groups, rng)

    def pick(ix, score):
        return np.mean([T[k][f"y_{MODELS[int(np.argmax([T[k][f'{score}_{m}'] for m in MODELS]))]}"] for k in ix])
    res["medoid"] = float(pick(range(len(T)), "A"))
    res["max_rank_iptm"] = float(pick(range(len(T)), "r"))
    res["medoid_minus_max_rank_iptm"] = ci(lambda ix: pick(ix, "A") - pick(ix, "r"), tg, rng)
    return res


def check_d(T, rng):
    P, groups, y, S = pooled(T)
    tie = np.random.default_rng(SEED).permutation(len(P))
    fail = 1 - y
    f0 = float(fail.mean())

    def flagged(ix, s, f):
        k = int(round(f * len(ix)))
        order = np.lexsort((tie[ix], S[s][ix]))  # lowest signal first, fixed random tie-break
        return np.asarray(ix)[order[:k]]

    def prec(ix, s, f):
        fl = flagged(ix, s, f)
        return fail[fl].mean() if len(fl) else np.nan

    def rec(ix, s, f):
        fl = flagged(ix, s, f)
        return fail[fl].sum() / fail[ix].sum() if fail[ix].sum() else np.nan

    allix = np.arange(len(P))
    res = {"f0": f0, "rates": {}}
    for f in (0.10, 0.20, f0):
        res["rates"][f"{f:.3f}"] = {s: {"n_flagged": int(round(f * len(P))),
                                        "precision": float(prec(allix, s, f)), "recall": float(rec(allix, s, f))}
                                    for s in ("iptm", "r", "C", "A", "iptm+A")}
    res["recall_A_minus_iptm_at_f0"] = ci(lambda ix: rec(ix, "A", f0) - rec(ix, "iptm", f0), groups, rng)
    res["recall_A_minus_r_at_f0"] = ci(lambda ix: rec(ix, "A", f0) - rec(ix, "r", f0), groups, rng)
    return res


def main():
    core_csv, fam_csv, out = sys.argv[1:4]
    core, fam = load(core_csv), load(fam_csv)
    res = {}

    # reproduction gate: E2 AUROCs, Delta1, 15 of 93 on the full core set
    rng = np.random.default_rng(SEED)
    P, groups, y, S = pooled(core)
    rep = {"auroc_A": auroc(y, S["A"]), "auroc_iptm": auroc(y, S["iptm"]), "auroc_C": auroc(y, S["C"]),
           "delta1": auroc(y, S["iptm+A"]) - auroc(y, S["iptm"]),
           "agree_on_wrong": agree_counts(core, SUCCESS)[0]["summed"]}
    expect = {"auroc_A": 0.9514, "auroc_iptm": 0.8603, "auroc_C": 0.8659, "delta1": 0.0917}
    for k, v in expect.items():
        assert abs(rep[k] - v) < 5e-4, (k, rep[k], v)
    assert rep["agree_on_wrong"] == "15/93", rep["agree_on_wrong"]
    res["reproduction"] = rep
    print("reproduction OK:", {k: (round(v, 4) if isinstance(v, float) else v) for k, v in rep.items()})

    res["a_core"] = check_a(core, np.random.default_rng(SEED))
    res["a_familiar"] = check_a(fam, np.random.default_rng(SEED))
    res["b_threshold"] = {}
    for tau in (0.10, 0.23, 0.49):
        counts, _, _ = agree_counts(core, tau)
        prec_any = [r[f"y_{m}"] for r in core for m in MODELS
                    if any(r[f"A_{''.join(sorted((m, n), key=MODELS.index))}"] >= tau for n in MODELS if n != m)]
        counts["frac_correct_if_agree_any"] = f"{int(sum(prec_any))}/{len(prec_any)}"
        res["b_threshold"][f"{tau:.2f}"] = counts
    res["c_doubtful_removed"] = check_c([dict(r) for r in core if r["iface"] not in DOUBTFUL],
                                        np.random.default_rng(SEED))
    res["d_decision"] = check_d(core, np.random.default_rng(SEED))

    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "extra_checks.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    fmt = lambda d: f"{d['est']:+.3f} [{d['lo']:+.3f}, {d['hi']:+.3f}]"
    for arm in ("a_core", "a_familiar"):
        a = res[arm]
        print(f"({arm}) n={a['n_pairs']} fail={a['n_fail']}")
        print("   AUROC:", {s: round(v["est"], 3) for s, v in a["auroc"].items()})
        for o in ("O_mean_r", "O_min_r", "O_mean_iptm"):
            print(f"   A - {o}: {fmt(a[f'A_minus_{o}'])}   D_eq vs {o}: {fmt(a[f'Deq_{o}'])}")
    print("(b)", json.dumps(res["b_threshold"]))
    c = res["c_doubtful_removed"]
    print(f"(c) n={c['n_interfaces']} ({c['n_entries']} entries); success {c['success']}; triple {c['n_triple_fail']}; "
          f"agree-on-wrong {c['agree_on_wrong']['summed']}")
    print("    joint vs product:", {p: (round(c[f'joint_{p}'], 3), round(c[f'product_{p}'], 3))
                                    for p in (f'{m}-{n}' for m, n in PAIRS)})
    print("    AUROC:", {s: fmt(v) for s, v in c["auroc"].items()}, " D1", fmt(c["delta1"]), " D2", fmt(c["delta2"]))
    print(f"    medoid {c['medoid']:.3f} vs max r {c['max_rank_iptm']:.3f}; diff {fmt(c['medoid_minus_max_rank_iptm'])}")
    d = res["d_decision"]
    print(f"(d) f0={d['f0']:.3f}")
    for f, v in d["rates"].items():
        print(f"    f={f}:", {s: (x['n_flagged'], round(x['precision'], 3), round(x['recall'], 3)) for s, x in v.items()})
    print("    recall(A) - recall(ipTM) at f0:", fmt(d["recall_A_minus_iptm_at_f0"]),
          "  vs r:", fmt(d["recall_A_minus_r_at_f0"]))


if __name__ == "__main__":
    main()
