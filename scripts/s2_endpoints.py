"""S2 endpoints E1-E3 (primary) and E4 (descriptive), as locked in docs/report/s2_protocol.tex.

All CIs: 95% percentile bootstrap over PDB entries (10,000 resamples; an entry's interfaces move
together). Success: DockQ >= 0.23 to the native. Amendment A4: a model-vs-model DockQ whose
reference has no interface counts as 0.

Usage: python -I s2_endpoints.py <prep_dir> <scores_dir> <s2_targets.csv> <novelty_labels.csv> <out_dir>
          [--K 5|25] [--success 0.23] [--kind all|hetero|homo] [--tag name]
Writes <out_dir>/endpoints_<tag>.json and the per-target table <out_dir>/per_target_<tag>.csv.
On a set too small for the leave-one-entry-out models (e.g. a few new complexes), only the per-target table.
"""
import argparse
import csv
import itertools
import json
import os

import numpy as np
from scipy.stats import rankdata, spearmanr
from sklearn.linear_model import LogisticRegression

MODELS = ("B2", "C1", "P1")
N_BOOT = 10_000
AGREE = 0.23


def auroc(y, s):
    y = np.asarray(y, bool)
    n1, n0 = y.sum(), (~y).sum()
    if n1 == 0 or n0 == 0:
        return np.nan
    r = rankdata(s)
    return (r[y].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def kappa(a, b):
    a, b = np.asarray(a, bool), np.asarray(b, bool)
    po = np.mean(a == b)
    pe = a.mean() * b.mean() + (1 - a.mean()) * (1 - b.mean())
    return (po - pe) / (1 - pe) if pe < 1 else np.nan


def ci(stat_fn, groups, rng, n_boot=N_BOOT):
    """Percentile CI of stat_fn(index array) over entry-level resamples."""
    keys = list(groups)
    point = stat_fn(np.concatenate([groups[k] for k in keys]))
    vals = []
    for _ in range(n_boot):
        pick = rng.integers(0, len(keys), len(keys))
        vals.append(stat_fn(np.concatenate([groups[keys[j]] for j in pick])))
    vals = np.asarray(vals, float)
    lo, hi = np.nanpercentile(vals, [2.5, 97.5])
    return {"est": float(point), "lo": float(lo), "hi": float(hi)}


def load(prep, scores, targets_csv, novelty_csv, K):
    preds = list(csv.DictReader(open(os.path.join(prep, "predictions.csv"))))
    seeds = {1} if K == 5 else set(range(1, 6))
    nat = {(r["model_x"], r["iface"], r["x"]): float(r["dockq"])
           for r in csv.DictReader(open(os.path.join(scores, "dockq_nat.csv")))}

    def pairwise(kind):
        d = {}
        for r in csv.DictReader(open(os.path.join(scores, f"dockq_{kind}.csv"))):
            d[(r["iface"], r["model_x"], r["x"], r["model_y"], r["y"])] = 0.0 if r["error"] else float(r["dockq"])
        return d

    dC, dA = pairwise(f"C{K}"), pairwise(f"A{K}")
    by = {}
    for p in preds:
        if int(p["seed"]) in seeds:
            by.setdefault((p["model"], p["iface"]), []).append(p)
    tg = {f"{r['pdb_id']}_{r['chain_1']}_{r['chain_2']}": r for r in csv.DictReader(open(targets_csv))}
    nov = {r["iface"]: r for r in csv.DictReader(open(novelty_csv))}
    rows = {}
    for i in sorted(tg):
        rec = {"iface": i, "entry": tg[i]["pdb_id"], "kind": tg[i]["kind"],
               "N_chain": int(nov[i]["N_chain"]), "W": int(nov[i]["W"])}
        tops = {}
        for m in MODELS:
            ps = by[(m, i)]
            t = max(ps, key=lambda p: (float(p["ranking_score"]), -int(p["seed"]), -int(p["sample"])))
            sid = f"s{t['seed']}_{t['sample']}"
            tops[m] = sid
            others = [f"s{p['seed']}_{p['sample']}" for p in ps if p is not t]
            rec[f"q_{m}"] = nat[(m, i, sid)]
            rec[f"iptm_{m}"] = float(t["iptm"])
            rec[f"C_{m}"] = float(np.mean([0.5 * (dC[(i, m, sid, m, s)] + dC[(i, m, s, m, sid)]) for s in others]))
        for m, n in itertools.combinations(MODELS, 2):
            rec[f"A_{m}{n}"] = 0.5 * (dA[(i, m, tops[m], n, tops[n])] + dA[(i, n, tops[n], m, tops[m])])
        for m in MODELS:
            rec[f"A_{m}"] = float(np.mean([rec[f"A_{''.join(sorted((m, n), key=MODELS.index))}"]
                                           for n in MODELS if n != m]))
        rows[i] = rec
    # rank-transformed ipTM: the empirical CDF of each model's top-1 ipTM over the target set
    ifs = list(rows)
    for m in MODELS:
        v = np.array([rows[i][f"iptm_{m}"] for i in ifs])
        r = np.array([(v <= x).mean() for x in v])
        for i, x in zip(ifs, r):
            rows[i][f"r_{m}"] = float(x)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("prep"), ap.add_argument("scores"), ap.add_argument("targets"), ap.add_argument("novelty")
    ap.add_argument("out")
    ap.add_argument("--K", type=int, default=5)
    ap.add_argument("--success", type=float, default=0.23)
    ap.add_argument("--kind", default="all")
    ap.add_argument("--tag", default="primary")
    a = ap.parse_args()
    rng = np.random.default_rng(20261020)
    rows = load(a.prep, a.scores, a.targets, a.novelty, a.K)
    T = [r for r in rows.values() if a.kind == "all" or r["kind"] == a.kind]
    for r in T:
        for m in MODELS:
            r[f"y_{m}"] = int(r[f"q_{m}"] >= a.success)
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, f"per_target_{a.tag}.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(T[0]))
        w.writeheader()
        w.writerows(T)
    entries = sorted({r["entry"] for r in T})
    # E2's leave-one-entry-out models need successes and failures among the other entries, for every entry left out
    outcomes = [(r["entry"], r[f"y_{m}"]) for r in T for m in MODELS]
    if any(len({o for e2, o in outcomes if e2 != e}) < 2 for e in entries):
        print(f"[{a.tag}] n={len(T)} ({len(entries)} entries): wrote per_target_{a.tag}.csv only; the statistics need "
              "successes and failures among the other entries whichever entry is left out")
        return
    tgroups = {e: np.array([k for k, r in enumerate(T) if r["entry"] == e]) for e in entries}
    col = lambda name, idx: np.array([T[k][name] for k in idx], float)
    res = {"n_interfaces": len(T), "n_entries": len(entries), "K": a.K, "success": a.success, "kind": a.kind,
           "success_rate": {m: ci(lambda ix, m=m: col(f"y_{m}", ix).mean(), tgroups, rng) for m in MODELS}}

    # E1 error dependence, per model pair
    e1 = {}
    for m, n in itertools.combinations(MODELS, 2):
        f_m = lambda ix, m=m: 1 - col(f"y_{m}", ix)
        f_n = lambda ix, n=n: 1 - col(f"y_{n}", ix)

        def wrong_agree(ix, m=m, n=n):
            both = (f_m(ix) == 1) & (f_n(ix) == 1)
            return (col(f"A_{m}{n}", ix)[both] >= AGREE).mean() if both.any() else np.nan
        both_idx = [k for k, r in enumerate(T) if not r[f"y_{m}"] and not r[f"y_{n}"]]
        e1[f"{m}-{n}"] = {
            "joint_failure": ci(lambda ix: np.mean(f_m(ix) * f_n(ix)), tgroups, rng),
            "product_of_marginals": ci(lambda ix: f_m(ix).mean() * f_n(ix).mean(), tgroups, rng),
            "joint_minus_product": ci(lambda ix: np.mean(f_m(ix) * f_n(ix)) - f_m(ix).mean() * f_n(ix).mean(), tgroups, rng),
            "kappa": ci(lambda ix: kappa(col(f"y_{m}", ix), col(f"y_{n}", ix)), tgroups, rng),
            "spearman_q": ci(lambda ix: spearmanr(col(f"q_{m}", ix), col(f"q_{n}", ix))[0], tgroups, rng),
            "n_both_fail": len(both_idx),
            "n_both_fail_agree": sum(T[k][f"A_{m}{n}"] >= AGREE for k in both_idx),
            "agree_on_wrong": ci(wrong_agree, tgroups, rng),
        }
    all_fail = [k for k, r in enumerate(T) if not any(r[f"y_{m}"] for m in MODELS)]
    e1["all_three_fail"] = {"n": len(all_fail),
                            "rate": ci(lambda ix: np.mean([not any(T[k][f"y_{m}"] for m in MODELS) for k in ix]), tgroups, rng),
                            "n_all_pairs_agree": sum(all(T[k][f"A_{m}{n}"] >= AGREE for m, n in itertools.combinations(MODELS, 2))
                                                     for k in all_fail)}
    res["E1"] = e1

    # E2: pooled model-target pairs; rank-average combinations over the pooled set (no fitting)
    P = [(k, m) for k in range(len(T)) for m in MODELS]
    pgroups = {e: np.array([j for j, (k, m) in enumerate(P) if T[k]["entry"] == e]) for e in entries}
    y = np.array([T[k][f"y_{m}"] for k, m in P])
    S = {s: np.array([T[k][f"{s}_{m}"] for k, m in P], float) for s in ("iptm", "C", "A", "r")}
    pr = {s: rankdata(v) / len(v) for s, v in S.items()}
    S["iptm+C"] = (pr["iptm"] + pr["C"]) / 2
    S["iptm+A"] = (pr["iptm"] + pr["A"]) / 2
    S["iptm+C+A"] = (pr["iptm"] + pr["C"] + pr["A"]) / 3
    e2 = {"n_pairs": len(P), "n_fail": int((1 - y).sum()),
          "auroc": {s: ci(lambda ix, s=s: auroc(y[ix], S[s][ix]), pgroups, rng) for s in S},
          "delta1_iptmA_minus_iptm": ci(lambda ix: auroc(y[ix], S["iptm+A"][ix]) - auroc(y[ix], S["iptm"][ix]), pgroups, rng),
          "delta2_iptmA_minus_iptmC": ci(lambda ix: auroc(y[ix], S["iptm+A"][ix]) - auroc(y[ix], S["iptm+C"][ix]), pgroups, rng)}
    terc = np.quantile(S["iptm"], [1 / 3, 2 / 3])
    band = np.digitize(S["iptm"], terc)
    e2["A_within_iptm_tertiles"] = {
        str(b): {"n": int((band == b).sum()), "n_fail": int((1 - y[band == b]).sum()),
                 "auroc_A": ci(lambda ix, b=b: auroc(y[ix][band[ix] == b], S["A"][ix][band[ix] == b]), pgroups, rng)}
        for b in range(3)}
    # leave-one-entry-out logistic models
    loo = {}
    for name, feats in (("iptm", ["iptm"]), ("iptm+C", ["iptm", "C"]), ("iptm+C+A", ["iptm", "C", "A"])):
        X = np.column_stack([S[f] for f in feats])
        p_out = np.zeros(len(y))
        for e in entries:
            te = pgroups[e]
            tr = np.setdiff1d(np.arange(len(y)), te)
            p_out[te] = LogisticRegression(C=1e6, max_iter=1000).fit(X[tr], y[tr]).predict_proba(X[te])[:, 1]
        loo[name] = ci(lambda ix, p=p_out: auroc(y[ix], p[ix]), pgroups, rng)
    e2["logistic_leave_one_entry_out"] = loo
    e2["per_model"] = {}
    for m in MODELS:
        ym = np.array([T[k][f"y_{m}"] for k in range(len(T))])
        sm = {s: np.array([T[k][f"{s}_{m}"] for k in range(len(T))], float) for s in ("iptm", "C", "A")}
        rk = {s: rankdata(v) for s, v in sm.items()}
        sm["iptm+C"], sm["iptm+A"] = rk["iptm"] + rk["C"], rk["iptm"] + rk["A"]
        e2["per_model"][m] = {"n_fail": int((1 - ym).sum()),
                              **{s: ci(lambda ix, s=s, ym=ym, sm=sm: auroc(ym[ix], sm[s][ix]), tgroups, rng) for s in sm}}
    res["E2"] = e2

    # E3 selection among the three top-1s
    def pick(ix, score):
        out = []
        for k in ix:
            vals = [T[k][f"{score}_{m}"] for m in MODELS]
            out.append(T[k][f"y_{MODELS[int(np.argmax(vals))]}"])
        return np.mean(out)
    sel = {"random": lambda ix: np.mean([np.mean([T[k][f"y_{m}"] for m in MODELS]) for k in ix]),
           "max_iptm": lambda ix: pick(ix, "iptm"), "max_rank_iptm": lambda ix: pick(ix, "r"),
           "max_C": lambda ix: pick(ix, "C"), "medoid_max_A": lambda ix: pick(ix, "A"),
           "oracle": lambda ix: np.mean([max(T[k][f"y_{m}"] for m in MODELS) for k in ix])}
    for m in MODELS:
        sel[f"always_{m}"] = lambda ix, m=m: np.mean([T[k][f"y_{m}"] for k in ix])
    res["E3"] = {s: ci(f, tgroups, rng) for s, f in sel.items()}
    res["E3"]["medoid_minus_max_rank_iptm"] = ci(lambda ix: pick(ix, "A") - pick(ix, "r"), tgroups, rng)
    res["E3"]["medoid_minus_max_C"] = ci(lambda ix: pick(ix, "A") - pick(ix, "C"), tgroups, rng)

    # E4 (descriptive, amendment A6): within hetero, N_chain 0 vs >= 1; the W interfaces one by one
    e4 = {}
    het = [r for r in T if r["kind"] == "hetero"]
    for lab, g in (("hetero_N0", [r for r in het if r["N_chain"] == 0]), ("hetero_N1plus", [r for r in het if r["N_chain"] >= 1])):
        if not g:
            continue
        e4[lab] = {"n": len(g), "success": {m: float(np.mean([r[f"y_{m}"] for r in g])) for m in MODELS},
                   "all_three_fail": sum(not any(r[f"y_{m}"] for m in MODELS) for r in g),
                   "medoid_success": float(np.mean([r[f"y_{MODELS[int(np.argmax([r[f'A_{m}'] for m in MODELS]))]}"] for r in g]))}
    e4["W"] = [{"iface": r["iface"], **{f"q_{m}": round(r[f"q_{m}"], 3) for m in MODELS},
                **{f"A_{m}{n}": round(r[f"A_{m}{n}"], 3) for m, n in itertools.combinations(MODELS, 2)}}
               for r in T if r["W"]]
    res["E4"] = e4
    with open(os.path.join(a.out, f"endpoints_{a.tag}.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    fmt = lambda d: f"{d['est']:.3f} [{d['lo']:.3f}, {d['hi']:.3f}]"
    print(f"[{a.tag}] n={len(T)} ({len(entries)} entries), K={a.K}, success>={a.success}, kind={a.kind}")
    print("  success:", {m: fmt(v) for m, v in res["success_rate"].items()})
    for k, v in e1.items():
        if k == "all_three_fail":
            print(f"  E1 all three fail: {v['n']} ({fmt(v['rate'])}); all pairs agree among them: {v['n_all_pairs_agree']}")
            continue
        print(f"  E1 {k}: joint {fmt(v['joint_failure'])} vs product {fmt(v['product_of_marginals'])}; "
              f"kappa {fmt(v['kappa'])}; rho {fmt(v['spearman_q'])}; agree-on-wrong {v['n_both_fail_agree']}/{v['n_both_fail']} {fmt(v['agree_on_wrong'])}")
    print("  E2 AUROC:", {s: fmt(v) for s, v in e2["auroc"].items()})
    print("  E2 delta1:", fmt(e2["delta1_iptmA_minus_iptm"]), " delta2:", fmt(e2["delta2_iptmA_minus_iptmC"]))
    print("  E2 A within ipTM tertiles:", {b: (v["n"], v["n_fail"], fmt(v["auroc_A"])) for b, v in e2["A_within_iptm_tertiles"].items()})
    print("  E2 LOEO logistic:", {s: fmt(v) for s, v in loo.items()})
    for m, v in e2["per_model"].items():
        print(f"  E2 {m} (fail {v['n_fail']}):", {s: fmt(x) for s, x in v.items() if s != "n_fail"})
    print("  E3:", {s: fmt(v) for s, v in res["E3"].items()})
    print("  E4:", json.dumps({k: v for k, v in e4.items() if k != "W"}))
    print("  E4 W:", e4["W"])


if __name__ == "__main__":
    main()
