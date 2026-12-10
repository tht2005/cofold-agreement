"""X1: the ICCABS paper's agreement lines on the follow-up study's 434 interfaces (rule: docs/discussion/log.md,
2026-12-05 19:25 +07, written before any number).

Definitions are the paper's facts; the release's own code computes every line it has a function for:
  s2_endpoints.py (run through its main(); load() copied with the seed as its only change, as s2_per_seed.py does),
  s2_flags_seeds.flags (the rule that needs no labels), s2_same_way.boot_rates (shares of agreeing wrong top-1s),
  s2_extra_checks.auroc / ci (every other interval). Release scripts are read from <rel_dir> (copied from
  code_release/cofold-agreement/scripts, hashes in the log).

Usage (on a Linux server, CPU-only Python environment):
  python -I x1_lines.py build <rel_dir> <G> <out>     release-layout inputs + checks (no line computed)
  python -I x1_lines.py run   <rel_dir> <out> <job>   one job: ep:<seed>:<kind>:<set> | five | extra
  python -I x1_lines.py collect <out>                 x1_summary.txt from the job outputs
"""
import contextlib
import csv
import inspect
import io
import itertools
import json
import os
import sys

import numpy as np
from scipy.stats import rankdata

TAU = 0.23
M3 = ("B2", "C1", "P1")
M5 = ("B2", "C1", "P1", "O3", "R3")
NAME = {"boltz2": "B2", "chai1": "C1", "protenix_v1": "P1", "openfold3p2": "O3", "rosettafold3": "R3"}
DROP = "9x2q-assembly1_A_B"
SETS = ("all", "stable", "simhi", "simlo")


def rel_import(rel):
    sys.path.insert(0, rel)
    import s2_endpoints as E  # noqa
    import s2_extra_checks as X  # noqa
    import s2_flags_seeds as F  # noqa
    import s2_same_way as SW  # noqa
    return E, X, F, SW


def rcsv(p):
    return list(csv.DictReader(open(p)))


def wcsv(p, rows, fields=None):
    fields = fields or list(rows[0])
    with open(p, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


def top1(preds):
    """The release's rule (s2_endpoints.load): highest ranking score, ties to the lower seed, then lower sample."""
    t = max(preds, key=lambda p: (float(p["ranking_score"]), -int(p["seed"]), -int(p["sample"])))
    return f"s{t['seed']}_{t['sample']}"


# ------------------------------------------------------------------ build
def build(rel, G, out):
    A = f"{G}/analysis/fresh_2026-11-21"
    os.makedirs(f"{out}/rel/prep", exist_ok=True)
    os.makedirs(f"{out}/rel/scores", exist_ok=True)
    tg = [r for r in rcsv(f"{A}/tables/table1.csv") if r["status"] == "in"]
    for r in tg:
        r["iface"] = f"{r['pdb_id']}_{r['chain_1']}_{r['chain_2']}"
    tg = [r for r in tg if r["iface"] != DROP]
    ifs = {r["iface"] for r in tg}
    assert len(tg) == 434 and len({r["pdb_id"] for r in tg}) == 406, (len(tg), len({r["pdb_id"] for r in tg}))
    kinds = {r["iface"]: r["kind"] for r in tg}
    print("kinds", {k: sum(v == k for v in kinds.values()) for k in ("homo", "hetero")})
    # local copies of results/fresh_2026-11-16/{fresh_stability,T_fresh}.csv, placed in <out> before the build
    sim = {r["iface"]: r for r in rcsv(f"{out}/T_fresh.csv")}
    stab = {r["iface"]: r["stable"] for r in rcsv(f"{out}/fresh_stability.csv")}
    print("stable values", sorted({stab[i] for i in ifs}))
    subset = {"all": ifs,
              "stable": {i for i in ifs if stab[i] == "1"},
              "simhi": {i for i in ifs if float(sim[i]["self_tm"]) >= 0.9 and float(sim[i]["T_2021-09-30"]) >= 0.5},
              "simlo": {i for i in ifs if float(sim[i]["self_tm"]) >= 0.9 and float(sim[i]["T_2021-09-30"]) < 0.5}}
    for s, keep in subset.items():
        wcsv(f"{out}/targets_{s}.csv", [{k: r[k] for k in ("pdb_id", "chain_1", "chain_2", "kind")}
                                        for r in tg if r["iface"] in keep])
        print("set", s, len(keep), "entries", len({r["pdb_id"] for r in tg if r["iface"] in keep}))
    wcsv(f"{out}/novelty_placeholder.csv", [{"iface": i, "N_chain": 0, "W": 0} for i in sorted(ifs)])

    # per-sample rows: table1 (B2, C1, P1) and table2 (B2 -> O3, C1 -> R3; its P1 slot, the 2025 weights, unused)
    p1 = [r for r in rcsv(f"{A}/prep_table1/predictions.csv") if r["iface"] in ifs]
    p2 = []
    for r in rcsv(f"{A}/prep_table2/predictions.csv"):
        if r["iface"] in ifs and r["model"] in ("B2", "C1"):
            r = dict(r, model={"B2": "O3", "C1": "R3"}[r["model"]])
            p2.append(r)
    wcsv(f"{out}/rel/prep/predictions.csv", p1)
    wcsv(f"{out}/predictions5.csv", p1 + p2)
    n1 = [r for r in rcsv(f"{A}/scores_table1/dockq_nat.csv") if r["iface"] in ifs]
    n2 = []
    for r in rcsv(f"{A}/scores_table2/dockq_nat.csv"):
        if r["iface"] in ifs and r["model_x"] in ("B2", "C1"):
            n2.append(dict(r, model_x={"B2": "O3", "C1": "R3"}[r["model_x"]]))
    wcsv(f"{out}/rel/scores/dockq_nat.csv", n1)
    wcsv(f"{out}/dockq_nat5.csv", n1 + n2)

    # checks: counts, ranking-score composite, labels present
    by = {}
    for r in p1 + p2:
        by.setdefault((r["model"], r["iface"], int(r["seed"])), []).append(r)
    bad_n = [k for k in itertools.product(M5, sorted(ifs), (1, 2)) if len(by.get(k, [])) != 5]
    nat = {(r["model_x"], r["iface"], r["x"]): r for r in n1 + n2}
    miss_nat = [(m, i, f"s{s}_{x}") for m, i, s in itertools.product(M5, sorted(ifs), (1, 2)) for x in range(5)
                if (m, i, f"s{s}_{x}") not in nat or nat[(m, i, f"s{s}_{x}")]["dockq"] == ""]
    comp = {m: 0 for m in M5}
    comp_n = {m: 0 for m in M5}
    for r in p1 + p2:
        ip, pt, pl, rs = float(r["iptm"]), float(r["ptm"]), float(r["mean_plddt"]), float(r["ranking_score"])
        want = 0.8 * pl / 100 + 0.2 * ip if r["model"] == "B2" else 0.8 * ip + 0.2 * pt
        comp_n[r["model"]] += 1
        comp[r["model"]] += abs(want - rs) > 0.002
    tops = {(m, i, s): top1(by[(m, i, s)]) for m, i, s in itertools.product(M5, sorted(ifs), (1, 2))}

    # agreement rows from the follow-up's pairs.csv (release scorer on release-prepared pair files)
    need = set()
    for i in ifs:
        for s in (1, 2):
            for m, n in itertools.permutations(M5, 2):
                need.add((i, m, tops[(m, i, s)], n, tops[(n, i, s)]))
        for m in M5:
            need.add((i, m, tops[(m, i, 1)], m, tops[(m, i, 2)]))
            need.add((i, m, tops[(m, i, 2)], m, tops[(m, i, 1)]))
    got, a5 = {}, []
    for r in csv.DictReader(open(f"{G}/analysis/deeper_2026-11-25/pairs/pairs.csv")):
        if r["kind"] != "P" or r["iface"] not in ifs or r["model_x"] not in NAME or r["model_y"] not in NAME:
            continue
        k = (r["iface"], NAME[r["model_x"]], r["x"], NAME[r["model_y"]], r["y"])
        if k in need:
            got[k] = 0.0 if r["error"] else float(r["dockq"])
            if k[1] in M3 and k[3] in M3 and k[1] != k[3]:
                a5.append(dict(r, kind="A5", model_x=k[1], model_y=k[3]))
    missing = sorted(need - set(got))
    errs = sum(1 for r in a5 if r["error"])
    wcsv(f"{out}/rel/scores/dockq_A5.csv", a5)
    with open(f"{out}/agree5.json", "w") as fh:
        json.dump({"|".join(k): v for k, v in got.items()}, fh)
    with open(f"{out}/tops.json", "w") as fh:
        json.dump({"|".join(map(str, k)): v for k, v in tops.items()}, fh)
    # consensus placeholder (C not computed on this set; lines with C are not read)
    c5 = []
    for (m, i, s), ps in by.items():
        if m in M3:
            for a, b in itertools.permutations([f"s{s}_{p['sample']}" for p in ps], 2):
                c5.append({"kind": "C5", "iface": i, "model_x": m, "x": a, "model_y": m, "y": b, "dockq": "0", "error": ""})
    wcsv(f"{out}/rel/scores/dockq_C5.csv", c5)
    chk = {"interfaces": len(ifs), "entries": len({r['pdb_id'] for r in tg}),
           "cells_without_5_samples": len(bad_n), "missing_native_dockq": len(miss_nat),
           "ranking_composite_differs_gt_0.002": comp, "rows_per_model": comp_n,
           "needed_top1_pairs": len(need), "missing_top1_pairs": len(missing), "missing_examples": missing[:5],
           "A5_rows_with_error_scored_0": errs, "set_sizes": {s: len(v) for s, v in subset.items()}}
    with open(f"{out}/checks.json", "w") as fh:
        json.dump(chk, fh, indent=1)
    print(json.dumps(chk, indent=1))
    if bad_n or miss_nat or missing:
        sys.exit(2)


# ------------------------------------------------------------------ shared pieces
def seed_load(E, seed):
    src = inspect.getsource(E.load)
    old = "seeds = {1} if K == 5 else set(range(1, 6))"
    assert src.count(old) == 1
    ns = {}
    exec(src.replace(old, f"seeds = {{{seed}}}"), E.__dict__, ns)
    return ns["load"]


def load_T(X, path):
    T = X.load(path)
    for r in T:
        for m in M3:
            r[f"y_{m}"] = int(r[f"y_{m}"])
    return T


def boot_ci(X, fn, groups, seed):
    return X.ci(fn, groups, np.random.default_rng(seed))


def within_agree(agree, tops, i, m):
    a, b = tops[f"{m}|{i}|1"], tops[f"{m}|{i}|2"]
    return 0.5 * (agree[f"{i}|{m}|{a}|{m}|{b}"] + agree[f"{i}|{m}|{b}|{m}|{a}"])


def between_agree(agree, tops, i, m, n, s):
    a, b = tops[f"{m}|{i}|{s}"], tops[f"{n}|{i}|{s}"]
    return 0.5 * (agree[f"{i}|{m}|{a}|{n}|{b}"] + agree[f"{i}|{n}|{b}|{m}|{a}"])


def seed_lines(X, SW, T1, T2, models, agree, tops, label_seed):
    """(b1) two seeds of one model and between models; (b2) shares of agreeing wrong top-1s. T1/T2: seed-1/2 rows."""
    ifs = [r["iface"] for r in T1]
    assert ifs == [r["iface"] for r in T2]
    g = X.tgroups(T1)
    F = {(m, s): np.array([1 - T[k][f"y_{m}"] for k in range(len(T1))], float)
         for m in models for s, T in ((1, T1), (2, T2))}
    pairs = list(itertools.combinations(models, 2))
    s = label_seed
    wj = lambda ix, m: np.mean(F[(m, 1)][ix] * F[(m, 2)][ix])
    wp = lambda ix, m: F[(m, 1)][ix].mean() * F[(m, 2)][ix].mean()
    bj = lambda ix, m, n: np.mean(F[(m, s)][ix] * F[(n, s)][ix])
    bp = lambda ix, m, n: F[(m, s)][ix].mean() * F[(n, s)][ix].mean()
    W = lambda ix: np.mean([wj(ix, m) for m in models])
    B = lambda ix: np.mean([bj(ix, m, n) for m, n in pairs])
    Wr = lambda ix: np.mean([wj(ix, m) / wp(ix, m) for m in models])
    Br = lambda ix: np.mean([bj(ix, m, n) / bp(ix, m, n) for m, n in pairs])
    allk = np.arange(len(T1))
    res = {"per_model_within": {m: {"joint": float(wj(allk, m)), "product": float(wp(allk, m))} for m in models},
           "per_pair_between": {f"{m}-{n}": {"joint": float(bj(allk, m, n)), "product": float(bp(allk, m, n))}
                                for m, n in pairs}}
    for name, fn in (("within_joint_W", W), ("between_joint_B", B), ("W_minus_B", lambda ix: W(ix) - B(ix)),
                     ("within_ratio", Wr), ("between_ratio", Br), ("B_over_W", lambda ix: B(ix) / W(ix))):
        res[name] = boot_ci(X, fn, g, 20261022)
    # (b2) shares, the release's boot_rates (same draws for both and their difference)
    rows = {"between": [], "within": []}
    for k, r in enumerate(T1):
        i, e = r["iface"], r["entry"]
        for m, n in pairs:
            if F[(m, s)][k] and F[(n, s)][k]:
                rows["between"].append((e, int(between_agree(agree, tops, i, m, n, s) >= TAU)))
        for m in models:
            if F[(m, 1)][k] and F[(m, 2)][k]:
                rows["within"].append((e, int(within_agree(agree, tops, i, m) >= TAU)))
    res["same_wrong_answer"] = SW.boot_rates(rows, [("within", "between")], np.random.default_rng(20261023)) \
        if rows["between"] and rows["within"] else {"n_between": len(rows["between"]), "n_within": len(rows["within"])}
    return res


def gain_per_model(X, T, models):
    g = X.tgroups(T)
    out = {}
    for m in models:
        y = np.array([r[f"y_{m}"] for r in T])
        ip = np.array([r[f"iptm_{m}"] for r in T], float)
        A = np.array([r[f"A_{m}"] for r in T], float)
        comb = rankdata(ip) + rankdata(A)
        out[m] = {"n_fail": int((1 - y).sum()),
                  "auroc_iptm": boot_ci(X, lambda ix: X.auroc(y[ix], ip[ix]), g, 20261020),
                  "auroc_A": boot_ci(X, lambda ix: X.auroc(y[ix], A[ix]), g, 20261020),
                  "gain": boot_ci(X, lambda ix: X.auroc(y[ix], comb[ix]) - X.auroc(y[ix], ip[ix]), g, 20261020)}
    return out


# ------------------------------------------------------------------ jobs
def job_ep(rel, out, seed, kind, sset):
    """s2_endpoints main() unchanged, with load() for the seed; then flags, per-model gain."""
    E, X, F, SW = rel_import(rel)
    E.load = seed_load(E, seed)
    tag = f"s{seed}_{kind}_{sset}"
    d = f"{out}/ep"
    os.makedirs(d, exist_ok=True)
    argv = [f"{out}/rel/prep", f"{out}/rel/scores", f"{out}/targets_{sset}.csv", f"{out}/novelty_placeholder.csv", d,
            "--K", "5", "--kind", kind, "--tag", tag]
    buf = io.StringIO()
    sys.argv = ["s2_endpoints.py"] + argv
    with contextlib.redirect_stdout(buf):
        E.main()
    open(f"{d}/endpoints_{tag}.txt", "w").write(buf.getvalue())
    T = load_T(X, f"{d}/per_target_{tag}.csv")
    res = {"flags": F.flags(T), "gain_per_model": gain_per_model(X, T, M3)}
    with open(f"{d}/lines_{tag}.json", "w") as fh:
        json.dump(res, fh, indent=1)
    print(tag, "done")


def five_table(out, agree, tops, keep):
    """Per-interface rows for five models at seed s (the release's load() logic, five models, no consensus)."""
    tg = {f"{r['pdb_id']}_{r['chain_1']}_{r['chain_2']}": r for r in rcsv(f"{out}/targets_all.csv")}
    preds = rcsv(f"{out}/predictions5.csv")
    nat = {(r["model_x"], r["iface"], r["x"]): float(r["dockq"]) for r in rcsv(f"{out}/dockq_nat5.csv")}
    ip = {(p["model"], p["iface"], f"s{p['seed']}_{p['sample']}"): float(p["iptm"]) for p in preds}
    Ts = {}
    for s in (1, 2):
        T = []
        for i in sorted(tg):
            if i not in keep:
                continue
            r = {"iface": i, "entry": tg[i]["pdb_id"], "kind": tg[i]["kind"]}
            for m in M5:
                t = tops[f"{m}|{i}|{s}"]
                r[f"q_{m}"], r[f"iptm_{m}"] = nat[(m, i, t)], ip[(m, i, t)]
                r[f"y_{m}"] = int(r[f"q_{m}"] >= TAU)
            for m, n in itertools.combinations(M5, 2):
                r[f"A_{m}{n}"] = between_agree(agree, tops, i, m, n, s)
            for m in M5:
                r[f"A_{m}"] = float(np.mean([r[f"A_{''.join(sorted((m, n), key=M5.index))}"] for n in M5 if n != m]))
            T.append(r)
        for m in M5:
            v = np.array([r[f"iptm_{m}"] for r in T])
            for r, x in zip(T, [(v <= z).mean() for z in v]):
                r[f"r_{m}"] = float(x)
        Ts[s] = T
    return Ts


def flags_k(X, T, models):
    """s2_flags_seeds.flags, copied with the model list as its only change (iptm and r; no consensus)."""
    P = [(k, m) for k in range(len(T)) for m in models]
    entries = sorted({r["entry"] for r in T})
    groups = {e: np.array([j for j, (k, _) in enumerate(P) if T[k]["entry"] == e]) for e in entries}
    y = np.array([T[k][f"y_{m}"] for k, m in P]).astype(int)
    S = {s: np.array([T[k][f"{s}_{m}"] for k, m in P], float) for s in ("iptm", "r")}
    fail = 1 - y
    col = lambda m, n: "A_" + "".join(sorted((m, n), key=models.index))
    rule = np.array([all(T[k][col(m, n)] < TAU for n in models if n != m) for k, m in P])
    tie = np.random.default_rng(20261022).permutation(len(P))

    def lowest(ix, s, k):
        ix = np.asarray(ix)
        return ix[np.lexsort((tie[ix], S[s][ix]))[:k]]

    def rec_rule(ix):
        ix = np.asarray(ix)
        return fail[ix][rule[ix]].sum() / fail[ix].sum()

    def rec_low(ix, s):
        ix = np.asarray(ix)
        return fail[lowest(ix, s, int(rule[ix].sum()))].sum() / fail[ix].sum()

    allix = np.arange(len(P))
    k = int(rule.sum())
    res = {"n_top1": len(P), "n_fail": int(fail.sum()), "rule_flags": k, "rule_caught": int(fail[rule].sum()),
           "rule_recall": float(rec_rule(allix)), "rule_precision": float(fail[rule].mean()), "signals": {}}
    for s in ("iptm", "r"):
        fl = lowest(allix, s, k)
        res["signals"][s] = {"caught": int(fail[fl].sum()), "recall": float(fail[fl].sum() / fail.sum()),
                             "rule_minus_signal_recall": X.ci(lambda ix, s=s: rec_rule(ix) - rec_low(ix, s), groups,
                                                              np.random.default_rng(20261022))}
    return res


def pooled_k(X, T, models):
    """s2_endpoints E2 pooled AUROCs and the gain over ipTM, for a model list (ranks pooled over all top-1s)."""
    P = [(k, m) for k in range(len(T)) for m in models]
    entries = sorted({r["entry"] for r in T})
    pg = {e: np.array([j for j, (k, m) in enumerate(P) if T[k]["entry"] == e]) for e in entries}
    y = np.array([T[k][f"y_{m}"] for k, m in P])
    S = {s: np.array([T[k][f"{s}_{m}"] for k, m in P], float) for s in ("iptm", "A", "r")}
    pr = {s: rankdata(v) / len(v) for s, v in S.items()}
    S["iptm+A"] = (pr["iptm"] + pr["A"]) / 2
    rng = np.random.default_rng(20261020)
    return {"n_pairs": len(P), "n_fail": int((1 - y).sum()),
            "auroc": {s: X.ci(lambda ix, s=s: X.auroc(y[ix], S[s][ix]), pg, rng) for s in S},
            "gain_over_iptm": X.ci(lambda ix: X.auroc(y[ix], S["iptm+A"][ix]) - X.auroc(y[ix], S["iptm"][ix]), pg, rng)}


def pairwise_k(X, T, models):
    g = X.tgroups(T)
    rng = np.random.default_rng(20261020)
    col = lambda name, ix: np.array([T[k][name] for k in ix], float)
    res = {"fraction_correct": {m: X.ci(lambda ix, m=m: col(f"y_{m}", ix).mean(), g, rng) for m in models}}
    for m, n in itertools.combinations(models, 2):
        fm = lambda ix, m=m: 1 - col(f"y_{m}", ix)
        fn = lambda ix, n=n: 1 - col(f"y_{n}", ix)
        both = [k for k, r in enumerate(T) if not r[f"y_{m}"] and not r[f"y_{n}"]]
        res[f"{m}-{n}"] = {"joint_failure": X.ci(lambda ix: np.mean(fm(ix) * fn(ix)), g, rng),
                           "product_of_marginals": X.ci(lambda ix: fm(ix).mean() * fn(ix).mean(), g, rng),
                           "joint_minus_product": X.ci(lambda ix: np.mean(fm(ix) * fn(ix)) - fm(ix).mean() * fn(ix).mean(), g, rng),
                           "n_both_fail": len(both), "n_both_fail_agree": int(sum(T[k][f"A_{m}{n}"] >= TAU for k in both))}
    allf = [k for k, r in enumerate(T) if not any(r[f"y_{m}"] for m in models)]
    res["all_fail"] = len(allf)
    return res


def job_five(rel, out):
    E, X, F, SW = rel_import(rel)
    agree, tops = json.load(open(f"{out}/agree5.json")), json.load(open(f"{out}/tops.json"))
    keep = {f"{r['pdb_id']}_{r['chain_1']}_{r['chain_2']}" for r in rcsv(f"{out}/targets_all.csv")}
    Ts = five_table(out, agree, tops, keep)
    T = Ts[1]
    res = {"pairwise": pairwise_k(X, T, M5), "pooled": pooled_k(X, T, M5), "flags": flags_k(X, T, M5),
           "gain_per_model": gain_per_model(X, T, M5),
           "seeds": seed_lines(X, SW, Ts[1], Ts[2], M5, agree, tops, 1)}
    os.makedirs(f"{out}/five", exist_ok=True)
    wcsv(f"{out}/five/per_target_five_s1.csv", T)
    with open(f"{out}/five/lines_five.json", "w") as fh:
        json.dump(res, fh, indent=1)
    print("five done")


def job_extra(rel, out):
    """(b1)/(b2) for each kind and seed and for the subsets; (e); (h) difference of gains."""
    E, X, F, SW = rel_import(rel)
    agree, tops = json.load(open(f"{out}/agree5.json")), json.load(open(f"{out}/tops.json"))
    d = f"{out}/ep"
    res = {"seeds": {}}
    for kind in ("all", "homo", "hetero"):
        T1, T2 = load_T(X, f"{d}/per_target_s1_{kind}_all.csv"), load_T(X, f"{d}/per_target_s2_{kind}_all.csv")
        for s in (1, 2):
            res["seeds"][f"s{s}_{kind}_all"] = seed_lines(X, SW, T1, T2, M3, agree, tops, s)
    for sset in ("stable", "simhi", "simlo"):
        T1 = load_T(X, f"{d}/per_target_s1_all_{sset}.csv")
        T2s = {r["iface"]: r for r in load_T(X, f"{d}/per_target_s2_all_all.csv")}
        T2 = [T2s[r["iface"]] for r in T1]
        res["seeds"][f"s1_all_{sset}"] = seed_lines(X, SW, T1, T2, M3, agree, tops, 1)
    # (e) second run of the same model against a second model, seed-1 top-1s, all interfaces
    T = load_T(X, f"{d}/per_target_s1_all_all.csv")
    P = [(k, m) for k in range(len(T)) for m in M3]
    entries = sorted({r["entry"] for r in T})
    pg = {e: np.array([j for j, (k, _) in enumerate(P) if T[k]["entry"] == e]) for e in entries}
    y = np.array([T[k][f"y_{m}"] for k, m in P])
    sb = np.array([T[k][f"A_{m}"] for k, m in P], float)
    sw = np.array([within_agree(agree, tops, T[k]["iface"], m) for k, m in P], float)
    e = {"pooled": {"auroc_other_model": X.ci(lambda ix: X.auroc(y[ix], sb[ix]), pg, np.random.default_rng(20261022)),
                    "auroc_second_seed": X.ci(lambda ix: X.auroc(y[ix], sw[ix]), pg, np.random.default_rng(20261022)),
                    "other_minus_second_seed": X.ci(lambda ix: X.auroc(y[ix], sb[ix]) - X.auroc(y[ix], sw[ix]), pg,
                                                    np.random.default_rng(20261022))}}
    for m in M3:
        ix_m = np.array([j for j, (k, mm) in enumerate(P) if mm == m])
        gm = {en: np.intersect1d(v, ix_m) for en, v in pg.items()}
        e[m] = {"auroc_other_model": X.ci(lambda ix: X.auroc(y[ix], sb[ix]), gm, np.random.default_rng(20261022)),
                "auroc_second_seed": X.ci(lambda ix: X.auroc(y[ix], sw[ix]), gm, np.random.default_rng(20261022)),
                "other_minus_second_seed": X.ci(lambda ix: X.auroc(y[ix], sb[ix]) - X.auroc(y[ix], sw[ix]), gm,
                                                np.random.default_rng(20261022))}
    res["equal_cost"] = e
    # (h) gain over ipTM below minus above similarity 0.5, same draws over the entries of both groups
    H = {s: load_T(X, f"{d}/per_target_s1_all_{s}.csv") for s in ("simhi", "simlo")}
    sig = {}
    for s, Ts in H.items():
        PP = [(k, m) for k in range(len(Ts)) for m in M3]
        yy = np.array([Ts[k][f"y_{m}"] for k, m in PP])
        ip = np.array([Ts[k][f"iptm_{m}"] for k, m in PP], float)
        A = np.array([Ts[k][f"A_{m}"] for k, m in PP], float)
        comb = (rankdata(ip) / len(ip) + rankdata(A) / len(A)) / 2
        ent = np.array([Ts[k]["entry"] for k, m in PP])
        sig[s] = (yy, ip, comb, ent)
    allent = sorted(set(sig["simhi"][3]) | set(sig["simlo"][3]))
    idx = {s: {en: np.where(sig[s][3] == en)[0] for en in allent} for s in sig}

    def gain(s, pick):
        yy, ip, comb, _ = sig[s]
        ix = np.concatenate([idx[s][allent[j]] for j in pick])
        return X.auroc(yy[ix], comb[ix]) - X.auroc(yy[ix], ip[ix])
    full = np.arange(len(allent))
    pt = gain("simlo", full) - gain("simhi", full)
    rng = np.random.default_rng(20261020)
    vals = []
    for _ in range(X.N_BOOT):
        pick = rng.integers(0, len(allent), len(allent))
        vals.append(gain("simlo", pick) - gain("simhi", pick))
    lo, hi = np.nanpercentile(np.asarray(vals, float), [2.5, 97.5])
    res["similarity_gain_below_minus_above"] = {"est": float(pt), "lo": float(lo), "hi": float(hi),
                                                "entries": len(allent)}
    with open(f"{out}/extra.json", "w") as fh:
        json.dump(res, fh, indent=1)
    print("extra done")


def main():
    mode = sys.argv[1]
    if mode == "build":
        build(*sys.argv[2:5])
    elif mode == "run":
        rel, out, job = sys.argv[2:5]
        if job.startswith("ep:"):
            _, seed, kind, sset = job.split(":")
            job_ep(rel, out, int(seed), kind, sset)
        elif job == "five":
            job_five(rel, out)
        elif job == "extra":
            job_extra(rel, out)
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
