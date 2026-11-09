"""Two checks on the main set: a flag count that needs no labels, and joint failure of two seeds of one model.

(1) Flag count without labels. Flag every top-1 that agrees with neither other model's top-1 (A < 0.23 with both).
    The rule needs no experimental structure, so its number of flags (96 of 366) needs no labels either. The same
    number of top-1s is then flagged by the lowest raw ipTM, the lowest rank-transformed ipTM r_m and the lowest
    consensus C (ties by the fixed random order of s2_extra_checks.py check (d)). Reported: failures caught by each,
    and the rule's recall minus each signal's recall at the rule's count (in a bootstrap resample, the signal flags as
    many top-1s as the rule flags in that resample).
(2) Two seeds of one model. Per model, interface and seed (1 to 5), the top-1 is the sample with the highest ranking
    score among the seed's five (ties to the lower sample), correct if its DockQ to the reference is at least 0.23.
    Within-model joint failure: the share of interfaces on which the top-1s of two seeds of one model both fail,
    averaged over the 10 seed pairs and the three models. Between-model joint failure: the share on which the seed-1
    top-1s of two models both fail, averaged over the three model pairs (Table 1), and the same over seeds 1 to 5.
    Each is also divided by the rate expected if the two failed independently (product of their failure rates).

Gates: seed-1 labels equal per_target_primary.csv's y_m for all 366 top-1s; the failing seed pairs per model and the
failing same-seed model pairs equal a12_checks_2026-10-23/same_way_pairs.csv (369, 356, 378; 473).
All CIs: 95% percentile bootstrap over PDB entries, 10,000 draws, seed 20261022, a fresh generator per statistic.

Usage: python -I s2_flags_seeds.py <per_target_primary.csv> <prep/predictions.csv> <scores/dockq_nat.csv>
       <same_way_pairs.csv> <out.json>
Writes <out.json> and prints a summary (shipped as flags_seeds.txt).
"""
import csv
import itertools
import json
import os
import sys
from collections import defaultdict

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # our own scripts dir; -I leaves it out
from s2_extra_checks import MODELS, PAIRS, ci, load, pooled  # noqa: E402

SEED = 20261022
TAU = 0.23
SEEDS = range(1, 6)
SEED_PAIRS = list(itertools.combinations(SEEDS, 2))


def pair_col(m, n):
    return "A_" + "".join(sorted((m, n), key=MODELS.index))


def flags(T):
    P, groups, y, S = pooled(T)
    fail = 1 - y
    rule = np.array([all(T[k][pair_col(m, n)] < TAU for n in MODELS if n != m) for k, m in P])
    tie = np.random.default_rng(SEED).permutation(len(P))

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
    for s in ("iptm", "r", "C"):
        fl = lowest(allix, s, k)
        res["signals"][s] = {"caught": int(fail[fl].sum()), "recall": float(fail[fl].sum() / fail.sum()),
                             "precision": float(fail[fl].mean()),
                             "rule_minus_signal_recall": ci(lambda ix, s=s: rec_rule(ix) - rec_low(ix, s), groups,
                                                            np.random.default_rng(SEED))}
    return res


def seed_labels(T, pred_csv, nat_csv):
    rs = defaultdict(list)
    for row in csv.DictReader(open(pred_csv)):
        rs[(row["model"], row["iface"], int(row["seed"]))].append((float(row["ranking_score"]), int(row["sample"])))
    dq = {(r["model_x"], r["iface"], r["x"]): float(r["dockq"]) for r in csv.DictReader(open(nat_csv)) if r["dockq"]}
    ok = {}
    for m in MODELS:
        for r in T:
            for s in SEEDS:
                cand = rs[(m, r["iface"], s)]
                assert len(cand) == 5, (m, r["iface"], s, len(cand))
                best = max(cand, key=lambda t: (t[0], -t[1]))[1]
                ok[(m, r["iface"], s)] = int(dq[(m, r["iface"], f"s{s}_{best}")] >= TAU)
    return ok


def seeds(T, ok, same_way_csv):
    ifaces = [r["iface"] for r in T]
    # gates
    assert all(ok[(m, r["iface"], 1)] == int(r[f"y_{m}"]) for r in T for m in MODELS), "seed-1 labels differ"
    sw = list(csv.DictReader(open(same_way_csv)))
    for m in MODELS:
        mine = sum((1 - ok[(m, i, a)]) * (1 - ok[(m, i, b)]) for i in ifaces for a, b in SEED_PAIRS)
        shipped = sum(r["kind"] == "within" and r["model_x"] == m for r in sw)
        assert mine == shipped, (m, mine, shipped)
    between = sum((1 - ok[(m, i, s)]) * (1 - ok[(n, i, s)]) for i in ifaces for s in SEEDS for m, n in PAIRS)
    assert between == sum(r["kind"] == "between" for r in sw), between

    F = {(m, s): np.array([1 - ok[(m, i, s)] for i in ifaces], float) for m in MODELS for s in SEEDS}
    entries = sorted({r["entry"] for r in T})
    g = {e: np.array([k for k, r in enumerate(T) if r["entry"] == e]) for e in entries}

    def wjoint(ix, m):
        return np.mean([np.mean(F[(m, a)][ix] * F[(m, b)][ix]) for a, b in SEED_PAIRS])

    def wprod(ix, m):
        return np.mean([F[(m, a)][ix].mean() * F[(m, b)][ix].mean() for a, b in SEED_PAIRS])

    def bjoint(ix, m, n, ss=(1,)):
        return np.mean([np.mean(F[(m, s)][ix] * F[(n, s)][ix]) for s in ss])

    def bprod(ix, m, n, ss=(1,)):
        return np.mean([F[(m, s)][ix].mean() * F[(n, s)][ix].mean() for s in ss])

    def shared(ix, m, n, pairs):  # share of m's failures (first seed) also failed by n (second seed)
        return np.mean([np.sum(F[(m, a)][ix] * F[(n, b)][ix]) / np.sum(F[(m, a)][ix]) for a, b in pairs])

    W = lambda ix: np.mean([wjoint(ix, m) for m in MODELS])
    B = lambda ix: np.mean([bjoint(ix, m, n) for m, n in PAIRS])
    B5 = lambda ix: np.mean([bjoint(ix, m, n, SEEDS) for m, n in PAIRS])
    Wr = lambda ix: np.mean([wjoint(ix, m) / wprod(ix, m) for m in MODELS])
    Br = lambda ix: np.mean([bjoint(ix, m, n) / bprod(ix, m, n) for m, n in PAIRS])
    allk = np.arange(len(T))
    ordered = [(a, b) for a in SEEDS for b in SEEDS if a != b]
    res = {"failing_seed_pairs": {m: int(sum((1 - ok[(m, i, a)]) * (1 - ok[(m, i, b)]) for i in ifaces
                                             for a, b in SEED_PAIRS)) for m in MODELS},
           "failing_same_seed_model_pairs": int(between),
           "per_model": {m: {"failure_rate_by_seed": [float(F[(m, s)].mean()) for s in SEEDS],
                             "within_joint": float(wjoint(allk, m)), "within_product": float(wprod(allk, m)),
                             "within_ratio": float(wjoint(allk, m) / wprod(allk, m)),
                             "share_of_failures_repeated_by_another_seed": float(shared(allk, m, m, ordered))}
                         for m in MODELS},
           "per_pair_seed1": {f"{m}-{n}": {"joint": float(bjoint(allk, m, n)), "product": float(bprod(allk, m, n)),
                                           "ratio": float(bjoint(allk, m, n) / bprod(allk, m, n)),
                                           "joint_seeds_1to5": float(bjoint(allk, m, n, SEEDS))} for m, n in PAIRS}}
    for name, fn in (("within_joint", W), ("between_joint_seed1", B), ("between_joint_seeds_1to5", B5),
                     ("within_minus_between_seed1", lambda ix: W(ix) - B(ix)),
                     ("within_minus_between_seeds_1to5", lambda ix: W(ix) - B5(ix)),
                     ("within_ratio", Wr), ("between_ratio_seed1", Br),
                     ("within_ratio_minus_between_ratio", lambda ix: Wr(ix) - Br(ix))):
        res[name] = ci(fn, g, np.random.default_rng(SEED))
    kind = np.array([r["kind"] for r in T])
    res["by_kind"] = {kd: {"n_interfaces": int((kind == kd).sum()),
                           "within_joint": float(W(np.where(kind == kd)[0])),
                           "between_joint_seed1": float(B(np.where(kind == kd)[0]))} for kd in ("homo", "hetero")}
    return res


def main():
    primary, pred_csv, nat_csv, same_way_csv, out = sys.argv[1:6]
    T = load(primary)
    for r in T:  # load() keeps only numeric columns and iface/entry/kind; y_m as int for the gate
        for m in MODELS:
            r[f"y_{m}"] = int(r[f"y_{m}"])
    res = {"flags": flags(T), "seeds": seeds(T, seed_labels(T, pred_csv, nat_csv), same_way_csv)}
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    with open(out, "w") as fh:
        json.dump(res, fh, indent=1)

    pct = lambda d: f"{100 * d['est']:+.1f} points [{100 * d['lo']:+.1f}, {100 * d['hi']:+.1f}]"
    f = res["flags"]
    print(f"(1) Flag count without labels: the rule flags {f['rule_flags']} of {f['n_top1']} top-1s and catches "
          f"{f['rule_caught']} of {f['n_fail']} failures ({100 * f['rule_recall']:.0f}%); "
          f"{100 * f['rule_precision']:.1f}% of its flags are failures")
    for s, v in f["signals"].items():
        print(f"    the {f['rule_flags']} lowest {s}: catch {v['caught']} ({100 * v['recall']:.0f}%), "
              f"{100 * v['precision']:.1f}% of flags are failures; rule minus {s}: {pct(v['rule_minus_signal_recall'])}")
    s = res["seeds"]
    print(f"(2) Two seeds of one model (failing seed pairs {s['failing_seed_pairs']}; "
          f"failing same-seed model pairs {s['failing_same_seed_model_pairs']})")
    for m, v in s["per_model"].items():
        print(f"    {m}: failure rate by seed {[round(x, 3) for x in v['failure_rate_by_seed']]}; within-model joint "
              f"{v['within_joint']:.3f} vs product {v['within_product']:.3f} (x{v['within_ratio']:.2f}); "
              f"{100 * v['share_of_failures_repeated_by_another_seed']:.0f}% of failures repeated by another seed")
    for p, v in s["per_pair_seed1"].items():
        print(f"    {p} seed 1: joint {v['joint']:.3f} vs product {v['product']:.3f} (x{v['ratio']:.2f}); "
              f"seeds 1-5 joint {v['joint_seeds_1to5']:.3f}")
    for name in ("within_joint", "between_joint_seed1", "between_joint_seeds_1to5", "within_minus_between_seed1",
                 "within_minus_between_seeds_1to5", "within_ratio", "between_ratio_seed1",
                 "within_ratio_minus_between_ratio"):
        d = s[name]
        print(f"    {name}: {d['est']:.3f} [{d['lo']:.3f}, {d['hi']:.3f}]")
    for kd, v in s["by_kind"].items():
        print(f"    {kd} ({v['n_interfaces']} interfaces): within-model joint {v['within_joint']:.3f}, "
              f"between-model joint (seed 1) {v['between_joint_seed1']:.3f}")


if __name__ == "__main__":
    main()
