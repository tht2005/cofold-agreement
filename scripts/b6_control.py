"""B6's test: the reviewer's control on the 434 newer interfaces. Agreement against the other two models' ipTM
without their structures.

Rule: docs/discussion/log.md, "2026-12-06 12:42 +07" (written before any value was read; in force on the user's
word, 12:44). Points of the rule are cited as (n).

(1) Set: the 434 newer interfaces in 406 entries, the three models' seed-1 top-1s, 1,302 pooled predictions, from the
    stored table. Control O (fact line M16): the mean of the other two models' rank-transformed ipTM on the same
    interface. AUROC pooled (M13); combining = mean of pooled ranks, no fitting (M12). The computation is the
    release's s2_extra_checks.py, check (a): its functions load, pooled, auroc.
(2) D1 = AUROC(A) - AUROC(O).  D2 = AUROC(ipTM+A) - AUROC(ipTM+O).  Also: AUROC(O), AUROC(ipTM+O).
(4) 95% percentile bootstrap over entries, 10,000 draws, the draws of the release's ci from a fresh generator with
    seed 20261022 for each statistic (one pass here: equal seeds give equal draws), kept for
    p = min(1, 2 x min(share of draws at or below 0, share at or above 0)) (M29).
(5) Gate, before anything is printed: (i) the release's check_a, unchanged, on the 122 gives the stored main-set block
    of baseline-and-flagging.json (1e-9); (ii) the newer table has 434 interfaces, 406 entries, 1,302 predictions, its
    r columns equal the rank transform recomputed within the 434, and the point AUROCs of A and ipTM, the gain of
    ipTM+A and the number of failures equal the stored endpoints (1e-9); (iii) each of the four statistics equals the
    release's ci (estimate and interval) from the same seed. With another draw count, (iii) is not repeated.
(6) Verdict: ahead (interval above 0), not shown (includes 0), behind (below 0).

Usage: python -I b6_control.py <release scripts dir> <main-per-interface.csv> <baseline-and-flagging.json>
                               <per_target_s1_all_all.csv> <endpoints_s1_all_all.json> <out_dir> [n_boot]
"""
import json
import os
import sys

import numpy as np

rel, core_csv, stored_json, newer_csv, ep_json, out = sys.argv[1:7]
NB = int(sys.argv[7]) if len(sys.argv) > 7 else 10_000
sys.path.insert(0, rel)
import s2_extra_checks as X  # noqa: E402

SEED = 20261022
TOL = 1e-9
assert X.SEED == SEED and X.N_BOOT == 10_000 and X.MODELS == ("B2", "C1", "P1")


def diff_tree(got, want, path=""):
    """Every leaf of `want` must be in `got` and equal (numbers to TOL)."""
    bad = []
    if isinstance(want, dict):
        for k, v in want.items():
            if not isinstance(got, dict) or k not in got:
                bad.append(f"{path}/{k}: missing")
            else:
                bad += diff_tree(got[k], v, f"{path}/{k}")
    elif isinstance(want, (int, float)):
        if not abs(float(got) - float(want)) <= TOL:
            bad.append(f"{path}: {got} against stored {want}")
    elif got != want:
        bad.append(f"{path}: {got} against stored {want}")
    return bad


def keep_draws(stats, groups, seed, n_boot):
    """The draws of X.ci (rng.integers per draw, entries concatenated in drawn order), for several statistics."""
    keys = list(groups)
    rng = np.random.default_rng(seed)
    full = np.concatenate([groups[k] for k in keys])
    point = {s: float(fn(full)) for s, fn in stats.items()}
    vals = {s: np.empty(n_boot) for s in stats}
    for b in range(n_boot):
        pick = rng.integers(0, len(keys), len(keys))
        ix = np.concatenate([groups[keys[j]] for j in pick])
        for s, fn in stats.items():
            vals[s][b] = fn(ix)
    res = {}
    for s in stats:
        lo, hi = np.nanpercentile(vals[s], [2.5, 97.5])
        d = vals[s][~np.isnan(vals[s])]
        le, ge = float(np.mean(d <= 0)), float(np.mean(d >= 0))
        res[s] = {"est": point[s], "lo": float(lo), "hi": float(hi), "n_draws": int(d.size),
                  "le0": int((d <= 0).sum()), "ge0": int((d >= 0).sum()), "p": min(1.0, 2 * min(le, ge))}
    return res


def verdict(lo, hi):
    return "ahead" if lo > 0 else ("behind" if hi < 0 else "not shown")


def main():
    os.makedirs(out, exist_ok=True)
    gate = {"i": [], "ii": [], "iii": []}

    # (5 i) the release's check_a, unchanged, on the 122
    core = X.load(core_csv)
    got = X.check_a(core, np.random.default_rng(SEED))
    gate["i"] = diff_tree(got, json.load(open(stored_json))["a_core"])

    # (5 ii) the newer table
    T = X.load(newer_csv)
    P, groups, y, S = X.pooled(T)
    if (len(T), len(groups), len(P)) != (434, 406, 1302):
        gate["ii"].append(f"sizes {len(T)}, {len(groups)}, {len(P)}")
    for m in X.MODELS:
        v = np.array([r[f"iptm_{m}"] for r in T])
        ecdf = np.array([(v <= x).mean() for x in v])
        dmax = float(np.max(np.abs(ecdf - np.array([r[f"r_{m}"] for r in T]))))
        if not dmax <= TOL:
            gate["ii"].append(f"r_{m} differs from the rank transform within the 434 by up to {dmax}")
    e2 = json.load(open(ep_json))["E2"]
    pts = {"auroc A": (X.auroc(y, S["A"]), e2["auroc"]["A"]["est"]),
           "auroc ipTM": (X.auroc(y, S["iptm"]), e2["auroc"]["iptm"]["est"]),
           "gain ipTM+A": (X.auroc(y, S["iptm+A"]) - X.auroc(y, S["iptm"]), e2["delta1_iptmA_minus_iptm"]["est"]),
           "n_fail": (int((1 - y).sum()), e2["n_fail"]), "n_pairs": (len(P), e2["n_pairs"])}
    for k, (g, w) in pts.items():
        if not abs(float(g) - float(w)) <= TOL:
            gate["ii"].append(f"{k}: {g} against stored {w}")

    # the four statistics, on the same draws
    A, O, IA, IO = S["A"], S["O_mean_r"], S["iptm+A"], S["iptm+O_mean_r"]
    stats = {"auroc_O": lambda ix: X.auroc(y[ix], O[ix]),
             "auroc_iptm+O": lambda ix: X.auroc(y[ix], IO[ix]),
             "D1_A_minus_O": lambda ix: X.auroc(y[ix], A[ix]) - X.auroc(y[ix], O[ix]),
             "D2_iptmA_minus_iptmO": lambda ix: X.auroc(y[ix], IA[ix]) - X.auroc(y[ix], IO[ix])}
    res = keep_draws(stats, groups, SEED, NB)

    # (5 iii) against the release's ci, a fresh generator per statistic
    if NB == 10_000:
        for s, fn in stats.items():
            ref = X.ci(fn, groups, np.random.default_rng(SEED))
            for f in ("est", "lo", "hi"):
                if res[s][f] != ref[f]:
                    gate["iii"].append(f"{s}.{f}: {res[s][f]} against the release's ci {ref[f]}")

    json.dump(gate, open(os.path.join(out, "gate.json" if NB == 10_000 else f"gate_{NB}.json"), "w"), indent=1)
    if any(gate.values()):
        print("GATE FAILED; nothing is printed:", json.dumps({k: v for k, v in gate.items() if v}, indent=1))
        sys.exit(3)
    print("GATE passed: (i) the 122's stored control block reproduced (1e-9); (ii) the newer table's sizes, rank "
          "transform, point AUROCs, gain and failures equal the stored endpoints (1e-9); "
          + ("(iii) the four statistics equal the release's ci exactly" if NB == 10_000 else
             "(iii) not repeated at this draw count"))

    for s in ("D1_A_minus_O", "D2_iptmA_minus_iptmO"):
        res[s]["verdict"] = verdict(res[s]["lo"], res[s]["hi"])
    full = {"rule": "docs/discussion/log.md, 2026-12-06 12:42 +07", "set": "434 newer interfaces, seed 1",
            "n_boot": NB, "seed": SEED, "gate": "passed", "n_pairs": len(P), "n_fail": int((1 - y).sum()),
            "n_entries": len(groups), "gate_122": {k: got[k] for k in ("A_minus_O_mean_r", "Deq_O_mean_r")}
            | {"auroc_O": got["auroc"]["O_mean_r"]},
            "points_newer": {k: float(g) for k, (g, _) in pts.items()}, "stats": res}
    tag = "" if NB == 10_000 else f"_{NB}"
    json.dump(full, open(os.path.join(out, f"b6_control{tag}.json"), "w"), indent=1)
    lines = [f"newer interfaces, seed 1: {len(P)} predictions, {int((1 - y).sum())} failures, {len(groups)} entries; "
             f"{NB} draws, seed {SEED}"]
    for s in ("auroc_O", "auroc_iptm+O"):
        r = res[s]
        lines.append(f"{s:22s} {r['est']:.4f} [{r['lo']:.4f}, {r['hi']:.4f}]")
    for s in ("D1_A_minus_O", "D2_iptmA_minus_iptmO"):
        r = res[s]
        lines.append(f"{s:22s} {r['est']:+.4f} [{r['lo']:+.4f}, {r['hi']:+.4f}]  p={r['p']:.5f} "
                     f"(le0 {r['le0']}, ge0 {r['ge0']} of {r['n_draws']})  {r['verdict']}")
    open(os.path.join(out, f"b6_control{tag}.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
