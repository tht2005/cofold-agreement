"""B5's test: how often two wrong top-1s agree, between two models and within one model, at other agreement
thresholds and on the same interfaces.

Rule: docs/discussion/log.md, "2026-12-06 10:47 +07" (written before any value was read; in force on the user's
word, 10:51). Points of the rule are cited as (n).

(1) A top-1 fails when its DockQ to the experimental structure is below 0.23; the failing pairs are the paper's in
    every cell. Only "agree" moves: the symmetric score at least t.
(2) t in 0.10, 0.23, 0.49.
(3) between = an interface and two models whose seed-1 top-1s both fail; within = an interface, a model and two
    seeds whose top-1s both fail (the 122: seeds 1 to 5; the newer interfaces: seeds 1 and 2).
(4) "all" = agreeing pairs over all pairs. "same" = interfaces with at least one pair of each kind; per interface the
    share of its between pairs and of its within pairs that agree; means over these interfaces, each counted once.
(6) 95% percentile bootstrap over PDB entries. "all": the release's boot_rates (s2_same_way.py), seed 20261023,
    re-implemented to keep the draws. "same": entries of those interfaces, ratio of sums, seed 20261206.
    p = min(1, 2 x min(share of draws at or below 0, share at or above 0)).
(7) Gate: the cells at 0.23 over all pairs must equal the stored printed values, before any other cell is computed.

Usage: python -I b5_shares.py <same_way_pairs.csv> <same_way.json> <per_target_s1.csv> <per_target_s2.csv>
                              <agree5.json> <tops.json> <extra.json> <out_dir> [n_boot]
"""
import csv
import json
import os
import sys

import numpy as np

M3 = ("B2", "C1", "P1")
PAIRS = (("B2", "C1"), ("B2", "P1"), ("C1", "P1"))
TS = (0.10, 0.23, 0.49)
SEED_ALL, SEED_SAME = 20261023, 20261206
PRINTED = {"main": (15, 93, 667, 1103), "newer": (104, 384, 261, 426)}


def load_main(path):
    """The 122: (iface, entry, A) of every failing pair; the entry list is the one boot_rates used (all row sets)."""
    ok = [r for r in csv.DictReader(open(path)) if not r["error"]]
    b = [(r["iface"], r["entry"], float(r["A"])) for r in ok if r["kind"] == "between" and r["tag"] == "s1"]
    w = [(r["iface"], r["entry"], float(r["A"])) for r in ok if r["kind"] == "within"]
    return b, w, sorted({r["entry"] for r in ok})


def load_newer(t1, t2, agree_path, tops_path):
    """The newer interfaces, as x1_lines.seed_lines builds its rows (seed-1 label, three models)."""
    T1, T2 = list(csv.DictReader(open(t1))), list(csv.DictReader(open(t2)))
    assert [r["iface"] for r in T1] == [r["iface"] for r in T2] and len(T1) == 434
    agree, tops = json.load(open(agree_path)), json.load(open(tops_path))
    fail = lambda r, m: int(float(r[f"y_{m}"])) == 0

    def sym(i, m, a, n, b_):
        return 0.5 * (agree[f"{i}|{m}|{a}|{n}|{b_}"] + agree[f"{i}|{n}|{b_}|{m}|{a}"])

    b, w = [], []
    for r1, r2 in zip(T1, T2):
        i, e = r1["iface"], r1["entry"]
        for m, n in PAIRS:
            if fail(r1, m) and fail(r1, n):
                b.append((i, e, sym(i, m, tops[f"{m}|{i}|1"], n, tops[f"{n}|{i}|1"])))
        for m in M3:
            if fail(r1, m) and fail(r2, m):
                w.append((i, e, sym(i, m, tops[f"{m}|{i}|1"], m, tops[f"{m}|{i}|2"])))
    return b, w, sorted({e for _, e, _ in b + w})


def summ(d):
    lo, hi = np.percentile(d, [2.5, 97.5])
    return float(lo), float(hi)


def pval(d):
    le, ge = float(np.mean(d <= 0)), float(np.mean(d >= 0))
    return min(1.0, 2 * min(le, ge))


def verdict(lo, hi):
    return "holds" if lo > 0 else ("reversed" if hi < 0 else "not shown")


def cell_all(b, w, entries, t, n_boot):
    ix = {e: j for j, e in enumerate(entries)}
    S = {k: np.zeros(len(entries)) for k in ("b", "w")}
    N = {k: np.zeros(len(entries)) for k in ("b", "w")}
    for k, rows in (("b", b), ("w", w)):
        for _, e, a in rows:
            S[k][ix[e]] += float(a >= t)
            N[k][ix[e]] += 1
    W = np.random.default_rng(SEED_ALL).multinomial(len(entries), np.full(len(entries), 1 / len(entries)), size=n_boot)
    dr = {k: (W @ S[k]) / np.maximum(W @ N[k], 1e-12) for k in ("b", "w")}
    out = {}
    for k, name in (("b", "between"), ("w", "within")):
        lo, hi = summ(dr[k])
        out[name] = {"k": int(S[k].sum()), "n": int(N[k].sum()), "est": float(S[k].sum() / N[k].sum()), "lo": lo, "hi": hi}
    d = dr["w"] - dr["b"]
    lo, hi = summ(d)
    out["within - between"] = {"est": out["within"]["est"] - out["between"]["est"], "lo": lo, "hi": hi, "p": pval(d),
                               "n_draws": int(n_boot), "verdict": verdict(lo, hi)}
    return out


def cell_same(b, w, t, n_boot):
    per = {}
    for k, rows in (("b", b), ("w", w)):
        for i, e, a in rows:
            per.setdefault(i, {"e": e, "b": [], "w": []})[k].append(float(a >= t))
    common = {i: v for i, v in per.items() if v["b"] and v["w"]}
    entries = sorted({v["e"] for v in common.values()})
    ix = {e: j for j, e in enumerate(entries)}
    Sb, Sw, N = np.zeros(len(entries)), np.zeros(len(entries)), np.zeros(len(entries))
    for v in common.values():
        Sb[ix[v["e"]]] += np.mean(v["b"])
        Sw[ix[v["e"]]] += np.mean(v["w"])
        N[ix[v["e"]]] += 1
    W = np.random.default_rng(SEED_SAME).multinomial(len(entries), np.full(len(entries), 1 / len(entries)), size=n_boot)
    den = W @ N
    keep = den > 0
    db, dw = (W @ Sb)[keep] / den[keep], (W @ Sw)[keep] / den[keep]
    out = {"n_interfaces": len(common), "n_entries": len(entries),
           "pairs_between": int(sum(len(v["b"]) for v in common.values())),
           "pairs_within": int(sum(len(v["w"]) for v in common.values())),
           "pairs_between_left_out": int(len(b) - sum(len(v["b"]) for v in common.values())),
           "pairs_within_left_out": int(len(w) - sum(len(v["w"]) for v in common.values())),
           "draws_left_out": int((~keep).sum())}
    for name, S, d in (("between", Sb, db), ("within", Sw, dw)):
        lo, hi = summ(d)
        out[name] = {"est": float(S.sum() / N.sum()), "lo": lo, "hi": hi}
    d = dw - db
    lo, hi = summ(d)
    out["within - between"] = {"est": float((Sw.sum() - Sb.sum()) / N.sum()), "lo": lo, "hi": hi, "p": pval(d),
                               "n_draws": int(keep.sum()), "verdict": verdict(lo, hi)}
    return out


def gate(name, got, want_b, want_w, want_d, sign):
    """got: this script's cell at 0.23 over all pairs; want_*: the stored printed values. sign -1: stored as b - w."""
    bad = []
    kb, nb, kw, nw = PRINTED[name]
    if (got["between"]["k"], got["between"]["n"], got["within"]["k"], got["within"]["n"]) != (kb, nb, kw, nw):
        bad.append(f"counts {got['between']['k']}/{got['between']['n']}, {got['within']['k']}/{got['within']['n']}")
    for lab, g, s in (("between", got["between"], want_b), ("within", got["within"], want_w)):
        for f in ("k", "n", "est", "lo", "hi"):
            if abs(g[f] - s[f]) > 1e-9:
                bad.append(f"{lab}.{f}: {g[f]} against stored {s[f]}")
    g = got["within - between"]
    st = {"est": sign * want_d["est"], "lo": want_d["lo"] if sign > 0 else -want_d["hi"],
          "hi": want_d["hi"] if sign > 0 else -want_d["lo"]}
    for f in ("est", "lo", "hi"):
        if abs(g[f] - st[f]) > 1e-9:
            bad.append(f"difference.{f}: {g[f]} against stored {st[f]}")
    return bad


def main():
    pairs122, sw_json, t1, t2, agree, tops, extra, out = sys.argv[1:9]
    n_boot = int(sys.argv[9]) if len(sys.argv) > 9 else 10_000
    os.makedirs(out, exist_ok=True)
    data = {"main": load_main(pairs122), "newer": load_newer(t1, t2, agree, tops)}

    # (7) the gate, at 10,000 draws, before any other cell
    sw = json.load(open(sw_json))["rates"]
    ex = json.load(open(extra))["seeds"]["s1_all_all"]["same_wrong_answer"]
    g = {"main": gate("main", cell_all(*data["main"], 0.23, 10_000), sw["between_s1"], sw["within_s1to5"],
                      sw["between_s1 - within_s1to5"], -1),
         "newer": gate("newer", cell_all(*data["newer"], 0.23, 10_000), ex["between"], ex["within"],
                       ex["within - between"], +1)}
    json.dump(g, open(os.path.join(out, "gate.json"), "w"), indent=1)
    if any(g.values()):
        print("GATE FAILED; no other cell computed:", json.dumps(g, indent=1))
        sys.exit(3)
    print("GATE passed: the cells at 0.23 over all pairs equal the stored printed values on both sets (1e-9)")

    res = {"rule": "docs/discussion/log.md, 2026-12-06 10:47 +07", "n_boot": n_boot, "thresholds": list(TS),
           "seeds": {"all": SEED_ALL, "same": SEED_SAME}, "gate": "passed", "cells": {}}
    lines = []
    f = lambda c: f"{100 * c['est']:5.1f}% [{100 * c['lo']:5.1f}, {100 * c['hi']:5.1f}]"
    for name in ("main", "newer"):
        b, w, entries = data[name]
        for way in ("all", "same"):
            for t in TS:
                c = cell_all(b, w, entries, t, n_boot) if way == "all" else cell_same(b, w, t, n_boot)
                res["cells"][f"{name}|{way}|{t:.2f}"] = c
                d = c["within - between"]
                cnt = (f"{c['between']['k']}/{c['between']['n']} | {c['within']['k']}/{c['within']['n']}" if way == "all"
                       else f"{c['n_interfaces']} interfaces in {c['n_entries']} entries; pairs {c['pairs_between']} | "
                            f"{c['pairs_within']}")
                lines.append(f"{name:5s} {way:4s} t={t:.2f}  between {f(c['between'])}  within {f(c['within'])}  "
                             f"diff {100 * d['est']:+5.1f} [{100 * d['lo']:+5.1f}, {100 * d['hi']:+5.1f}] p={d['p']:.5f} "
                             f"({d['n_draws']} draws) {d['verdict']}  ({cnt})")
    tag = "" if n_boot == 10_000 else f"_{n_boot}"
    json.dump(res, open(os.path.join(out, f"b5_shares{tag}.json"), "w"), indent=1)
    open(os.path.join(out, f"b5_shares{tag}.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
