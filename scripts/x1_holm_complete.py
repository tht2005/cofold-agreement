"""Holm over the complete list asked by the user's second note (5 Dec 2026, point 1): the 42, X2's gain on 112 in place
of "Gain over chain-pair ipTM, 89 interfaces", the X1 differences, and the follow-up's two label differences.

Three of the new differences have no p-value: their draws were not kept (X2: x2_stats.py; follow-up: s3_label_check1.py,
s3_lattice.py). Nothing is run for them here. A difference whose interval includes 0 is placed by a bound: a 95%
percentile interval that includes 0 gives p >= 0.05, a 97.5% one gives p >= 0.025 (M29's p from the same draws). The two
whose intervals exclude 0 (+0.087 on 112, +0.393) are shown under both ends: p 0 (below every other p) and p 0.05
(above every p that matters), and the largest p at which each would itself stand is printed.

p-values: x1_pvalues_10000.csv, with the four logged 100,000-draw values (log 5 Dec 20:41) taken from the n100000 table,
exactly as x1_holm.py does. Pure Python.
Usage: python3 -I x1_holm_complete.py <multiple-comparisons.csv> <x1_pvalues_10000.csv> <x1_pvalues_100000.csv>
"""
import csv
import sys

ALPHA = 0.05
mc_path, p10, p100 = sys.argv[1:4]
X1 = {(r["file"], r["path"]): r for r in csv.DictReader(open(p10))}
RECOMPUTE = {("ep/lines_s1_all_simhi.json", "flags/signals/iptm/rule_minus_signal_recall"),
             ("ep/lines_s1_all_all.json", "gain_per_model/C1/gain"),
             ("extra_e2.json", "P1/one_other_model_minus_second_seed"),
             ("ep/lines_s1_all_stable.json", "flags/signals/iptm/rule_minus_signal_recall")}
got = set()
for r in csv.DictReader(open(p100)):
    f = r["file"]
    if f.startswith("lines_") and f.endswith("_n100000.json"):
        f = "ep/" + f.replace("_n100000", "")
    if (f, r["path"]) in RECOMPUTE:
        assert abs(float(r["est"]) - float(X1[(f, r["path"])]["est"])) < 1e-12
        X1[(f, r["path"])] = dict(r, file=f)
        got.add((f, r["path"]))
assert got == RECOMPUTE

E = "ep/endpoints_s1_all_all.json"
L = "ep/lines_s1_all_all.json"
PAIRS = ("B2-C1", "B2-P1", "C1-P1")
X1ITEMS = {
    **{f"X1-3 {q}": (E, f"E1/{q}/joint_minus_product") for q in PAIRS},
    **{f"X1-4 {q}": ("ep/endpoints_s1_hetero_all.json", f"E1/{q}/joint_minus_product") for q in PAIRS},
    "X1-5": ("extra.json", "seeds/s1_all_all/W_minus_B"),
    "X1-5 hetero": ("extra.json", "seeds/s1_hetero_all/W_minus_B"),
    "X1-6": ("extra.json", "seeds/s1_all_all/same_wrong_answer/within - between"),
    "X1-7 ipTM": (L, "flags/signals/iptm/rule_minus_signal_recall"),
    "X1-7 r": (L, "flags/signals/r/rule_minus_signal_recall"),
    "X1-8": (E, "E2/delta1_iptmA_minus_iptm"),
    **{f"X1-9 {m}": (L, f"gain_per_model/{m}/gain") for m in ("B2", "C1", "P1")},
    "X1-11 gain": ("ep/endpoints_s2_all_all.json", "E2/delta1_iptmA_minus_iptm"),
    "X1-11 rule": ("ep/lines_s2_all_all.json", "flags/signals/iptm/rule_minus_signal_recall"),
    "X1-12": ("extra.json", "equal_cost/pooled/other_minus_second_seed"),
    "X1-12b": ("extra_e2.json", "pooled/one_other_model_minus_second_seed"),
    **{f"X1-12b {m}": ("extra_e2.json", f"{m}/one_other_model_minus_second_seed") for m in ("B2", "C1", "P1")},
    "X1-14 gain": ("ep/endpoints_s1_all_stable.json", "E2/delta1_iptmA_minus_iptm"),
    "X1-14 rule": ("ep/lines_s1_all_stable.json", "flags/signals/iptm/rule_minus_signal_recall"),
    "X1-14 share": ("extra.json", "seeds/s1_all_stable/same_wrong_answer/within - between"),
    **{f"X1-14 {q}": ("ep/endpoints_s1_all_stable.json", f"E1/{q}/joint_minus_product") for q in PAIRS},
    "X1-15 hi gain": ("ep/endpoints_s1_all_simhi.json", "E2/delta1_iptmA_minus_iptm"),
    "X1-15 lo gain": ("ep/endpoints_s1_all_simlo.json", "E2/delta1_iptmA_minus_iptm"),
    "X1-15 diff": ("extra_h_p.json", "similarity_gain_below_minus_above"),
    "X1-15 hi rule": ("ep/lines_s1_all_simhi.json", "flags/signals/iptm/rule_minus_signal_recall"),
}
H_P = 0.008  # extra_h_p.json (line (h)): p 0.008, 10,000 draws; interval [0.0168, 0.1110]
H_LO = 0.016806034716852963


def x1(k):
    if k == "X1-15 diff":
        return H_P, H_LO
    r = X1[X1ITEMS[k]]
    return float(r["p"]), float(r["lo"])


# New differences outside X1: (p or None, called detectable, bound when p is None)
OTHER = {
    "X2 +0.087 on 112 (replaces the 89-line)": (None, True, None),
    "F7 PISA stable +0.393": (None, True, None),
    "F7 crystal contact +0.0027 (97.5% interval includes 0)": (None, False, 0.025),
    "F7 largest contact +0.161 (97.5% interval includes 0)": (None, False, 0.025),
    "X2 chain-pair minus complex ipTM +0.008 (interval includes 0)": (None, False, 0.05),
}

REC19 = (["X1-3 " + q for q in PAIRS] + ["X1-4 " + q for q in PAIRS] +
         ["X1-6", "X1-8", "X1-7 ipTM", "X1-7 r", "X1-12b", "X1-15 lo gain", "X1-15 hi gain", "X1-15 hi rule",
          "X1-14 gain", "X1-14 share"] + ["X1-14 " + q for q in PAIRS])
SCEN = {
    "A. sentences as proposed (table 5d50d24f): 19 X1 + X2 112 + 2 F7":
        (REC19, ["X2 +0.087 on 112 (replaces the 89-line)", "F7 PISA stable +0.393",
                 "F7 crystal contact +0.0027 (97.5% interval includes 0)"]),
    "B. A + the reasons of rows 4 and 6 (newer per-model gains, line (h))":
        (REC19 + ["X1-9 B2", "X1-9 C1", "X1-9 P1", "X1-15 diff"],
         ["X2 +0.087 on 112 (replaces the 89-line)", "F7 PISA stable +0.393",
          "F7 crystal contact +0.0027 (97.5% interval includes 0)"]),
}
# C (21:3x, after reading page parts 3-10 and the third message's point IV): B plus the newer seed-2 lines that parallel
# the 122's per-seed lines (gain, rule), and the p-0 lines the newer paragraph prints if it repeats the seed comparison
# and O5 prints X1-12 beside X1-12b.
SCEN["C. B + newer seed 2 (gain, rule) + p-0 lines X1-5, X1-5 hetero, X1-12 (recommended)"] = (
    SCEN["B. A + the reasons of rows 4 and 6 (newer per-model gains, line (h))"][0] +
    ["X1-11 gain", "X1-11 rule", "X1-5", "X1-5 hetero", "X1-12"],
    SCEN["B. A + the reasons of rows 4 and 6 (newer per-model gains, line (h))"][1])
ADD = {  # each alone on top of B
    "+ PISA-stable rule (X1-14 rule)": (["X1-14 rule"], []),
    "+ seed-2 rule (X1-11 rule)": (["X1-11 rule"], []),
    "+ per-model X1-12b": (["X1-12b B2", "X1-12b C1", "X1-12b P1"], []),
    "+ X2 +0.008 (if Results says chain-pair ipTM is not better)":
        ([], ["X2 chain-pair minus complex ipTM +0.008 (interval includes 0)"]),
}

mc = list(csv.DictReader(open(mc_path)))
assert len(mc) == 42
base = [(f"P:{r['difference']}", float(r["two-sided p"]), r["called detectable in the text"] == "yes") for r in mc]


def holm(members):
    order = sorted(range(len(members)), key=lambda i: members[i][1])
    m, out, stopped = len(members), {}, False
    for rank, i in enumerate(order, 1):
        k, p = members[i][:2]
        th = ALPHA / (m - rank + 1)
        ok = (not stopped) and p <= th
        stopped = stopped or not ok
        out[k] = (rank, th, ok)
    return out


alone = holm(base)
assert sum(v[2] for v in alone.values()) == 31
REPL = "P:Gain over chain-pair ipTM, 89 interfaces"


def family(x1keys, others, unknown_p):
    fam = [b for b in base if b[0] != REPL]
    fam += [(k, x1(k)[0], x1(k)[1] > 0) for k in x1keys]
    for o in others:
        p, called, bound = OTHER[o]
        fam.append((o, bound if bound is not None else unknown_p, called))
    return fam


def report(name, x1keys, others):
    print(f"\n== {name}")
    for up in (0.0, 0.05):
        fam = family(x1keys, others, up)
        h = holm(fam)
        fall42 = [k[2:] for k, *_ in base if k != REPL and alone[k][2] and not h[k][2]]
        newfall = [k for k, *_ in fam if not k.startswith("P:") and not h[k][2]]
        called = sum(c for *_, c in fam)
        stand = sum(v[2] for v in h.values())
        calledfall = sum(c and not h[k][2] for k, _, c in fam)
        print(f"  unknown p of +0.087 (112) and +0.393 = {up}: family {len(fam)}; N140 {len(fam)} / {called} / {stand};"
              f" N141 {calledfall}")
        print(f"    of the 31 now fall: {fall42 or 'none'}")
        print(f"    new differences that fall: {newfall}")
        near = [(k, p, h[k][1]) for k, p, _ in fam if p > 0 and h[k][1] / 2 <= p <= 2 * h[k][1]]
        print("    p within a factor 2 of its threshold: " +
              "; ".join(f"{k} p {p:.5f} th {th:.5f}" for k, p, th in near))
    fam = family(x1keys, others, 0.0)
    for o in others:
        if OTHER[o][0] is None and OTHER[o][2] is None:
            lo, hi = 0.0, 0.05
            unk = [oo for oo in others if OTHER[oo][2] is None]
            for _ in range(60):
                mid = (lo + hi) / 2
                f2 = [(k, (mid if k in unk else p), c) for k, p, c in fam]
                lo, hi = (mid, hi) if holm(f2)[o][2] else (lo, mid)
            print(f"    {o}: stands while its p (and the other unknown's) is at most {lo:.5f}")


print("X1 members, p and lower end:")
for k in X1ITEMS:
    p, lo = x1(k)
    print(f"  {k:14s} p {p:.5f} lo {lo:+.4f}")
for n, (a, b) in SCEN.items():
    report(n, a, b)
Ba, Bb = SCEN["B. A + the reasons of rows 4 and 6 (newer per-model gains, line (h))"]
for n, (a, b) in ADD.items():
    report("B " + n, Ba + a, Bb + b)
Ca, Cb = SCEN["C. B + newer seed 2 (gain, rule) + p-0 lines X1-5, X1-5 hetero, X1-12 (recommended)"]
for n, (a, b) in {"+ PISA-stable rule (X1-14 rule)": (["X1-14 rule"], []),
                  "+ largest crystal contact +0.161": ([], ["F7 largest contact +0.161 (97.5% interval includes 0)"]),
                  "+ both": (["X1-14 rule"], ["F7 largest contact +0.161 (97.5% interval includes 0)"])}.items():
    report("C " + n, Ca + a, Cb + b)
