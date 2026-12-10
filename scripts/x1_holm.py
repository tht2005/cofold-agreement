"""Holm's step-down adjustment (family-wise 0.05) over the paper's 42 differences plus a list of X1 differences.

The 42: the packet's results/multiple-comparisons.csv (p-values as approved). X1: x1_pvalues_<n>.csv written by
x1_pvals.py (p = min(1, 2 x min(share <= 0, share >= 0)), fact line M29), with a 100,000-draw file taking precedence
where given. Pure Python; prints, for each list, every member's p, rank, threshold and verdict, and which of the 42
and which X1 members fall.

Usage: python3 -I x1_holm.py <multiple-comparisons.csv> <x1_pvalues_10000.csv> [<x1_pvalues_100000.csv>]
"""
import csv
import sys

ALPHA = 0.05
mc_path, p10 = sys.argv[1:3]
p100 = sys.argv[3] if len(sys.argv) > 3 else None

X1 = {(r["file"], r["path"]): r for r in csv.DictReader(open(p10))}
# M29: only the four p-values logged at 20:41 (within a factor 2 of a threshold) take their 100,000-draw value
RECOMPUTE = {("ep/lines_s1_all_simhi.json", "flags/signals/iptm/rule_minus_signal_recall"),
             ("ep/lines_s1_all_all.json", "gain_per_model/C1/gain"),
             ("extra_e2.json", "P1/one_other_model_minus_second_seed"),
             ("ep/lines_s1_all_stable.json", "flags/signals/iptm/rule_minus_signal_recall")}
if p100:
    got = set()
    for r in csv.DictReader(open(p100)):
        f = r["file"]
        if f.startswith("lines_") and f.endswith("_n100000.json"):
            f = "ep/" + f.replace("_n100000", "")
        if (f, r["path"]) in RECOMPUTE:
            assert abs(float(r["est"]) - float(X1[(f, r["path"])]["est"])) < 1e-12, (f, r["path"])
            X1[(f, r["path"])] = dict(r, file=f)
            got.add((f, r["path"]))
    assert got == RECOMPUTE, RECOMPUTE - got

E = "ep/endpoints_s1_all_all.json"
PAIRS = ("B2-C1", "B2-P1", "C1-P1")
ITEMS = {
    # id: (label, file, path)
    **{f"X1-3 {q}": (f"joint - product {q}, newer, seed 1", E, f"E1/{q}/joint_minus_product") for q in PAIRS},
    **{f"X1-4 {q}": (f"joint - product {q}, heteromeric", "ep/endpoints_s1_hetero_all.json",
                     f"E1/{q}/joint_minus_product") for q in PAIRS},
    "X1-5": ("two seeds minus two models, joint failure (W - B)", "extra.json", "seeds/s1_all_all/W_minus_B"),
    "X1-6": ("same wrong answer, within minus between", "extra.json",
             "seeds/s1_all_all/same_wrong_answer/within - between"),
    "X1-7 ipTM": ("rule minus as many lowest ipTM", "ep/lines_s1_all_all.json",
                  "flags/signals/iptm/rule_minus_signal_recall"),
    "X1-7 r": ("rule minus as many lowest ranked ipTM", "ep/lines_s1_all_all.json",
               "flags/signals/r/rule_minus_signal_recall"),
    "X1-7 homo": ("rule minus lowest ipTM, homomeric", "ep/lines_s1_homo_all.json",
                  "flags/signals/iptm/rule_minus_signal_recall"),
    "X1-7 hetero": ("rule minus lowest ipTM, heteromeric", "ep/lines_s1_hetero_all.json",
                    "flags/signals/iptm/rule_minus_signal_recall"),
    "X1-8": ("gain over ipTM, pooled", E, "E2/delta1_iptmA_minus_iptm"),
    **{f"X1-9 {m}": (f"gain over ipTM, {m}", "ep/lines_s1_all_all.json", f"gain_per_model/{m}/gain")
       for m in ("B2", "C1", "P1")},
    "X1-10 homo": ("gain over ipTM, homomeric", "ep/endpoints_s1_homo_all.json", "E2/delta1_iptmA_minus_iptm"),
    "X1-10 hetero": ("gain over ipTM, heteromeric", "ep/endpoints_s1_hetero_all.json", "E2/delta1_iptmA_minus_iptm"),
    "X1-11 gain": ("gain over ipTM, seed 2", "ep/endpoints_s2_all_all.json", "E2/delta1_iptmA_minus_iptm"),
    "X1-11 rule": ("rule minus lowest ipTM, seed 2", "ep/lines_s2_all_all.json",
                   "flags/signals/iptm/rule_minus_signal_recall"),
    "X1-11 share": ("same wrong answer, within minus between, seed 2", "extra.json",
                    "seeds/s2_all_all/same_wrong_answer/within - between"),
    "X1-12": ("two other models minus second run, pooled", "extra.json", "equal_cost/pooled/other_minus_second_seed"),
    **{f"X1-12 {m}": (f"two other models minus second run, {m}", "extra.json",
                      f"equal_cost/{m}/other_minus_second_seed") for m in ("B2", "C1", "P1")},
    "X1-12b": ("one other model minus second run, pooled", "extra_e2.json",
               "pooled/one_other_model_minus_second_seed"),
    **{f"X1-12b {m}": (f"one other model minus second run, {m}", "extra_e2.json",
                       f"{m}/one_other_model_minus_second_seed") for m in ("B2", "C1", "P1")},
    "X1-13 gain": ("five models: gain over ipTM", "five/lines_five.json", "pooled/gain_over_iptm"),
    "X1-13 rule": ("five models: rule minus lowest ipTM", "five/lines_five.json",
                   "flags/signals/iptm/rule_minus_signal_recall"),
    "X1-13 share": ("five models: within minus between share", "five/lines_five.json",
                    "seeds/same_wrong_answer/within - between"),
    "X1-14 gain": ("PISA-stable 330: gain over ipTM", "ep/endpoints_s1_all_stable.json", "E2/delta1_iptmA_minus_iptm"),
    "X1-14 rule": ("PISA-stable 330: rule minus lowest ipTM", "ep/lines_s1_all_stable.json",
                   "flags/signals/iptm/rule_minus_signal_recall"),
    "X1-14 share": ("PISA-stable 330: within minus between share", "extra.json",
                    "seeds/s1_all_stable/same_wrong_answer/within - between"),
    **{f"X1-14 {q}": (f"PISA-stable 330: joint - product {q}", "ep/endpoints_s1_all_stable.json",
                      f"E1/{q}/joint_minus_product") for q in PAIRS},
    "X1-15 hi gain": ("similarity >= 0.5: gain over ipTM", "ep/endpoints_s1_all_simhi.json",
                      "E2/delta1_iptmA_minus_iptm"),
    "X1-15 lo gain": ("similarity < 0.5: gain over ipTM", "ep/endpoints_s1_all_simlo.json",
                      "E2/delta1_iptmA_minus_iptm"),
    "X1-15 diff": ("gain below minus above similarity 0.5 (line (h))", "extra_h_p.json",
                   "similarity_gain_below_minus_above"),
    "X1-15 hi rule": ("similarity >= 0.5: rule minus lowest ipTM", "ep/lines_s1_all_simhi.json",
                      "flags/signals/iptm/rule_minus_signal_recall"),
    "X1-15 lo rule": ("similarity < 0.5: rule minus lowest ipTM", "ep/lines_s1_all_simlo.json",
                      "flags/signals/iptm/rule_minus_signal_recall"),
}

# Lists of X1 differences (see the table file for which sentence prints each)
RECOMMENDED = (["X1-3 " + q for q in PAIRS] + ["X1-4 " + q for q in PAIRS] +
               ["X1-6", "X1-8", "X1-7 ipTM", "X1-7 r", "X1-12b", "X1-15 lo gain", "X1-15 hi gain", "X1-15 hi rule",
                "X1-14 gain", "X1-14 share"] + ["X1-14 " + q for q in PAIRS])
PER_MODEL = ["X1-9 B2", "X1-9 C1", "X1-9 P1", "X1-12b B2", "X1-12b C1", "X1-12b P1"]
LISTS = {
    "recommended": RECOMMENDED,
    "recommended + PISA-stable rule": RECOMMENDED + ["X1-14 rule"],
    "recommended + line (h) below minus above": RECOMMENDED + ["X1-15 diff"],
    "recommended + per-model X1-9 and X1-12b": RECOMMENDED + PER_MODEL,
    "every X1 difference listed above": list(ITEMS),
}


def x1p(k):
    lab, f, path = ITEMS[k]
    r = X1[(f, path)]
    return float(r["p"]), lab, r


def holm(members):
    """members: list of (key, p). Returns {key: (rank, threshold, verdict)}; ties keep list order."""
    order = sorted(range(len(members)), key=lambda i: members[i][1])
    m, out, stopped = len(members), {}, False
    for rank, i in enumerate(order, 1):
        k, p = members[i]
        th = ALPHA / (m - rank + 1)
        ok = (not stopped) and p <= th
        stopped = stopped or not ok
        out[k] = (rank, th, "stands" if ok else "falls")
    return out


mc = list(csv.DictReader(open(mc_path)))
assert len(mc) == 42
base = [(f"P:{r['difference']}", float(r["two-sided p"])) for r in mc]
chk = holm(base)
assert sum(v[2] == "stands" for v in chk.values()) == 31, "the 42 alone do not reproduce N140"

print("X1 differences, p (draws):")
for k in ITEMS:
    p, lab, r = x1p(k)
    print(f"  {k:16s} {lab:55s} est {float(r['est']):+.4f} [{float(r['lo']):+.4f}, {float(r['hi']):+.4f}] "
          f"p {p:.5f} ({r['n_draws']})")
for name, keys in LISTS.items():
    fam = base + [(k, x1p(k)[0]) for k in keys]
    h = holm(fam)
    fall42 = [k[2:] for k, _ in base if h[k][2] == "falls" and chk[k][2] == "stands"]
    print(f"\n== {name}: {len(keys)} X1 differences, family {len(fam)}")
    for k in keys:
        rank, th, v = h[k]
        print(f"  {k:16s} p {x1p(k)[0]:.5f} rank {rank:2d} threshold {th:.5f} {v}")
    print("  of the 31 of the 42 that stand alone, now fall:", fall42 or "none")
    k142 = "P:Gain over ipTM, main set minus familiar control"
    print(f"  N142 (main minus familiar, p {dict(fam)[k142]:.5f}): rank {h[k142][0]}, threshold {h[k142][1]:.5f}, {h[k142][2]}")
    called = sum(r["called detectable in the text"] == "yes" for r in mc) + sum(
        float(X1[(ITEMS[k][1], ITEMS[k][2])]["lo"]) > 0 for k in keys)
    print(f"  N140 would read: {len(fam)} / {called} called detectable / {sum(v[2] == 'stands' for v in h.values())} stand")
