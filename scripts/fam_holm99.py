"""Holm at family-wise 0.05 over the 99 members of the frozen family list (docs/argument_page/family_list_2026-12-05.md,
sha256 9ffe1bce; part 2, blocks A to D), with M29's recheck list (log 2026-12-05 23:46, "After the gate").

p-values: the 42's multiple-comparisons.csv (38 stay; R05, R06, R16, R28 leave), with its 100,000-draw values; X1's
x1_pvalues_10000.csv with the four logged 100,000-draw values (log 20:41) and line (h) from extra_h_p.json (p 0.008);
the family job's family_new_pvalues_10000.csv (15 members, gated). +0.0027 and +0.161 have no p (97.5% intervals that
include 0): they enter at the bound 0.025. "Called detectable" = the interval excludes 0 (the 42: its own column).
Pure Python.
Usage: python3 -I fam_holm99.py <multiple-comparisons.csv> <x1_pvalues_10000.csv> <x1_pvalues_100000.csv>
                                <family_new_pvalues_10000.csv> [<pass-2 table: key,est,p,draws,source>]
The pass-2 table (M29's recheck, 100,000 draws) replaces the p of the member with that key; its est must equal the
member's (for the 42, whose estimates are rounded in multiple-comparisons.csv, within half a unit of the
last printed decimal, in the table's unit; 1e-12 otherwise).
"""
import csv
import sys

ALPHA = 0.05
mc_path, p10, p100, pnew = sys.argv[1:5]
ppass2 = sys.argv[5] if len(sys.argv) > 5 else None

# ---- A: the 42 less four (rows in file order: R01-R31, I01-I03, I04-I07, I08-I11)
mc = list(csv.DictReader(open(mc_path)))
assert len(mc) == 42
IDS = [f"R{i:02d}" for i in range(1, 32)] + [f"I{i:02d}" for i in range(1, 12)]
LEAVE = {"R05", "R06", "R16", "R28"}
members = []  # (block, key, label, est, lo, hi, p, draws, called)
for i, r in zip(IDS, mc):
    if i in LEAVE:
        continue
    members.append(("A", i, r["difference"], float(r["estimate"]), float(r["low"]), float(r["high"]),
                    float(r["two-sided p"]), int(r["bootstrap draws"]), r["called detectable in the text"] == "yes"))
assert len(members) == 38

# ---- X1 rows
X1 = {(r["file"], r["path"]): r for r in csv.DictReader(open(p10))}
REC100 = {("ep/lines_s1_all_simhi.json", "flags/signals/iptm/rule_minus_signal_recall"),
          ("ep/lines_s1_all_all.json", "gain_per_model/C1/gain"),
          ("extra_e2.json", "P1/one_other_model_minus_second_seed"),
          ("ep/lines_s1_all_stable.json", "flags/signals/iptm/rule_minus_signal_recall")}
DRAWS = {k: 10_000 for k in X1}
got = set()
for r in csv.DictReader(open(p100)):
    f = r["file"]
    if f.startswith("lines_") and f.endswith("_n100000.json"):
        f = "ep/" + f.replace("_n100000", "")
    if (f, r["path"]) in REC100:
        assert abs(float(r["est"]) - float(X1[(f, r["path"])]["est"])) < 1e-12
        X1[(f, r["path"])] = dict(r, file=f)
        DRAWS[(f, r["path"])] = 100_000
        got.add((f, r["path"]))
assert got == REC100
X1[("extra_h_p.json", "similarity_gain_below_minus_above")]["p"] = "0.008"  # extra_h_p.json, 10,000 draws

EA, EH, EO = "ep/endpoints_s1_all_all.json", "ep/endpoints_s1_hetero_all.json", "ep/endpoints_s1_homo_all.json"
LA = "ep/lines_s1_all_all.json"
PAIRS = ("B2-C1", "B2-P1", "C1-P1")
FIVE = "five/lines_five.json"
X1C = {  # block C, cited by a sentence of Results (29 from X1; 4 new lines below)
    **{f"X1-3 {q}": (EA, f"E1/{q}/joint_minus_product") for q in PAIRS},
    **{f"X1-4 {q}": (EH, f"E1/{q}/joint_minus_product") for q in PAIRS},
    "X1-5": ("extra.json", "seeds/s1_all_all/W_minus_B"),
    "X1-6": ("extra.json", "seeds/s1_all_all/same_wrong_answer/within - between"),
    "X1-7 ipTM": (LA, "flags/signals/iptm/rule_minus_signal_recall"),
    "X1-7 r": (LA, "flags/signals/r/rule_minus_signal_recall"),
    "X1-8": (EA, "E2/delta1_iptmA_minus_iptm"),
    **{f"X1-9 {m}": (LA, f"gain_per_model/{m}/gain") for m in ("B2", "C1", "P1")},
    "X1-10 homomers": (EO, "E2/delta1_iptmA_minus_iptm"),
    "X1-10 heteromers": (EH, "E2/delta1_iptmA_minus_iptm"),
    "X1-11 gain": ("ep/endpoints_s2_all_all.json", "E2/delta1_iptmA_minus_iptm"),
    "X1-11 rule": ("ep/lines_s2_all_all.json", "flags/signals/iptm/rule_minus_signal_recall"),
    "X1-12": ("extra.json", "equal_cost/pooled/other_minus_second_seed"),
    "X1-12b": ("extra_e2.json", "pooled/one_other_model_minus_second_seed"),
    **{f"X1-14 {q}": ("ep/endpoints_s1_all_stable.json", f"E1/{q}/joint_minus_product") for q in PAIRS},
    "X1-14 share": ("extra.json", "seeds/s1_all_stable/same_wrong_answer/within - between"),
    "X1-14 gain": ("ep/endpoints_s1_all_stable.json", "E2/delta1_iptmA_minus_iptm"),
    "X1-15 below gain": ("ep/endpoints_s1_all_simlo.json", "E2/delta1_iptmA_minus_iptm"),
    "X1-15 at/above gain": ("ep/endpoints_s1_all_simhi.json", "E2/delta1_iptmA_minus_iptm"),
    "X1-15 at/above rule": ("ep/lines_s1_all_simhi.json", "flags/signals/iptm/rule_minus_signal_recall"),
    "X1-15 (h)": ("extra_h_p.json", "similarity_gain_below_minus_above"),
}
X1D = {  # block D, appendix cells no sentence cites (15 from X1; +0.161 below)
    "X1-14 rule": ("ep/lines_s1_all_stable.json", "flags/signals/iptm/rule_minus_signal_recall"),
    "X1-7 homomers rule": ("ep/lines_s1_homo_all.json", "flags/signals/iptm/rule_minus_signal_recall"),
    "X1-7 heteromers rule": ("ep/lines_s1_hetero_all.json", "flags/signals/iptm/rule_minus_signal_recall"),
    "X1-15 below rule": ("ep/lines_s1_all_simlo.json", "flags/signals/iptm/rule_minus_signal_recall"),
    "X1-13 pooled gain": (FIVE, "pooled/gain_over_iptm"),
    "X1-13 rule": (FIVE, "flags/signals/iptm/rule_minus_signal_recall"),
    "X1-13 share": (FIVE, "seeds/same_wrong_answer/within - between"),
    **{f"X1-13 {m} gain": (FIVE, f"gain_per_model/{m}/gain") for m in ("B2", "C1", "P1", "O3", "R3")},
    **{f"X1-12b {m}": ("extra_e2.json", f"{m}/one_other_model_minus_second_seed") for m in ("B2", "C1", "P1")},
}
assert len(X1C) == 29 and len(X1D) == 15


def x1member(block, key, fp):
    r = X1[fp]
    lo, hi = float(r["lo"]), float(r["hi"])
    return (block, key, f"{fp[0]} {fp[1]}", float(r["est"]), lo, hi, float(r["p"]), DRAWS[fp], lo > 0 or hi < 0)


# ---- the family job's 15 members (B 11: 8 on the 122 and the 72, X2 two, follow-up one; C 4: the new newer lines)
NEW = [r for r in csv.DictReader(open(pnew)) if not r["member"].startswith("cross-check only")]
assert len(NEW) == 15, len(NEW)
for r in NEW:
    block = "C" if r["member"].startswith("newer agreement minus ipTM") else "B"
    lo, hi = float(r["lo"]), float(r["hi"])
    members.append((block, "job: " + r["member"], r["source"], float(r["est"]), lo, hi, float(r["p"]), 10_000,
                    lo > 0 or hi < 0))
members += [x1member("C", k, v) for k, v in X1C.items()]
members += [x1member("D", k, v) for k, v in X1D.items()]
BOUND = {"follow-up crystal contact +0.0027 (97.5% interval includes 0)": "B",
         "follow-up largest crystal contact +0.161 (97.5% interval includes 0)": "D"}
for k, b in BOUND.items():
    members.append((b, k, "no p: placed at its bound", None, None, None, 0.025, 0, False))

if ppass2:  # M29's recheck: the 100,000-draw p replaces the 10,000-draw one
    idx = {m[1]: i for i, m in enumerate(members)}
    for r in csv.DictReader(open(ppass2)):
        i = idx[r["key"]]
        m = members[i]
        assert m[7] == 10_000, (r["key"], m[7])
        tol = 1e-12
        if m[0] == "A":  # the 42's estimates are rounded: half a unit of the last decimal printed
            e = mc[IDS.index(r["key"])]["estimate"]
            tol = 0.5 * 10 ** -(len(e.split(".")[1]) if "." in e else 0) + 1e-12
        assert abs(float(r["est"]) - m[3]) <= tol, (r["key"], r["est"], m[3])
        members[i] = m[:6] + (float(r["p"]), int(r["draws"])) + m[8:]
        print(f"pass 2: {r['key']}: p {m[6]} ({m[7]} draws) -> {float(r['p'])} ({r['draws']} draws; {r['source']})")
count = {b: sum(m[0] == b for m in members) for b in "ABCD"}
assert count == {"A": 38, "B": 12, "C": 33, "D": 16}, count
assert len({m[1] for m in members}) == 99


def holm(ms):
    order = sorted(range(len(ms)), key=lambda i: ms[i][6])
    m, out, stopped = len(ms), {}, False
    for rank, i in enumerate(order, 1):
        p = ms[i][6]
        th = ALPHA / (m - rank + 1)
        ok = (not stopped) and p <= th
        stopped = stopped or not ok
        out[ms[i][1]] = (rank, th, ok)
    return out


h = holm(members)
called = sum(m[8] for m in members)
stand = sum(v[2] for v in h.values())
print(f"family {len(members)} (A {count['A']}, B {count['B']}, C {count['C']}, D {count['D']}); called detectable "
      f"{called}; stay detectable after Holm {stand}; called but not after Holm {sum(m[8] and not h[m[1]][2] for m in members)}")
print(f"{'rank':>4} {'blk':3} {'p':>9} {'draws':>6} {'threshold':>9} {'p/th':>6} {'called':6} {'Holm':5}  member")
for mm in sorted(members, key=lambda x: h[x[1]][0]):
    rank, th, ok = h[mm[1]]
    print(f"{rank:4d} {mm[0]:3} {mm[6]:9.5f} {mm[7]:6d} {th:9.5f} {mm[6] / th:6.2f} {'yes' if mm[8] else 'no':6} "
          f"{'yes' if ok else 'NO':5}  {mm[1]}" + (f"  [{mm[3]:+.4g}; {mm[4]:+.4g}, {mm[5]:+.4g}]" if mm[3] is not None else ""))
print("\ncalled detectable, not after Holm: " + "; ".join(m[1] for m in members if m[8] and not h[m[1]][2]))
print("not called detectable, detectable after Holm: " + ("; ".join(m[1] for m in members if not m[8] and h[m[1]][2])
                                                          or "none"))
print("M29 recheck (10,000-draw p within a factor of 2 of its threshold): " +
      ("; ".join(f"{m[1]} (p {m[6]:.5f}, th {h[m[1]][1]:.5f})" for m in members
                 if m[7] == 10_000 and h[m[1]][1] / 2 <= m[6] <= 2 * h[m[1]][1]) or "none"))
print("bound members within a factor of 2 (no draws to recheck): " +
      ("; ".join(m[1] for m in members if m[7] == 0 and h[m[1]][1] / 2 <= m[6] <= 2 * h[m[1]][1]) or "none"))
r30 = next(m for m in members if m[1] == "R30")
print(f"N142 (R30, main minus familiar): p {r30[6]} threshold {h['R30'][1]:.5f} stays {h['R30'][2]}")
