"""What the proposed M29 sentence does (user's third note, 5 Dec 2026, point 2; reason logged at 22:04 before this ran).

Proposed sentence: the family is every difference that the paper prints or cites, in the main text or in an appendix
table, with or without its interval. Computed here, nothing else:
  1. the 42 alone, plus the six differences that the 4 Dec paper prints in its appendix tables and that are not among
     the 42 (tab:variants: gain over consensus at DockQ 0.49 +0.036 [0.009, 0.070] and for homomers +0.030
     [0.010, 0.055]; tab:permodel: agreement minus consensus, Boltz-2 +0.075 [0.008, 0.154], Chai-1 +0.080
     [0.000, 0.170], Protenix-v1 +0.100 [0.020, 0.178], pooled +0.086 [0.040, 0.136]);
  2. list C under the interim rule (an appendix row counts when its counterpart on the 122 is among the 42): C plus
     X1-10 (newer homomeric and heteromeric gain; counterparts "Variant: homomers", "Variant: heteromers");
  3. list C under the proposed sentence: C plus X1-10, the six 4 Dec appendix differences (if the new appendix keeps
     those tables), and the appendix rows that the step 4 table names and that hold differences: the PISA-stable rule
     +8.6 (X1-14 rule), the largest crystal contact +0.161 (97.5% interval includes 0), the per-model X1-12b (3), and
     the five-model rows of X1-13 named in row 13 (pooled gain, 5 per-model gains, within minus between share).

No draws exist locally for the six 4 Dec appendix differences, for X2's +0.087 on 112 or for the follow-up's +0.393.
Each unknown p is shown at both ends: 0 (ahead of every p) and 0.049 (behind every p that matters; each of these
intervals excludes 0, so p < 0.05). Pure Python; reuses the member table of x1_holm_complete.py by import.
Usage: python3 -I x1_holm_m29_appendix.py <multiple-comparisons.csv> <x1_pvalues_10000.csv> <x1_pvalues_100000.csv>
"""
import importlib.util
import io
import os
import sys
from contextlib import redirect_stdout

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("hc", os.path.join(here, "x1_holm_complete.py"))
hc = importlib.util.module_from_spec(spec)
with redirect_stdout(io.StringIO()):  # the module prints its own report on import; not needed here
    spec.loader.exec_module(hc)

FIVE = "five/lines_five.json"
hc.X1ITEMS.update({
    "X1-10 homo": ("ep/endpoints_s1_homo_all.json", "E2/delta1_iptmA_minus_iptm"),
    "X1-10 hetero": ("ep/endpoints_s1_hetero_all.json", "E2/delta1_iptmA_minus_iptm"),
    "X1-13 pooled gain": (FIVE, "pooled/gain_over_iptm"),
    **{f"X1-13 {m}": (FIVE, f"gain_per_model/{m}/gain") for m in ("B2", "C1", "P1", "O3", "R3")},
    "X1-13 share": (FIVE, "seeds/same_wrong_answer/within - between"),
})
for k in ("X1-10 homo", "X1-10 hetero", "X1-13 pooled gain", "X1-13 share",
          *(f"X1-13 {m}" for m in ("B2", "C1", "P1", "O3", "R3"))):
    assert hc.X1ITEMS[k] in hc.X1, k

APP6 = ["App: gain over consensus, DockQ 0.49 +0.036", "App: gain over consensus, homomers +0.030",
        "App: agreement minus consensus, Boltz-2 +0.075", "App: agreement minus consensus, Chai-1 +0.080",
        "App: agreement minus consensus, Protenix-v1 +0.100", "App: agreement minus consensus, pooled +0.086"]
UNK2 = ["X2 +0.087 on 112 (replaces the 89-line)", "F7 PISA stable +0.393"]
LARGEST = "F7 largest contact +0.161 (97.5% interval includes 0)"
BEHIND = 0.049

base = [b for b in hc.base]
alone = hc.holm(base)
assert sum(v[2] for v in alone.values()) == 31
C_x1, C_oth = hc.SCEN["C. B + newer seed 2 (gain, rule) + p-0 lines X1-5, X1-5 hetero, X1-12 (recommended)"]


def build(with_repl, x1keys, others, app, p_app, p_unk2):
    fam = [b for b in base if not (with_repl and b[0] == hc.REPL)]
    fam += [(k, hc.x1(k)[0], hc.x1(k)[1] > 0) for k in x1keys]
    for o in others:
        p, called, bound = hc.OTHER[o]
        fam.append((o, bound if bound is not None else p_unk2, called))
    fam += [(a, p_app, True) for a in app]
    return fam


def show(name, with_repl, x1keys, others, app):
    print(f"\n== {name}")
    ends = [(0.0, 0.0), (BEHIND, 0.0), (0.0, BEHIND), (BEHIND, BEHIND)] if others else [(0.0, None), (BEHIND, None)]
    for p_app, p_unk2 in ends:
        if not app and p_app:
            continue
        fam = build(with_repl, x1keys, others, app, p_app, p_unk2)
        h = hc.holm(fam)
        fall42 = [k[2:] for k, *_ in base if k in h and alone[k][2] and not h[k][2]]
        newfall = [k for k, *_ in fam if not k.startswith("P:") and not h[k][2]]
        called = sum(c for *_, c in fam)
        stand = sum(v[2] for v in h.values())
        calledfall = sum(c and not h[k][2] for k, _, c in fam)
        lab = f"six appendix p = {p_app}" if app else "no appendix six"
        lab += f"; +0.087 and +0.393 p = {p_unk2}" if others else ""
        print(f"  [{lab}] family {len(fam)}; N140 {len(fam)} / {called} / {stand}; N141 {calledfall}")
        print(f"    of the 31 now fall ({len(fall42)}): {fall42 or 'none'}")
        print(f"    new differences that fall ({len(newfall)}): {newfall}")


print("Added X1 members, p and lower end:")
for k in ("X1-10 homo", "X1-10 hetero", "X1-13 pooled gain", "X1-13 share",
          *(f"X1-13 {m}" for m in ("B2", "C1", "P1", "O3", "R3")), "X1-14 rule", "X1-12b B2", "X1-12b C1",
          "X1-12b P1"):
    p, lo = hc.x1(k)
    print(f"  {k:18s} p {p:.5f} lo {lo:+.4f}")

show("1. the 42 + the six 4 Dec appendix differences outside them (family 48)", False, [], [], APP6)
show("2. list C under the interim rule: C + X1-10 (2)", True, C_x1 + ["X1-10 homo", "X1-10 hetero"], C_oth, [])
EXTRA = ["X1-10 homo", "X1-10 hetero", "X1-14 rule", "X1-12b B2", "X1-12b C1", "X1-12b P1", "X1-13 pooled gain",
         *(f"X1-13 {m}" for m in ("B2", "C1", "P1", "O3", "R3")), "X1-13 share"]
show("3a. list C under the proposed sentence, without the six 4 Dec appendix differences", True, C_x1 + EXTRA,
     C_oth + [LARGEST], [])
show("3b. list C under the proposed sentence, with the six 4 Dec appendix differences", True, C_x1 + EXTRA,
     C_oth + [LARGEST], APP6)
