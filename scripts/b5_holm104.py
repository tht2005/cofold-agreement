"""Holm at family-wise 0.05 after B5's form was chosen (user, 2026-12-06 11:21: Table 1 with three thresholds plus the
same-interface notes sentence, paid by items 2, 3 and 4 of the leave order). The family is every difference the paper
prints (M29), so the five differences that leave the paper leave the family: the per-model cells of one other model
against the model's own second run (X1-12b B2, C1, P1), the largest-crystal-contact difference (+0.161) and the gain
on the 52 interfaces rerun with ligands (R17, +0.078). Members and p-values are read from holm109.txt as printed
there. Method M29, as scripts/b5_holm109.py. Pure Python.
Usage: python3 -I b5_holm104.py <holm109.txt>
"""
import re
import sys

ALPHA = 0.05
LEAVE = ["X1-12b B2", "X1-12b C1", "X1-12b P1", "R17",
         "follow-up largest crystal contact +0.161 (97.5% interval includes 0)"]
ms = []
for ln in open(sys.argv[1]):
    m = re.match(r"\s*(\d+) ([A-E])\s+(\d\.\d{5})\s+(\d+)\s+(\d\.\d{5})\s+\S+\s+(yes|no)\s+(yes|NO)\s+(.*)$", ln)
    if m:
        ms.append({"blk": m.group(2), "p": float(m.group(3)), "draws": int(m.group(4)), "called": m.group(6) == "yes",
                   "holm109": m.group(7) == "yes", "key": m.group(8).strip()})
assert len(ms) == 109 and len({m["key"] for m in ms}) == 109, len(ms)
assert sum(m["called"] for m in ms) == 93 and sum(m["holm109"] for m in ms) == 71
gone = [m for m in ms if m["key"] in LEAVE]
assert len(gone) == len(LEAVE) == 5, [m["key"] for m in gone]
ms = [m for m in ms if m["key"] not in LEAVE]
order = sorted(range(len(ms)), key=lambda i: ms[i]["p"])   # stable: ties keep the order of holm109.txt
stopped = False
for rank, i in enumerate(order, 1):
    th = ALPHA / (len(ms) - rank + 1)
    ok = (not stopped) and ms[i]["p"] <= th
    stopped = stopped or not ok
    ms[i].update(rank=rank, th=th, holm=ok)
print("left the family: " + "; ".join(f"{m['key']} (p {m['p']:.5f}, called {'yes' if m['called'] else 'no'}, "
                                      f"stayed {'yes' if m['holm109'] else 'no'})" for m in gone))
print(f"family {len(ms)}; called detectable {sum(m['called'] for m in ms)}; stay detectable after Holm "
      f"{sum(m['holm'] for m in ms)}; called but not after Holm {sum(m['called'] and not m['holm'] for m in ms)}")
print(f"{'rank':>4} {'blk':3} {'p':>9} {'draws':>6} {'threshold':>9} {'p/th':>6} {'called':6} {'Holm':5}  member")
for m in sorted(ms, key=lambda x: x["rank"]):
    print(f"{m['rank']:4d} {m['blk']:3} {m['p']:9.5f} {m['draws']:6d} {m['th']:9.5f} {m['p'] / m['th']:6.2f} "
          f"{'yes' if m['called'] else 'no':6} {'yes' if m['holm'] else 'NO':5}  {m['key']}")
ch = [f"{m['key']} ({'NO' if not m['holm109'] else 'yes'} -> {'yes' if m['holm'] else 'NO'}, p {m['p']:.5f}, "
      f"threshold {m['th']:.5f})" for m in ms if m["holm"] != m["holm109"]]
print("\nverdicts of the remaining 104 that change against the 109: " + ("; ".join(ch) or "none"))
print("M29 recheck (10,000-draw p within a factor of 2 of its threshold): " +
      ("; ".join(f"{m['key']} (p {m['p']:.5f}, th {m['th']:.5f})" for m in ms
                 if m["draws"] == 10_000 and m["th"] / 2 <= m["p"] <= 2 * m["th"]) or "none"))
print("100,000-draw p within 5% of its threshold: " +
      ("; ".join(f"{m['key']} (p {m['p']:.5f}, th {m['th']:.5f}, p/th {m['p'] / m['th']:.3f})" for m in ms
                 if abs(m["p"] / m["th"] - 1) <= 0.05) or "none"))
