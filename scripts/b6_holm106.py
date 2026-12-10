"""Holm at family-wise 0.05 after B6's test (rule: docs/discussion/log.md, "2026-12-06 12:42 +07", point 11). The two
differences of the test join the family of 104 that stands after B5's form (M29: every difference the paper prints).
Members and p-values of the 104 are read from holm104.txt as printed there; the two new p-values from b6_control.json.
Method M29, as scripts/b5_holm104.py. Pure Python.
Usage: python3 -I b6_holm106.py <holm104.txt> <b6_control.json>
"""
import json
import re
import sys

ALPHA = 0.05
ms = []
for ln in open(sys.argv[1]):
    m = re.match(r"\s*(\d+) ([A-E])\s+(\d\.\d{5})\s+(\d+)\s+(\d\.\d{5})\s+\S+\s+(yes|no)\s+(yes|NO)\s+(.*)$", ln)
    if m:
        ms.append({"blk": m.group(2), "p": float(m.group(3)), "draws": int(m.group(4)), "called": m.group(6) == "yes",
                   "holm104": m.group(7) == "yes", "key": m.group(8).strip()})
assert len(ms) == 104 and len({m["key"] for m in ms}) == 104, len(ms)
assert sum(m["called"] for m in ms) == 89 and sum(m["holm104"] for m in ms) == 69
b6 = json.load(open(sys.argv[2]))
assert b6["gate"] == "passed"
for s, key in (("D1_A_minus_O", "B6 newer A minus O"), ("D2_iptmA_minus_iptmO", "B6 newer ipTM+A minus ipTM+O")):
    r = b6["stats"][s]
    ms.append({"blk": "F", "p": r["p"], "draws": r["n_draws"], "called": r["lo"] > 0 or r["hi"] < 0, "holm104": None,
               "key": key})
order = sorted(range(len(ms)), key=lambda i: ms[i]["p"])   # stable: ties keep the order of holm104.txt, new ones last
stopped = False
for rank, i in enumerate(order, 1):
    th = ALPHA / (len(ms) - rank + 1)
    ok = (not stopped) and ms[i]["p"] <= th
    stopped = stopped or not ok
    ms[i].update(rank=rank, th=th, holm=ok)
print(f"family {len(ms)}; called detectable {sum(m['called'] for m in ms)}; stay detectable after Holm "
      f"{sum(m['holm'] for m in ms)}; called but not after Holm {sum(m['called'] and not m['holm'] for m in ms)}")
print(f"{'rank':>4} {'blk':3} {'p':>9} {'draws':>6} {'threshold':>9} {'p/th':>6} {'called':6} {'Holm':5}  member")
for m in sorted(ms, key=lambda x: x["rank"]):
    print(f"{m['rank']:4d} {m['blk']:3} {m['p']:9.5f} {m['draws']:6d} {m['th']:9.5f} {m['p'] / m['th']:6.2f} "
          f"{'yes' if m['called'] else 'no':6} {'yes' if m['holm'] else 'NO':5}  {m['key']}")
ch = [f"{m['key']} ({'yes' if m['holm104'] else 'NO'} -> {'yes' if m['holm'] else 'NO'}, p {m['p']:.5f}, "
      f"threshold {m['th']:.5f}, p/th {m['p'] / m['th']:.3f})" for m in ms
      if m["holm104"] is not None and m["holm"] != m["holm104"]]
print("\nverdicts of the 104 that change among the 106: " + ("; ".join(ch) or "none"))
print("the two new members: " + "; ".join(
    f"{m['key']} (p {m['p']:.5f}, rank {m['rank']}, threshold {m['th']:.5f}, called {'yes' if m['called'] else 'no'}, "
    f"stays {'yes' if m['holm'] else 'NO'})" for m in ms if m["holm104"] is None))
print("M29 recheck (10,000-draw p within a factor of 2 of its threshold): " +
      ("; ".join(f"{m['key']} (p {m['p']:.5f}, th {m['th']:.5f})" for m in ms
                 if m["draws"] == 10_000 and m["th"] / 2 <= m["p"] <= 2 * m["th"]) or "none"))
print("100,000-draw p within 5% of its threshold: " +
      ("; ".join(f"{m['key']} (p {m['p']:.5f}, th {m['th']:.5f}, p/th {m['p'] / m['th']:.3f})" for m in ms
                 if abs(m["p"] / m["th"] - 1) <= 0.05) or "none"))
