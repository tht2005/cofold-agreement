"""Holm at family-wise 0.05 over 107: the 106 of holm106.txt (members and p-values as printed there) and the new line
(RULE_without_boltz2_newer.md). Method as the release's b6_holm106.py. Pure Python.
Usage: python3 -I holm107.py <holm106.txt> <without_b2_newer.json>
"""
import json
import re
import sys

ALPHA = 0.05
ms = []
for ln in open(sys.argv[1]):
    m = re.match(r"\s*(\d+) ([A-F])\s+(\d\.\d{5})\s+(\d+)\s+(\d\.\d{5})\s+\S+\s+(yes|no)\s+(yes|NO)\s+(.*)$", ln)
    if m:
        ms.append({"blk": m.group(2), "p": float(m.group(3)), "draws": int(m.group(4)), "called": m.group(6) == "yes",
                   "old": m.group(7) == "yes", "key": m.group(8).strip()})
assert len(ms) == 106 and len({m["key"] for m in ms}) == 106, len(ms)
assert sum(m["called"] for m in ms) == 91 and sum(m["old"] for m in ms) == 69
new = json.load(open(sys.argv[2]))
assert new["gate"] == "passed"
r = new["draws"]
ms.append({"blk": "G", "p": r["p"], "draws": r["n_draws"], "called": r["lo"] > 0 or r["hi"] < 0, "old": None,
           "key": "newer gain without Boltz-2 (Chai-1 and Protenix-v1 pooled)"})
order = sorted(range(len(ms)), key=lambda i: ms[i]["p"])   # stable: ties keep the order of holm106.txt, the new one last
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
ch = [f"{m['key']} ({'yes' if m['old'] else 'NO'} -> {'yes' if m['holm'] else 'NO'})" for m in ms
      if m["old"] is not None and m["holm"] != m["old"]]
print("\nverdicts of the 106 that change among the 107: " + ("; ".join(ch) or "none"))
n = ms[-1]
print(f"the new member: p {n['p']:.5f}, rank {n['rank']}, threshold {n['th']:.5f}, called "
      f"{'yes' if n['called'] else 'no'}, stays {'yes' if n['holm'] else 'NO'}")
print("10,000-draw p within a factor of 2 of its threshold: " +
      ("; ".join(f"{m['key']} (p {m['p']:.5f}, th {m['th']:.5f})" for m in ms
                 if m["draws"] == 10_000 and m["th"] / 2 <= m["p"] <= 2 * m["th"]) or "none"))
print("100,000-draw p within 5% of its threshold: " +
      ("; ".join(f"{m['key']} (p {m['p']:.5f}, th {m['th']:.5f}, p/th {m['p'] / m['th']:.3f})" for m in ms
                 if m["draws"] > 10_000 and abs(m["p"] / m["th"] - 1) <= 0.05) or "none"))
