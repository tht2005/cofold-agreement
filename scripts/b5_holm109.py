"""Holm at family-wise 0.05 after B5's test: the 99 members of holm99_final.txt (their p-values as printed there, which
are exact to the draws: 4 decimals at 10,000 draws, 5 at 100,000) plus the 10 new differences of b5_shares.json
(every cell but the two printed ones, which are members already). Rule: docs/discussion/log.md, 2026-12-06 10:47,
point 13; method M29, as scripts/fam_holm99.py. Pure Python.
Usage: python3 -I b5_holm109.py <holm99_final.txt> <b5_shares.json>
"""
import json
import re
import sys

ALPHA = 0.05
old = []
for ln in open(sys.argv[1]):
    m = re.match(r"\s*(\d+) ([ABCD])\s+(\d\.\d{5})\s+(\d+)\s+(\d\.\d{5})\s+\S+\s+(yes|no)\s+(yes|NO)\s+(.*)$", ln)
    if m:
        key = re.sub(r"\s+\[[^\]]*\]$", "", m.group(8)).strip()
        old.append({"blk": m.group(2), "p": float(m.group(3)), "draws": int(m.group(4)), "called": m.group(6) == "yes",
                    "holm99": m.group(7) == "yes", "key": key})
assert len(old) == 99 and len({o["key"] for o in old}) == 99, len(old)
assert sum(o["called"] for o in old) == 83 and sum(o["holm99"] for o in old) == 61
cells = json.load(open(sys.argv[2]))["cells"]
new = []
for k, c in cells.items():
    if k in ("main|all|0.23", "newer|all|0.23"):
        continue
    d = c["within - between"]
    new.append({"blk": "E", "p": d["p"], "draws": d["n_draws"], "called": d["lo"] > 0 or d["hi"] < 0, "holm99": None,
                "key": "B5 " + k})
assert len(new) == 10
ms = old + new
order = sorted(range(len(ms)), key=lambda i: ms[i]["p"])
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
ch = [m["key"] for m in old if m["holm"] != m["holm99"]]
print("\nverdicts of the 99 that change: " + ("; ".join(ch) or "none"))
print("new members that do not stay detectable: " + ("; ".join(m["key"] for m in new if not m["holm"]) or "none"))
print("M29 recheck (10,000-draw p within a factor of 2 of its threshold): " +
      ("; ".join(f"{m['key']} (p {m['p']:.5f}, th {m['th']:.5f})" for m in ms
                 if m["draws"] == 10_000 and m["th"] / 2 <= m["p"] <= 2 * m["th"]) or "none"))
