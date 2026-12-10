"""The gain without Boltz-2 on the 434 newer interfaces. Rule: RULE_without_boltz2_newer.md (written first).
Block (b) of the release's s2_weakpoints.py, unchanged, on the newer table; gate on the 122 first.
Usage: python3 -I without_b2_newer.py <release scripts dir> <main per-target csv> <per-model-gain.json>
                                      <newer per_target_s1_all_all.csv> <newer endpoints json> <out json> [n_boot]
"""
import json
import sys

import numpy as np
from scipy.stats import rankdata

rel, core_csv, stored_json, newer_csv, ep_json, out = sys.argv[1:7]
NB = int(sys.argv[7]) if len(sys.argv) > 7 else 10_000
sys.path.insert(0, rel)
import s2_extra_checks as X  # noqa: E402

SEED = 20261023
TOL = 1e-9


def block_b(T, n_boot, keep_draws=False):
    """s2_weakpoints.py, block (b): pooled without Boltz-2, ranks recomputed on the Chai-1 + Protenix-v1 top-1s."""
    P, groups, y, S = X.pooled(T)
    keep = np.array([m != "B2" for _, m in P])
    idx = np.where(keep)[0]
    pos = {j: i for i, j in enumerate(idx)}
    g2 = {e: np.array([pos[j] for j in ix if j in pos]) for e, ix in groups.items()}
    y2 = y[idx]
    S2 = {s: S[s][idx] for s in ("iptm", "A")}
    pr = {s: rankdata(v) / len(v) for s, v in S2.items()}
    S2["iptm+A"] = (pr["iptm"] + pr["A"]) / 2
    fn = lambda ix: X.auroc(y2[ix], S2["iptm+A"][ix]) - X.auroc(y2[ix], S2["iptm"][ix])
    res = {"n_pairs": int(len(idx)), "n_fail": int((1 - y2).sum()), "n_entries": len(g2),
           "auroc": {s: float(X.auroc(y2, v)) for s, v in S2.items()}}
    if n_boot == X.N_BOOT:
        res["delta1"] = X.ci(fn, g2, np.random.default_rng(SEED))
    if keep_draws:   # the draws of X.ci, kept for the p-value
        keys = list(g2)
        rng = np.random.default_rng(SEED)
        vals = np.empty(n_boot)
        for b in range(n_boot):
            pick = rng.integers(0, len(keys), len(keys))
            vals[b] = fn(np.concatenate([g2[keys[j]] for j in pick]))
        d = vals[~np.isnan(vals)]
        lo, hi = np.nanpercentile(vals, [2.5, 97.5])
        le, ge = float(np.mean(d <= 0)), float(np.mean(d >= 0))
        res["draws"] = {"est": float(fn(np.concatenate([g2[k] for k in keys]))), "lo": float(lo), "hi": float(hi),
                        "n_draws": int(d.size), "le0": int((d <= 0).sum()), "ge0": int((d >= 0).sum()),
                        "p": min(1.0, 2 * min(le, ge))}
    return res, (P, groups, y, S)


gate = []
core = X.load(core_csv)
got, _ = block_b(core, X.N_BOOT)
want = json.load(open(stored_json))["w1"]["pooled_without_B2"]
for k in ("n_pairs", "n_fail"):
    if got[k] != want[k]:
        gate.append(f"122 {k}: {got[k]} against stored {want[k]}")
for k in ("est", "lo", "hi"):
    if not abs(got["delta1"][k] - want["delta1"][k]) <= TOL:
        gate.append(f"122 delta1.{k}: {got['delta1'][k]} against stored {want['delta1'][k]}")
T = X.load(newer_csv)
res, (P, groups, y, S) = block_b(T, NB, keep_draws=True)
e2 = json.load(open(ep_json))["E2"]
if (len(T), len(groups), len(P)) != (434, 406, 1302):
    gate.append(f"newer sizes {len(T)}, {len(groups)}, {len(P)}")
g3 = X.auroc(y, S["iptm+A"]) - X.auroc(y, S["iptm"])
if not abs(float(g3) - float(e2["delta1_iptmA_minus_iptm"]["est"])) <= TOL:
    gate.append(f"newer pooled gain {g3} against stored {e2['delta1_iptmA_minus_iptm']['est']}")
if NB == X.N_BOOT:
    for k in ("est", "lo", "hi"):
        if res["draws"][k] != res["delta1"][k]:
            gate.append(f"kept draws differ from the release's ci at {k}")
if gate:
    print("GATE FAILED; nothing is printed:", gate)
    sys.exit(3)
print("GATE passed: the 122's stored block reproduced (1e-9); the newer table's sizes and pooled gain equal the stored "
      "endpoints (1e-9)" + ("; kept draws equal the release's ci" if NB == X.N_BOOT else ""))
r = res["draws"]
res["verdict"] = "above 0" if r["lo"] > 0 else ("below 0" if r["hi"] < 0 else "includes 0")
res.update(rule="RULE_without_boltz2_newer.md", set="434 newer interfaces, seed 1, Chai-1 and Protenix-v1 top-1s",
           seed=SEED, n_boot=NB, gate="passed")
json.dump(res, open(out, "w"), indent=1, default=float)
print(f"{res['n_pairs']} predictions, {res['n_fail']} failures, {res['n_entries']} entries; {NB} draws, seed {SEED}")
print("AUROC " + json.dumps({k: round(v, 4) for k, v in res["auroc"].items()}))
print(f"gain {r['est']:+.4f} [{r['lo']:+.4f}, {r['hi']:+.4f}]  p={r['p']:.5f} (le0 {r['le0']}, ge0 {r['ge0']} of "
      f"{r['n_draws']})  {res['verdict']}")
