"""Two-sided bootstrap p-values for every X1 difference (the user's note of 2026-12-05, point 1).

X1 kept no bootstrap draws. This script reruns X1's own jobs (x1_lines.py e314cfc9, x1_e2.py f7be8c8b, the release's
s2_endpoints / s2_extra_checks / s2_flags_seeds / s2_same_way, all unchanged on disk) into a NEW folder, with the
release's bootstrap helpers replaced in memory by copies that do the same draws in the same order and also return

    p = min(1, 2 x min(share of draws at or below 0, share at or above 0))

over the draws where the statistic is defined: the paper's definition (fact line M29). The copies:
  ci_p          = s2_extra_checks.ci and s2_endpoints.ci (identical code), plus p; installed as X.ci, E.ci, F.ci
  boot_rates_p  = s2_same_way.boot_rates, plus p for each difference
  sim_h         = the (h) loop of x1_lines.job_extra (below minus above similarity 0.5), plus p

Gate: with 10,000 draws, every est/lo/hi of every X1 output JSON must equal the stored X1 value exactly, and every
per-target table must be byte-equal; otherwise the p-values are not used. With another draw count (argument 7) the
jobs repeat with that count, for p-values close to a Holm threshold (M29: recomputed with 100,000 draws).

Usage (on a Linux server, CPU-only Python environment): python -I x1_pvals.py <rel_dir> <x1_out> <x1_scripts_dir> <new_out> <job> [n_boot]
  job: setup | ep:<seed>:<kind>:<set> | five | extra | e2 | gate | collect
       lines:<seed>:<kind>:<set>  only the part of job_ep after s2_endpoints.main (flags and per-model gain), from
                                  the per-target table of the first (10,000-draw) pass, linked as <new_out>/ep
  For n_boot other than 10,000, x1_e2.py's own check (X.N_BOOT == 10,000) is met by leaving X.N_BOOT at 10,000;
  ci_p draws n_boot regardless (version of 5 Dec 20:41, for the 100,000-draw recompute of M29).
"""
import csv
import hashlib
import json
import os
import runpy
import sys

import numpy as np
from scipy.stats import rankdata

rel, x1, x1dir, out, job = sys.argv[1:6]
NB = int(sys.argv[6]) if len(sys.argv) > 6 else 10_000
sys.path.insert(0, rel)
sys.path.insert(0, x1dir)
import s2_endpoints as E  # noqa: E402
import s2_extra_checks as X  # noqa: E402
import s2_flags_seeds as F  # noqa: E402
import s2_same_way as SW  # noqa: E402
import x1_lines as L  # noqa: E402

M3 = L.M3


def pinfo(v):
    v = np.asarray(v, float)
    w = v[~np.isnan(v)]
    le, ge = float((w <= 0).mean()), float((w >= 0).mean())
    return {"p": min(1.0, 2 * min(le, ge)), "share_le0": le, "share_ge0": ge, "n_draws": int(len(v)),
            "n_defined": int(len(w))}


def ci_p(stat_fn, groups, rng, n_boot=None):
    n_boot = NB if n_boot is None else n_boot
    keys = list(groups)
    point = stat_fn(np.concatenate([groups[k] for k in keys]))
    vals = []
    for _ in range(n_boot):
        pick = rng.integers(0, len(keys), len(keys))
        vals.append(stat_fn(np.concatenate([groups[keys[j]] for j in pick])))
    vals = np.asarray(vals, float)
    lo, hi = np.nanpercentile(vals, [2.5, 97.5])
    return {"est": float(point), "lo": float(lo), "hi": float(hi), **pinfo(vals)}


def boot_rates_p(rowsets, diffs, rng):
    entries = sorted({e for rs in rowsets.values() for e, _ in rs})
    ix = {e: j for j, e in enumerate(entries)}
    S, N = {}, {}
    for name, rs in rowsets.items():
        S[name], N[name] = np.zeros(len(entries)), np.zeros(len(entries))
        for e, a in rs:
            S[name][ix[e]] += a
            N[name][ix[e]] += 1
    W = rng.multinomial(len(entries), np.full(len(entries), 1 / len(entries)), size=NB)
    draws = {name: (W @ S[name]) / np.maximum(W @ N[name], 1e-12) for name in rowsets}
    res = {}
    for name in rowsets:
        lo, hi = np.percentile(draws[name], [2.5, 97.5])
        res[name] = {"k": int(S[name].sum()), "n": int(N[name].sum()), "est": float(S[name].sum() / N[name].sum()),
                     "lo": float(lo), "hi": float(hi)}
    for a, b in diffs:
        d = draws[a] - draws[b]
        lo, hi = np.percentile(d, [2.5, 97.5])
        res[f"{a} - {b}"] = {"est": res[a]["est"] - res[b]["est"], "lo": float(lo), "hi": float(hi), **pinfo(d)}
    return res


X.ci = E.ci = F.ci = ci_p
SW.boot_rates = boot_rates_p
X.N_BOOT = NB if job != "e2" else 10_000


def sim_h():
    """x1_lines.job_extra, part (h), copied; plus p."""
    d = f"{out}/ep"
    H = {s: L.load_T(X, f"{d}/per_target_s1_all_{s}.csv") for s in ("simhi", "simlo")}
    sig = {}
    for s, Ts in H.items():
        PP = [(k, m) for k in range(len(Ts)) for m in M3]
        yy = np.array([Ts[k][f"y_{m}"] for k, m in PP])
        ip = np.array([Ts[k][f"iptm_{m}"] for k, m in PP], float)
        A = np.array([Ts[k][f"A_{m}"] for k, m in PP], float)
        comb = (rankdata(ip) / len(ip) + rankdata(A) / len(A)) / 2
        ent = np.array([Ts[k]["entry"] for k, m in PP])
        sig[s] = (yy, ip, comb, ent)
    allent = sorted(set(sig["simhi"][3]) | set(sig["simlo"][3]))
    idx = {s: {en: np.where(sig[s][3] == en)[0] for en in allent} for s in sig}

    def gain(s, pick):
        yy, ip, comb, _ = sig[s]
        ix = np.concatenate([idx[s][allent[j]] for j in pick])
        return X.auroc(yy[ix], comb[ix]) - X.auroc(yy[ix], ip[ix])
    full = np.arange(len(allent))
    pt = gain("simlo", full) - gain("simhi", full)
    rng = np.random.default_rng(20261020)
    vals = []
    for _ in range(NB):
        pick = rng.integers(0, len(allent), len(allent))
        vals.append(gain("simlo", pick) - gain("simhi", pick))
    vals = np.asarray(vals, float)
    lo, hi = np.nanpercentile(vals, [2.5, 97.5])
    return {"est": float(pt), "lo": float(lo), "hi": float(hi), "entries": len(allent), **pinfo(vals)}


LINKS = ["rel", "targets_all.csv", "targets_stable.csv", "targets_simhi.csv", "targets_simlo.csv",
         "novelty_placeholder.csv", "agree5.json", "tops.json", "predictions5.csv", "dockq_nat5.csv"]
DIFF_KEYS = {"joint_minus_product", "delta1_iptmA_minus_iptm", "gain", "gain_over_iptm", "W_minus_B",
             "within - between", "other_minus_second_seed", "one_other_model_minus_second_seed",
             "similarity_gain_below_minus_above"}


def walk(d, path=()):
    if isinstance(d, dict):
        if {"est", "lo", "hi"} <= set(d):
            yield path, d
            return
        for k, v in d.items():
            yield from walk(v, path + (str(k),))


def out_jsons():
    fs = sorted(f"ep/{f}" for f in os.listdir(f"{x1}/ep") if f.endswith(".json"))
    return fs + ["extra.json", "extra_e2.json", "five/lines_five.json"]


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def main():
    if job == "setup":
        os.makedirs(out, exist_ok=True)
        for f in LINKS:
            if not os.path.exists(f"{out}/{f}"):
                os.symlink(f"{x1}/{f}", f"{out}/{f}")
    elif job.startswith("ep:"):
        _, seed, kind, sset = job.split(":")
        L.job_ep(rel, out, int(seed), kind, sset)
    elif job.startswith("lines:"):
        _, seed, kind, sset = job.split(":")
        tag = f"s{seed}_{kind}_{sset}"
        T = L.load_T(X, f"{out}/ep/per_target_{tag}.csv")
        res = {"n_boot": NB, "flags": F.flags(T), "gain_per_model": L.gain_per_model(X, T, M3)}
        with open(f"{out}/lines_{tag}_n{NB}.json", "w") as fh:
            json.dump(res, fh, indent=1)
    elif job == "five":
        L.job_five(rel, out)
    elif job == "extra":
        L.job_extra(rel, out)
        with open(f"{out}/extra_h_p.json", "w") as fh:
            json.dump({"similarity_gain_below_minus_above": sim_h()}, fh, indent=1)
    elif job == "e2":
        sys.argv = ["x1_e2.py", rel, out, x1dir]
        runpy.run_path(f"{x1dir}/x1_e2.py", run_name="__main__")
    elif job == "gate":
        n, bad, missing = 0, [], []
        for f in out_jsons():
            old, new = json.load(open(f"{x1}/{f}")), json.load(open(f"{out}/{f}"))
            newd = dict(walk(new))
            for path, c in walk(old):
                n += 1
                c2 = newd.get(path)
                if c2 is None:
                    missing.append((f, "/".join(path)))
                elif any(c[k] != c2[k] for k in ("est", "lo", "hi")):
                    bad.append((f, "/".join(path), [c[k] for k in ("est", "lo", "hi")],
                                [c2[k] for k in ("est", "lo", "hi")]))
        h = json.load(open(f"{out}/extra_h_p.json"))["similarity_gain_below_minus_above"]
        h0 = json.load(open(f"{x1}/extra.json"))["similarity_gain_below_minus_above"]
        n += 1
        if any(h[k] != h0[k] for k in ("est", "lo", "hi")):
            bad.append(("extra_h_p.json", "similarity_gain_below_minus_above", h0, h))
        pt = sorted(f for f in os.listdir(f"{x1}/ep") if f.startswith("per_target"))
        pt_bad = [f for f in pt if sha(f"{x1}/ep/{f}") != sha(f"{out}/ep/{f}")]
        res = {"n_boot": NB, "intervals_compared": n, "differ": bad, "missing": missing,
               "per_target_tables": len(pt), "per_target_differ": pt_bad,
               "pass": NB == 10_000 and not bad and not missing and not pt_bad}
        with open(f"{out}/gate.json", "w") as fh:
            json.dump(res, fh, indent=1)
        print(json.dumps(res, indent=1)[:3000])
    elif job == "collect":
        rows = []
        fs = out_jsons() + ["extra_h_p.json"] + sorted(f for f in os.listdir(out) if f.startswith("lines_"))
        for f in fs:
            if not os.path.exists(f"{out}/{f}"):
                continue
            for path, c in walk(json.load(open(f"{out}/{f}"))):
                if path[-1] not in DIFF_KEYS and not (path[-1] == "rule_minus_signal_recall" and path[-2] != "C"):
                    continue
                rows.append({"file": f, "path": "/".join(path), "est": c["est"], "lo": c["lo"], "hi": c["hi"],
                             "p": c.get("p", ""), "n_draws": c.get("n_draws", ""), "n_defined": c.get("n_defined", "")})
        with open(f"{out}/x1_pvalues_{NB}.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        print(len(rows), "differences")
    else:
        raise SystemExit(__doc__)


main()
