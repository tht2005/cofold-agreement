"""p-values that the frozen family list lacks (docs/argument_page/family_list_2026-12-05.md, part 6; the user's fourth
note, point 3; log 2026-12-05, "the family job"). Each line's draws are made by the release's own procedure, from
stored inputs, with the release's bootstrap helper replaced by a copy that makes the same draws in the same order and
also returns M29's p over the draws where the statistic is defined:

    p = min(1, 2 x min(share of draws at or below 0, share at or above 0))

Jobs (each writes <job_dir>/out/<job>_n<n_boot>.json; the gate job compares before any p is read):
  contrasts122   s2_direct_contrasts.main copied (its asserts kept), on the 122's per_target_primary.csv: A minus ipTM
                 and A minus C, pooled and per model (seed 20261023, fresh per line). Gives N56 (pooled A minus C).
  contrasts_new  the same copy, asserts left out (they hold the 122's AUROCs), on X1's seed-1 table of the 434 newer
                 interfaces: A minus ipTM, pooled and per model (new lines, defined after the first numbers were seen).
  sameway122     s2_same_way.main's statistics part copied, on the stored same_way_pairs.csv of the 122 (no DockQ
                 rerun); boot_rates copied with p. Member: between_s1 - within_s1to5 (the sentence prints 16%, seed 1).
  e1             s2_endpoints.main's draw sequence up to E1 copied (rng 20261020; success_rate, then per pair joint,
                 product, joint minus product, kappa, spearman_q, agree_on_wrong), on the 122 (gate) and on the 72
                 interfaces whose label support is "supported" (fresh rng 20261020, the same sequence).
  match          reads the recorder's records of x2_stats.py and s3_label_check1.py (run unchanged under
                 s2_holm_recorder.py by the driver) and finds, for each stored interval, the one record with equal
                 lo and hi; p from its counts at or below and at or above 0.
  gate           every stored est/lo/hi (and k, n where stored) equal to the rerun's exactly; points of the new lines
                 equal to the stored AUROCs or joint/product values; writes gate.json with pass true/false.
  collect        only if gate.json passes: one CSV of the members' p-values.
Usage (on a Linux server, CPU-only Python environment): python -I fam_pvals.py <rel_dir> <job_dir> <job> [n_boot]
"""
import csv
import hashlib
import itertools
import json
import os
import sys

import numpy as np
from scipy.stats import spearmanr

rel, JD, job = sys.argv[1:4]
NB = int(sys.argv[4]) if len(sys.argv) > 4 else 10_000
sys.path.insert(0, rel)
import s2_endpoints as E  # noqa: E402
import s2_extra_checks as X  # noqa: E402

IN, REF, OUT = f"{JD}/in", f"{JD}/ref", f"{JD}/out"
MODELS = X.MODELS


def pinfo(v):
    v = np.asarray(v, float)
    w = v[~np.isnan(v)]
    le, ge = int((w <= 0).sum()), int((w >= 0).sum())
    return {"p": min(1.0, 2 * min(le, ge) / len(w)), "n_le0": le, "n_ge0": ge, "n_draws": int(len(v)),
            "n_defined": int(len(w))}


def ci_p(stat_fn, groups, rng, n_boot=None):
    """s2_extra_checks.ci and s2_endpoints.ci (identical code) plus p; same draws, same order."""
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


def dump(name, res):
    os.makedirs(OUT, exist_ok=True)
    with open(f"{OUT}/{name}_n{NB}.json", "w") as fh:
        json.dump(res, fh, indent=1)


def contrasts(T, others, check):
    """s2_direct_contrasts.main, copied; ci -> ci_p."""
    P, groups, y, S = X.pooled(T)
    if check:
        for s, v in (("A", 0.9514), ("iptm", 0.8603), ("C", 0.8659)):
            assert abs(X.auroc(y, S[s]) - v) < 5e-4, (s, X.auroc(y, S[s]))
    res = {}
    for other in others:
        res[f"pooled_A_minus_{other}"] = ci_p(lambda ix, o=other: X.auroc(y[ix], S["A"][ix]) - X.auroc(y[ix], S[o][ix]),
                                              groups, np.random.default_rng(20261023))
    for m in MODELS:
        sel = np.array([mm == m for _, mm in P])
        g = {e: ix[sel[ix]] for e, ix in groups.items() if sel[ix].any()}
        for other in others:
            res[f"{m}_A_minus_{other}"] = ci_p(lambda ix, o=other: X.auroc(y[ix], S["A"][ix]) - X.auroc(y[ix], S[o][ix]),
                                               g, np.random.default_rng(20261023))
    return res


def boot_rates_p(rowsets, diffs, rng):
    """s2_same_way.boot_rates, copied, plus p for each difference."""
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
    out = {}
    for name in rowsets:
        lo, hi = np.percentile(draws[name], [2.5, 97.5])
        out[name] = {"k": int(S[name].sum()), "n": int(N[name].sum()), "est": float(S[name].sum() / N[name].sum()),
                     "lo": float(lo), "hi": float(hi)}
    for a, b in diffs:
        d = draws[a] - draws[b]
        lo, hi = np.percentile(d, [2.5, 97.5])
        out[f"{a} - {b}"] = {"est": out[a]["est"] - out[b]["est"], "lo": float(lo), "hi": float(hi), **pinfo(d)}
    return out


def sameway():
    """s2_same_way.main after the DockQ jobs, copied: the same sets and differences, from the stored pairs table."""
    rows = list(csv.DictReader(open(f"{IN}/same_way_pairs.csv")))
    for r in rows:
        r["homo"] = int(r["homo"])
    ok = [r for r in rows if not r["error"]]
    agree = lambda r: float(float(r["A"]) >= 0.23)  # noqa: E731  (s2_same_way.AGREE)
    b1 = [r for r in ok if r["kind"] == "between" and r["tag"] == "s1"]
    sets = {
        "between_s1": b1,
        "between_s1_homo": [r for r in b1 if r["homo"] == 1],
        "between_s1to5": [r for r in ok if r["kind"] == "between"],
        "within_s1to5": [r for r in ok if r["kind"] == "within"],
        "chance_rigid": [r for r in ok if r["kind"] == "chance_rigid"],
        "chance_rigid_homo": [r for r in ok if r["kind"] == "chance_rigid" and r["homo"] == 1],
        "chance_c2_homo": [r for r in ok if r["kind"] == "chance_c2"],
    }
    for m in MODELS:
        sets[f"within_{m}"] = [r for r in ok if r["kind"] == "within" and r["model_x"] == m]
    diffs = [("between_s1", "chance_rigid"), ("between_s1_homo", "chance_c2_homo"),
             ("between_s1_homo", "chance_rigid_homo"), ("between_s1to5", "within_s1to5"),
             ("between_s1", "within_s1to5")]
    res = {"rates": boot_rates_p({k: [(r["entry"], agree(r)) for r in v] for k, v in sets.items()}, diffs,
                                 np.random.default_rng(20261023))}
    res["mean_A"] = {k: float(np.mean([float(r["A"]) for r in v])) for k, v in sets.items() if v}
    return res


def e1(T):
    """s2_endpoints.main's draws up to E1, copied (rng 20261020); E.ci -> ci_p."""
    rng = np.random.default_rng(20261020)
    entries = sorted({r["entry"] for r in T})
    tgroups = {e: np.array([k for k, r in enumerate(T) if r["entry"] == e]) for e in entries}
    col = lambda name, idx: np.array([T[k][name] for k in idx], float)  # noqa: E731
    res = {"n_interfaces": len(T), "n_entries": len(entries),
           "success_rate": {m: ci_p(lambda ix, m=m: col(f"y_{m}", ix).mean(), tgroups, rng) for m in MODELS}}
    out = {}
    for m, n in itertools.combinations(MODELS, 2):
        f_m = lambda ix, m=m: 1 - col(f"y_{m}", ix)  # noqa: E731
        f_n = lambda ix, n=n: 1 - col(f"y_{n}", ix)  # noqa: E731

        def wrong_agree(ix, m=m, n=n):
            both = (f_m(ix) == 1) & (f_n(ix) == 1)
            return (col(f"A_{m}{n}", ix)[both] >= E.AGREE).mean() if both.any() else np.nan
        both_idx = [k for k, r in enumerate(T) if not r[f"y_{m}"] and not r[f"y_{n}"]]
        out[f"{m}-{n}"] = {
            "joint_failure": ci_p(lambda ix: np.mean(f_m(ix) * f_n(ix)), tgroups, rng),
            "product_of_marginals": ci_p(lambda ix: f_m(ix).mean() * f_n(ix).mean(), tgroups, rng),
            "joint_minus_product": ci_p(lambda ix: np.mean(f_m(ix) * f_n(ix)) - f_m(ix).mean() * f_n(ix).mean(),
                                        tgroups, rng),
            "kappa": ci_p(lambda ix: E.kappa(col(f"y_{m}", ix), col(f"y_{n}", ix)), tgroups, rng),
            "spearman_q": ci_p(lambda ix: spearmanr(col(f"q_{m}", ix), col(f"q_{n}", ix))[0], tgroups, rng),
            "n_both_fail": len(both_idx),
            "n_both_fail_agree": sum(T[k][f"A_{m}{n}"] >= E.AGREE for k in both_idx),
            "agree_on_wrong": ci_p(wrong_agree, tgroups, rng),
        }
    # the release's next draw call after the pair loop (added 23:51 after the first gate, the user's word): E1's
    # all-three-fail rate, so that the gate compares every E1 interval
    all_fail = [k for k, r in enumerate(T) if not any(r[f"y_{m}"] for m in MODELS)]
    out["all_three_fail"] = {"n": len(all_fail),
                             "rate": ci_p(lambda ix: np.mean([not any(T[k][f"y_{m}"] for m in MODELS) for k in ix]),
                                          tgroups, rng),
                             "n_all_pairs_agree": sum(all(T[k][f"A_{m}{n}"] >= E.AGREE
                                                          for m, n in itertools.combinations(MODELS, 2))
                                                      for k in all_fail)}
    res["E1"] = out
    return res


def load122():
    T = X.load(f"{IN}/per_target_primary.csv")
    for r in T:
        for m in MODELS:
            r[f"y_{m}"] = int(r[f"y_{m}"])
    return T


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def records(d):
    recs = []
    for f in sorted(os.listdir(d)):
        if f.endswith(".jsonl"):
            recs += [json.loads(x) for x in open(f"{d}/{f}")]
    return recs


def match_one(recs, lo, hi):
    """Records whose interval equals (lo, hi) exactly. Accepted when at least one matches and all matches carry the
    same counts (the 11 Nov matcher met the same interval recorded twice, I01 to I03); "matched" is then 1."""
    hit = [r for r in recs if r["lo"] == lo and r["hi"] == hi]
    if not hit or len({(r["le0"], r["ge0"], r["n"]) for r in hit}) != 1:
        return {"matched": 0 if not hit else -len(hit)}
    r = hit[0]
    return {"matched": 1, "copies": len(hit), "p": min(1.0, 2 * min(r["le0"], r["ge0"]) / r["n"]), "n_le0": r["le0"],
            "n_ge0": r["ge0"], "n_defined": r["n"], "caller": r["caller"], "call": r["call"], "col": r["col"]}


def walk(d, path=()):
    if isinstance(d, dict):
        if {"lo", "hi"} <= set(d):
            yield path, d
            return
        for k, v in d.items():
            yield from walk(v, path + (str(k),))


def main():
    if job == "contrasts122":
        dump(job, contrasts(load122(), ("iptm", "C"), True))
    elif job == "contrasts_new":
        T = X.load(f"{IN}/per_target_s1_all_all.csv")
        for r in T:
            for m in MODELS:
                r[f"y_{m}"] = int(r[f"y_{m}"])
        dump(job, contrasts(T, ("iptm",), False))
    elif job == "sameway122":
        dump(job, sameway())
    elif job == "e1":
        T = load122()
        sup = {r["iface"] for r in csv.DictReader(open(f"{IN}/label_support.csv")) if r["support"] == "supported"}
        T72 = [r for r in T if r["iface"] in sup]
        dump(job, {"the_122": e1(T), "the_72": e1(T72)})
    elif job == "match":
        x2 = json.load(open(f"{REF}/x2_stats.json"))["all_with_pair_iptm"]
        c1 = json.load(open(f"{REF}/check1.json"))["all 72"]
        rx, rc = records(f"{JD}/rec_x2"), records(f"{JD}/rec_label1")
        dump(job, {"x2_delta1_pair_112": {**{k: x2["delta1_pair"][k] for k in ("est", "lo", "hi")},
                                          **match_one(rx, x2["delta1_pair"]["lo"], x2["delta1_pair"]["hi"])},
                   "x2_pair_minus_iptm_112": {**{k: x2["pair_minus_iptm"][k] for k in ("est", "lo", "hi")},
                                              **match_one(rx, x2["pair_minus_iptm"]["lo"], x2["pair_minus_iptm"]["hi"])},
                   "label1_all72_R_minus_F": {"est": c1["diff"], "lo": c1["lo"], "hi": c1["hi"],
                                              **match_one(rc, c1["lo"], c1["hi"])},
                   "n_records": {"x2": len(rx), "label1": len(rc)}})
    elif job == "gate":
        bad, n = [], 0

        def same(tag, old, new, keys=("est", "lo", "hi")):
            nonlocal n
            for path, c in walk(old):
                n += 1
                c2 = new
                for k in path:
                    c2 = c2.get(k) if isinstance(c2, dict) else None
                if c2 is None or any(c[k] != c2.get(k) for k in keys if k in c):
                    bad.append((tag, "/".join(path), [c.get(k) for k in keys], None if c2 is None else
                                [c2.get(k) for k in keys]))
        o = lambda name: json.load(open(f"{OUT}/{name}_n{NB}.json"))  # noqa: E731
        r = lambda name: json.load(open(f"{REF}/{name}"))  # noqa: E731
        # (1) the 122's direct contrasts, all eight lines
        same("contrasts122", r("direct-contrasts.json"), o("contrasts122"))
        # (2) same wrong answer: every rate and difference, with k and n
        old = r("same-wrong-answer.json")
        same("sameway122", old["rates"], o("sameway122")["rates"], ("est", "lo", "hi", "k", "n"))
        if old["mean_A"] != o("sameway122")["mean_A"]:
            bad.append(("sameway122", "mean_A", None, None))
        # (3) E1 on the 122: success rates and every E1 interval, counts included
        ee, me = o("e1"), r("main-endpoints.json")
        same("e1_122_success", me["success_rate"], ee["the_122"]["success_rate"])
        same("e1_122", me["E1"], ee["the_122"]["E1"])
        for pr in ("B2-C1", "B2-P1", "C1-P1"):
            for k in ("n_both_fail", "n_both_fail_agree"):
                if me["E1"][pr][k] != ee["the_122"]["E1"][pr][k]:
                    bad.append(("e1_122", f"{pr}/{k}", me["E1"][pr][k], ee["the_122"]["E1"][pr][k]))
        for k in ("n", "n_all_pairs_agree"):
            n += 1
            if me["E1"]["all_three_fail"][k] != ee["the_122"]["E1"]["all_three_fail"][k]:
                bad.append(("e1_122", f"all_three_fail/{k}", me["E1"]["all_three_fail"][k],
                            ee["the_122"]["E1"]["all_three_fail"][k]))
        # (4) the 72: count and the stored joint and product points (label-support.json, f2_supported_only)
        f2 = r("label-support.json")["f2_supported_only"]
        t72 = ee["the_72"]
        n += 1
        if (t72["n_interfaces"], t72["n_entries"]) != (f2["n_interfaces"], f2["n_entries"]):
            bad.append(("e1_72", "counts", [f2["n_interfaces"], f2["n_entries"]], [t72["n_interfaces"], t72["n_entries"]]))
        for pr in ("B2-C1", "B2-P1", "C1-P1"):
            n += 1
            j, p = t72["E1"][pr]["joint_failure"]["est"], t72["E1"][pr]["product_of_marginals"]["est"]
            d = t72["E1"][pr]["joint_minus_product"]["est"]
            if j != f2[f"joint_{pr}"] or abs(p - f2[f"product_{pr}"]) > 1e-12 or abs(d - (j - p)) > 1e-12:
                bad.append(("e1_72", pr, [f2[f"joint_{pr}"], f2[f"product_{pr}"]], [j, p, d]))
        # (5) newer interfaces: points equal X1's stored pooled AUROCs (E2) and per-model AUROCs (gain_per_model)
        cn, e2 = o("contrasts_new"), r("x1_endpoints_s1_all_all.json")["E2"]["auroc"]
        gpm = r("x1_lines_s1_all_all.json")["gain_per_model"]
        n += 4
        if abs(cn["pooled_A_minus_iptm"]["est"] - (e2["A"]["est"] - e2["iptm"]["est"])) > 1e-12:
            bad.append(("contrasts_new", "pooled", e2["A"]["est"] - e2["iptm"]["est"], cn["pooled_A_minus_iptm"]["est"]))
        for m in MODELS:
            want = gpm[m]["auroc_A"]["est"] - gpm[m]["auroc_iptm"]["est"]
            if abs(cn[f"{m}_A_minus_iptm"]["est"] - want) > 1e-12:
                bad.append(("contrasts_new", m, want, cn[f"{m}_A_minus_iptm"]["est"]))
        # (6) recorder runs: outputs equal to the stored ones, and each line matched by exactly one record
        for tag, newf, oldf in (("x2", f"{JD}/x2_new/x2_stats.json", f"{REF}/x2_stats.json"),
                                ("label1", f"{JD}/label1_new/check1.json", f"{REF}/check1.json")):
            n += 1
            if json.load(open(newf)) != json.load(open(oldf)):
                bad.append((tag, "output differs from the stored one", sha(oldf), sha(newf)))
        mt = o("match")
        for k in ("x2_delta1_pair_112", "x2_pair_minus_iptm_112", "label1_all72_R_minus_F"):
            n += 1
            if mt[k]["matched"] != 1:
                bad.append(("match", k, 1, mt[k]["matched"]))
        # (7) cross-check with the 11 Nov records (holm_2026-11-11/rec_repro): the 122's joint minus product
        #     and the pooled A minus C have the same counts at or below and at or above 0 as there
        rr = records(f"{JD}/rec_1111")
        for path, c in ((("E1", pr, "joint_minus_product"), ee["the_122"]["E1"][pr]["joint_minus_product"])
                        for pr in ("B2-C1", "B2-P1", "C1-P1")):
            n += 1
            h = match_one(rr, c["lo"], c["hi"])
            if h["matched"] != 1 or (h["n_le0"], h["n_ge0"], h["n_defined"]) != (c["n_le0"], c["n_ge0"], c["n_defined"]):
                bad.append(("rec_1111", "/".join(path), h, [c["n_le0"], c["n_ge0"], c["n_defined"]]))
        c = o("contrasts122")["pooled_A_minus_C"]
        n += 1
        h = match_one(rr, c["lo"], c["hi"])
        if h["matched"] != 1 or (h["n_le0"], h["n_ge0"], h["n_defined"]) != (c["n_le0"], c["n_ge0"], c["n_defined"]):
            bad.append(("rec_1111", "pooled_A_minus_C", h, [c["n_le0"], c["n_ge0"], c["n_defined"]]))
        res = {"n_boot": NB, "checks": n, "differ": bad, "pass": NB == 10_000 and not bad,
               "inputs_sha256": {f: sha(f"{IN}/{f}") for f in sorted(os.listdir(IN))},
               "ref_sha256": {f: sha(f"{REF}/{f}") for f in sorted(os.listdir(REF))}}
        with open(f"{JD}/gate.json", "w") as fh:
            json.dump(res, fh, indent=1)
        print(json.dumps({k: res[k] for k in ("n_boot", "checks", "differ", "pass")}, indent=1)[:4000])
    elif job == "collect":
        g = json.load(open(f"{JD}/gate.json"))
        if not g["pass"]:
            raise SystemExit("gate did not pass: no p-value is collected")
        o = lambda name: json.load(open(f"{OUT}/{name}_n{NB}.json"))  # noqa: E731
        c122, cn, sw, ee, mt = o("contrasts122"), o("contrasts_new"), o("sameway122"), o("e1"), o("match")
        rows = []

        def add(member, src, c):
            rows.append({"member": member, "source": src, "est": c["est"], "lo": c["lo"], "hi": c["hi"], "p": c["p"],
                         "n_le0": c["n_le0"], "n_ge0": c["n_ge0"], "n_defined": c["n_defined"]})
        for pr in ("B2-C1", "B2-P1", "C1-P1"):
            add(f"122 joint minus independent {pr}", "e1/the_122", ee["the_122"]["E1"][pr]["joint_minus_product"])
        add("122 same wrong answer, between (seed 1) minus within (seeds 1-5)", "sameway122",
            sw["rates"]["between_s1 - within_s1to5"])
        add("122 agreement minus consensus, pooled (N56)", "contrasts122", c122["pooled_A_minus_C"])
        for pr in ("B2-C1", "B2-P1", "C1-P1"):
            add(f"72 joint minus independent {pr}", "e1/the_72", ee["the_72"]["E1"][pr]["joint_minus_product"])
        add("newer agreement minus ipTM, pooled (defined after the first numbers were seen)", "contrasts_new",
            cn["pooled_A_minus_iptm"])
        for m in MODELS:
            add(f"newer agreement minus ipTM, {m} (defined after the first numbers were seen)", "contrasts_new",
                cn[f"{m}_A_minus_iptm"])
        add("X2 adding agreement to ipTM of the scored pair, 112", "match/x2", mt["x2_delta1_pair_112"])
        add("X2 ipTM of the scored pair minus complex ipTM, 112", "match/x2", mt["x2_pair_minus_iptm_112"])
        add("follow-up PISA stable, R minus F, 9 of 26 against 34 of 46", "match/label1", mt["label1_all72_R_minus_F"])
        # not members, for the cross-check against the 42 (same draws as R15, I01 to I03)
        for k in ("pooled_A_minus_iptm", "B2_A_minus_iptm", "C1_A_minus_iptm", "P1_A_minus_iptm"):
            add(f"cross-check only: 122 {k}", "contrasts122", c122[k])
        with open(f"{JD}/family_new_pvalues_{NB}.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        print(len(rows), "lines")
    else:
        raise SystemExit(__doc__)


main()
