"""The main analysis repeated on each of seeds 1 to 5 of the public prediction release.

For each seed s, each model's top-1 is the sample with the highest ranking score among that seed's five (ties: lower
sample), the rule the release applies to seed 1. Agreement A_mn compares the seed-s top-1s of two models (matched seed
index; this is a convention, since seed indices mean nothing across models). Consensus C_m compares the seed-s top-1
with the other four seed-s samples. The release's own code (commit fcfb319) then computes, for each seed:
  E1-E3 with s2_endpoints.py (load() is copied below with the seed as its only change),
  the flag-as-many-as-fail recall of A against ipTM with s2_extra_checks.check_d,
  the label-free flag rule (agrees with neither other top-1) with s2_flags_seeds.flags.
Seed-averaged contrasts average a statistic over seeds 1-5 inside each bootstrap draw of PDB entries (all seeds of an
entry move together), 10,000 draws, seed 20261022.

Gates: the seed-1 job lists equal s2_score_dockq.build_jobs; the seed-1 DockQ files equal the shipped dockq_C5.csv and
dockq_A5.csv; the seed-1 per-target table and endpoints equal per_target_primary.csv and endpoints_primary.json;
per-seed point estimates of the seed-averaged code equal the release functions' point estimates.

Grades, for each headline H and seed s in 2..5, against seed 1:
  consistent   same sign as seed 1, and the interval excludes 0 wherever seed 1's does
  weaker       same sign, but the interval includes 0 where seed 1's excludes it
  contradicts  point estimate of the opposite sign
  For the null contrast (medoid minus highest r_m), "differs" if its interval excludes 0.

Usage:
  python -I s2_per_seed.py score   <prep> <shipped_scores> <new_scores> <n_proc> <seeds, e.g. 1,2,3,4,5>
  python -I s2_per_seed.py analyse <prep> <shipped_scores> <new_scores> <targets.csv> <novelty.csv>
                                   <shipped_endpoints_dir> <out_dir>
"""
import contextlib
import csv
import filecmp
import itertools
import json
import os
import sys
import time
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)  # -I leaves the script dir out; the release modules live here

import numpy as np  # noqa: E402

MODELS = ("B2", "C1", "P1")
SEEDS = tuple(int(x) for x in os.environ.get("PER_SEED_SEEDS", "1,2,3,4,5").split(","))  # override for smoke tests
BOOT_SEED = 20261022


# ----------------------------------------------------------------------------------------------------------- score
def jobs_for_seed(prep, s):
    import s2_score_dockq as SD
    preds = list(csv.DictReader(open(os.path.join(prep, "predictions.csv"))))
    by = {}
    for p in preds:
        by.setdefault((p["model"], p["iface"]), []).append(p)
    ifaces = sorted({p["iface"] for p in preds})
    pair = lambda m, i, p: os.path.join(prep, "pred", m, i, f"{SD.sid(p)}_pair.pdb")
    C, A = [], []
    for i in ifaces:
        top = {}
        for m in MODELS:
            ps = by[(m, i)]
            t = SD.top1(ps, {s})
            top[m] = t
            for p in ps:
                if int(p["seed"]) == s and p is not t:
                    C.append(("C5", i, m, SD.sid(t), m, SD.sid(p), pair(m, i, t), pair(m, i, p)))
                    C.append(("C5", i, m, SD.sid(p), m, SD.sid(t), pair(m, i, p), pair(m, i, t)))
        for m, n in itertools.permutations(MODELS, 2):
            tm, tn = top[m], top[n]
            A.append(("A5", i, m, SD.sid(tm), n, SD.sid(tn), pair(m, i, tm), pair(n, i, tn)))
    return {"C5": C, "A5": A}


def score(prep, shipped, new, n_proc, seeds):
    import s2_score_dockq as SD
    os.makedirs(new, exist_ok=True)
    ref = SD.build_jobs(prep, ["C5", "A5"])
    mine = jobs_for_seed(prep, 1)
    assert mine["C5"] == ref["C5"] and mine["A5"] == ref["A5"], "seed-1 job lists differ from the release"
    print(f"GATE seed-1 job lists equal the release's: C5 {len(ref['C5'])}, A5 {len(ref['A5'])}", flush=True)
    with Pool(n_proc) as pool:
        for s in seeds:
            jobs = jobs_for_seed(prep, s)
            for kind in ("A5", "C5"):
                path = os.path.join(new, f"dockq_{kind}_s{s}.csv")
                if os.path.exists(path):
                    print(f"seed {s} {kind}: exists, skipped", flush=True)
                    continue
                t0 = time.time()
                rows = list(pool.imap(SD.run_job, jobs[kind], chunksize=4))
                tmp = path + ".part"
                with open(tmp, "w", newline="") as fh:
                    w = csv.DictWriter(fh, fieldnames=SD.FIELDS)
                    w.writeheader()
                    w.writerows(rows)
                os.replace(tmp, path)
                n_err = sum(1 for r in rows if r["error"])
                print(f"seed {s} {kind}: {len(rows)} jobs, {n_err} errors, {time.time() - t0:.0f} s", flush=True)
                if s == 1:
                    same = filecmp.cmp(path, os.path.join(shipped, f"dockq_{kind}.csv"), shallow=False)
                    print(f"GATE seed-1 {kind} identical to shipped: {same}", flush=True)
    print("score done", flush=True)


# --------------------------------------------------------------------------------------------------------- analyse
def load_seed(prep, scores, new, targets_csv, novelty_csv, s):
    """s2_endpoints.load with K = 5, the seed s in place of seed 1, and the seed-s C5/A5 files."""
    preds = list(csv.DictReader(open(os.path.join(prep, "predictions.csv"))))
    seeds = {s}
    nat = {(r["model_x"], r["iface"], r["x"]): float(r["dockq"])
           for r in csv.DictReader(open(os.path.join(scores, "dockq_nat.csv")))}

    def pairwise(kind):
        d = {}
        for r in csv.DictReader(open(os.path.join(new, f"dockq_{kind}_s{s}.csv"))):
            d[(r["iface"], r["model_x"], r["x"], r["model_y"], r["y"])] = 0.0 if r["error"] else float(r["dockq"])
        return d

    dC, dA = pairwise("C5"), pairwise("A5")
    by = {}
    for p in preds:
        if int(p["seed"]) in seeds:
            by.setdefault((p["model"], p["iface"]), []).append(p)
    tg = {f"{r['pdb_id']}_{r['chain_1']}_{r['chain_2']}": r for r in csv.DictReader(open(targets_csv))}
    nov = {r["iface"]: r for r in csv.DictReader(open(novelty_csv))}
    rows = {}
    for i in sorted(tg):
        rec = {"iface": i, "entry": tg[i]["pdb_id"], "kind": tg[i]["kind"],
               "N_chain": int(nov[i]["N_chain"]), "W": int(nov[i]["W"])}
        tops = {}
        for m in MODELS:
            ps = by[(m, i)]
            t = max(ps, key=lambda p: (float(p["ranking_score"]), -int(p["seed"]), -int(p["sample"])))
            sid = f"s{t['seed']}_{t['sample']}"
            tops[m] = sid
            others = [f"s{p['seed']}_{p['sample']}" for p in ps if p is not t]
            rec[f"q_{m}"] = nat[(m, i, sid)]
            rec[f"iptm_{m}"] = float(t["iptm"])
            rec[f"C_{m}"] = float(np.mean([0.5 * (dC[(i, m, sid, m, x)] + dC[(i, m, x, m, sid)]) for x in others]))
        for m, n in itertools.combinations(MODELS, 2):
            rec[f"A_{m}{n}"] = 0.5 * (dA[(i, m, tops[m], n, tops[n])] + dA[(i, n, tops[n], m, tops[m])])
        for m in MODELS:
            rec[f"A_{m}"] = float(np.mean([rec[f"A_{''.join(sorted((m, n), key=MODELS.index))}"]
                                           for n in MODELS if n != m]))
        rows[i] = rec
    ifs = list(rows)
    for m in MODELS:
        v = np.array([rows[i][f"iptm_{m}"] for i in ifs])
        r = np.array([(v <= x).mean() for x in v])
        for i, x in zip(ifs, r):
            rows[i][f"r_{m}"] = float(x)
    return rows


def run_endpoints(s, prep, scores, new, targets, novelty, out):
    import s2_endpoints as SE
    SE.load = lambda p_, sc_, t_, n_, K: load_seed(p_, sc_, new, t_, n_, s)
    argv = sys.argv
    sys.argv = ["s2_endpoints.py", prep, scores, targets, novelty, out, "--K", "5", "--tag", f"seed{s}"]
    try:
        with open(os.path.join(out, f"endpoints_seed{s}.txt"), "w") as fh, contextlib.redirect_stdout(fh):
            SE.main()
    finally:
        sys.argv = argv
    return json.load(open(os.path.join(out, f"endpoints_seed{s}.json")))


def seed_tables(out):
    import s2_extra_checks as EC
    T = {}
    for s in SEEDS:
        T[s] = EC.load(os.path.join(out, f"per_target_seed{s}.csv"))
        for r in T[s]:
            for m in MODELS:
                r[f"y_{m}"] = int(r[f"y_{m}"])
    return T


def averaged(T):
    """Seed-averaged contrasts; all seeds of an entry move together in each bootstrap draw."""
    import s2_extra_checks as EC
    from s2_flags_seeds import TAU, pair_col
    pre = {}
    for s in SEEDS:
        P, groups, y, S = EC.pooled(T[s])
        fail = 1 - y
        tie = np.random.default_rng(EC.SEED).permutation(len(P))
        rule = np.array([all(T[s][k][pair_col(m, n)] < TAU for n in MODELS if n != m) for k, m in P])
        pre[s] = dict(P=P, groups=groups, y=y, S=S, fail=fail, tie=tie, rule=rule, f0=float(fail.mean()))
    groups = pre[1]["groups"]
    for s in SEEDS:  # the same entries and pooled order for every seed
        assert [p for p in pre[s]["P"]] == pre[1]["P"]
        assert all(np.array_equal(pre[s]["groups"][e], groups[e]) for e in groups)

    def lowest(d, ix, sig, k):
        ix = np.asarray(ix)
        return ix[np.lexsort((d["tie"][ix], d["S"][sig][ix]))[:k]]

    def rec_f0(d, ix, sig):  # check_d: flag round(f0 * n), recall
        k = int(round(d["f0"] * len(ix)))
        fl = lowest(d, ix, sig, k)
        return d["fail"][fl].sum() / d["fail"][ix].sum()

    def rec_rule(d, ix):
        ix = np.asarray(ix)
        return d["fail"][ix][d["rule"][ix]].sum() / d["fail"][ix].sum()

    def rec_rule_low(d, ix, sig):
        ix = np.asarray(ix)
        return d["fail"][lowest(d, ix, sig, int(d["rule"][ix].sum()))].sum() / d["fail"][ix].sum()

    stats = {
        "delta1_iptmA_minus_iptm": lambda d, ix: EC.auroc(d["y"][ix], d["S"]["iptm+A"][ix]) - EC.auroc(d["y"][ix], d["S"]["iptm"][ix]),
        "delta2_iptmA_minus_iptmC": lambda d, ix: EC.auroc(d["y"][ix], d["S"]["iptm+A"][ix]) - EC.auroc(d["y"][ix], d["S"]["iptm+C"][ix]),
        "A_minus_iptm_auroc": lambda d, ix: EC.auroc(d["y"][ix], d["S"]["A"][ix]) - EC.auroc(d["y"][ix], d["S"]["iptm"][ix]),
        "flag_f0_recall_A_minus_iptm": lambda d, ix: rec_f0(d, ix, "A") - rec_f0(d, ix, "iptm"),
        "flag_rule_minus_iptm": lambda d, ix: rec_rule(d, ix) - rec_rule_low(d, ix, "iptm"),
        "flag_rule_minus_r": lambda d, ix: rec_rule(d, ix) - rec_rule_low(d, ix, "r"),
    }
    allix = np.arange(len(pre[1]["P"]))
    res = {"per_seed_point": {}, "seed_mean": {}}
    for name, f in stats.items():
        pts = [float(f(pre[s], allix)) for s in SEEDS]
        res["per_seed_point"][name] = dict(zip(map(str, SEEDS), pts))
        res["seed_mean"][name] = EC.ci(lambda ix, f=f: np.mean([f(pre[s], ix) for s in SEEDS]), groups,
                                       np.random.default_rng(BOOT_SEED))
    return res


def analyse(prep, shipped, new, targets, novelty, shipped_ep, out):
    import s2_extra_checks as EC
    import s2_flags_seeds as FS
    os.makedirs(out, exist_ok=True)
    gates = {}
    for kind in ("C5", "A5"):
        gates[f"seed1_{kind}_identical"] = filecmp.cmp(os.path.join(new, f"dockq_{kind}_s1.csv"),
                                                       os.path.join(shipped, f"dockq_{kind}.csv"), shallow=False)
    E = {s: run_endpoints(s, prep, shipped, new, targets, novelty, out) for s in SEEDS}
    gates["seed1_per_target_identical"] = filecmp.cmp(os.path.join(out, "per_target_seed1.csv"),
                                                      os.path.join(shipped_ep, "per_target_primary.csv"), shallow=False)
    gates["seed1_endpoints_identical"] = filecmp.cmp(os.path.join(out, "endpoints_seed1.json"),
                                                     os.path.join(shipped_ep, "endpoints_primary.json"), shallow=False)
    T = seed_tables(out)
    per = {}
    for s in SEEDS:
        d = EC.check_d(T[s], np.random.default_rng(EC.SEED))
        fl = FS.flags(T[s])
        e1, e2, e3 = E[s]["E1"], E[s]["E2"], E[s]["E3"]
        pairs = [k for k in e1 if k != "all_three_fail"]
        agree_any = [r[f"y_{m}"] for r in T[s] for m in MODELS
                     if any(r[FS.pair_col(m, n)] >= FS.TAU for n in MODELS if n != m)]
        per[s] = {
            "n_fail": e2["n_fail"],
            "success_rate": {m: E[s]["success_rate"][m]["est"] for m in MODELS},
            "auroc": {k: e2["auroc"][k] for k in ("iptm", "r", "C", "A", "iptm+C", "iptm+A")},
            "delta1": e2["delta1_iptmA_minus_iptm"], "delta2": e2["delta2_iptmA_minus_iptmC"],
            "per_model_delta1_point": {m: e2["per_model"][m]["iptm+A"]["est"] - e2["per_model"][m]["iptm"]["est"]
                                       for m in MODELS},
            "joint_failure": {p: e1[p]["joint_failure"]["est"] for p in pairs},
            "joint_over_product": {p: e1[p]["joint_failure"]["est"] / e1[p]["product_of_marginals"]["est"] for p in pairs},
            "joint_minus_product": {p: e1[p]["joint_minus_product"] for p in pairs},
            "kappa": {p: e1[p]["kappa"]["est"] for p in pairs},
            "wrong_agree": f"{sum(e1[p]['n_both_fail_agree'] for p in pairs)}/{sum(e1[p]['n_both_fail'] for p in pairs)}",
            "all_three_fail": e1["all_three_fail"]["n"],
            "agree_any_correct": f"{int(sum(agree_any))}/{len(agree_any)}",
            "agree_none_correct": f"{fl['rule_flags'] - fl['rule_caught']}/{fl['rule_flags']}",
            "flag_f0": {"n_flagged": d["rates"][f"{d['f0']:.3f}"]["A"]["n_flagged"],
                        "recall_A": d["rates"][f"{d['f0']:.3f}"]["A"]["recall"],
                        "recall_iptm": d["rates"][f"{d['f0']:.3f}"]["iptm"]["recall"],
                        "recall_r": d["rates"][f"{d['f0']:.3f}"]["r"]["recall"],
                        "A_minus_iptm": d["recall_A_minus_iptm_at_f0"], "A_minus_r": d["recall_A_minus_r_at_f0"]},
            "flag_rule": {"flags": fl["rule_flags"], "caught": fl["rule_caught"], "recall": fl["rule_recall"],
                          "iptm_caught": fl["signals"]["iptm"]["caught"], "r_caught": fl["signals"]["r"]["caught"],
                          "rule_minus_iptm": fl["signals"]["iptm"]["rule_minus_signal_recall"],
                          "rule_minus_r": fl["signals"]["r"]["rule_minus_signal_recall"]},
            "selection": {k: e3[k] for k in ("random", "max_iptm", "max_rank_iptm", "medoid_max_A", "oracle",
                                             "medoid_minus_max_rank_iptm")},
        }
    avg = averaged(T)
    # gate: the seed-averaged code's per-seed points equal the release functions' points
    for s in SEEDS:
        sp = {k: v[str(s)] for k, v in avg["per_seed_point"].items()}
        for a, b in ((sp["delta1_iptmA_minus_iptm"], per[s]["delta1"]["est"]),
                     (sp["delta2_iptmA_minus_iptmC"], per[s]["delta2"]["est"]),
                     (sp["flag_f0_recall_A_minus_iptm"], per[s]["flag_f0"]["A_minus_iptm"]["est"]),
                     (sp["flag_rule_minus_iptm"], per[s]["flag_rule"]["rule_minus_iptm"]["est"]),
                     (sp["flag_rule_minus_r"], per[s]["flag_rule"]["rule_minus_r"]["est"])):
            assert abs(a - b) < 1e-12, (s, a, b)
    gates["averaged_points_equal_release_points"] = True

    # grades against seed 1
    def grade(cur, base, null=False):
        excl = lambda d: d["lo"] > 0 or d["hi"] < 0
        if null:
            return "differs" if excl(cur) else "consistent"
        if np.sign(cur["est"]) != np.sign(base["est"]):
            return "contradicts"
        if excl(base) and not excl(cur):
            return "weaker"
        return "consistent"
    heads = {"delta1": lambda p: p["delta1"], "delta2": lambda p: p["delta2"],
             "flag_f0_A_minus_iptm": lambda p: p["flag_f0"]["A_minus_iptm"],
             "flag_rule_minus_iptm": lambda p: p["flag_rule"]["rule_minus_iptm"],
             "flag_rule_minus_r": lambda p: p["flag_rule"]["rule_minus_r"]}
    for pr in per[1]["joint_minus_product"]:
        heads[f"joint_minus_product_{pr}"] = lambda p, pr=pr: p["joint_minus_product"][pr]
    grades = {h: {str(s): grade(f(per[s]), f(per[1])) for s in SEEDS[1:]} for h, f in heads.items()}
    grades["medoid_minus_max_rank_iptm (null)"] = {
        str(s): grade(per[s]["selection"]["medoid_minus_max_rank_iptm"], None, null=True) for s in SEEDS[1:]}

    res = {"gates": gates, "per_seed": {str(s): v for s, v in per.items()}, "seed_averaged": avg, "grades": grades}
    with open(os.path.join(out, "per_seed.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    write_summary(res, os.path.join(out, "per_seed.txt"))
    print(open(os.path.join(out, "per_seed.txt")).read())


def write_summary(res, path):
    f = lambda d: f"{d['est']:+.3f} [{d['lo']:+.3f}, {d['hi']:+.3f}]"
    pt = lambda d: f"{100 * d['est']:+.1f} [{100 * d['lo']:+.1f}, {100 * d['hi']:+.1f}]"
    L = ["GATES " + json.dumps(res["gates"]), ""]
    hdr = "seed  fail  AUROC iptm/r/A   delta1                  delta2                  flag31% A-iptm (pts)   rule96-iptm (pts)      rule96-r (pts)"
    L.append(hdr)
    for s, p in res["per_seed"].items():
        a = p["auroc"]
        L.append(f"{s:>4}  {p['n_fail']:>4}  {a['iptm']['est']:.3f}/{a['r']['est']:.3f}/{a['A']['est']:.3f}  "
                 f"{f(p['delta1']):<22}  {f(p['delta2']):<22}  {pt(p['flag_f0']['A_minus_iptm']):<21}  "
                 f"{pt(p['flag_rule']['rule_minus_iptm']):<21}  {pt(p['flag_rule']['rule_minus_r'])}")
    L.append("")
    for s, p in res["per_seed"].items():
        jr = ", ".join(f"{k} x{v:.2f}" for k, v in p["joint_over_product"].items())
        fr, fz = p["flag_f0"], p["flag_rule"]
        sel = p["selection"]
        L.append(f"seed {s}: success {json.dumps({k: round(v, 3) for k, v in p['success_rate'].items()})}; joint/product {jr}; "
                 f"all three fail {p['all_three_fail']}; wrong top-1s agree {p['wrong_agree']}; agree-any correct "
                 f"{p['agree_any_correct']}, agree-none correct {p['agree_none_correct']}")
        L.append(f"        flag {fr['n_flagged']}: recall A {fr['recall_A']:.3f}, ipTM {fr['recall_iptm']:.3f}, r {fr['recall_r']:.3f}; "
                 f"rule {fz['flags']} flags catch {fz['caught']} (ipTM {fz['iptm_caught']}, r {fz['r_caught']}); "
                 f"per-model delta1 {json.dumps({k: round(v, 3) for k, v in p['per_model_delta1_point'].items()})}; "
                 f"medoid {sel['medoid_max_A']['est']:.3f}, max r {sel['max_rank_iptm']['est']:.3f}, medoid - max r {pt(sel['medoid_minus_max_rank_iptm'])}")
    L.append("")
    L.append("Seed-averaged (mean over seeds 1-5 inside each entry draw):")
    for k, v in res["seed_averaged"]["seed_mean"].items():
        pts = res["seed_averaged"]["per_seed_point"][k]
        L.append(f"  {k}: {f(v)}; per-seed points {', '.join(f'{x:+.3f}' for x in pts.values())}")
    L.append("")
    L.append("Grades against seed 1 (seeds 2, 3, 4, 5):")
    for h, g in res["grades"].items():
        L.append(f"  {h}: {', '.join(g.values())}")
    open(path, "w").write("\n".join(L) + "\n")


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "score":
        prep, shipped, new, n_proc, seeds = sys.argv[2:7]
        score(prep, shipped, new, int(n_proc), [int(x) for x in seeds.split(",")])
    elif cmd == "analyse":
        analyse(*sys.argv[2:9])
    else:
        sys.exit(f"unknown command {cmd}")
