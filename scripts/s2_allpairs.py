"""Agreement over all sample pairs between models, seeds 1 to 5, so that no confidence score picks the samples.

score:   symmetric-DockQ inputs between every sample of one model and every sample of another model on the same
         interface (25 x 25 samples x 6 ordered model pairs x 122 interfaces = 457,500 directed runs), with the
         prepared predicted-interface files and the scorer of s2_score_dockq.py (a run whose reference has no
         interface counts 0). Writes <out_dir>/dockq_A25x25.csv (the release ships it gzipped).
analyse: from that table, the native scores and the endpoints table:
  wrong answers   the share of all between-model pairs of wrong samples that agree (DockQ >= 0.23), pooled over every
                  interface and model pair, and over the seed-1 joint failures (the paper's 14%); over each seed's
                  pairwise joint failures (both top-1s
                  wrong), the top-1 rate against the rate over that seed's wrong x wrong sample pairs, and the paired
                  difference;
  no confidence   per seed, AUROC of ipTM, of top-1 agreement and of agreement averaged over all 5 x 5 sample pairs
                  on that seed's 366 top-1s; every sample judged by its own correctness against its own ipTM.
                  Entry-bootstrap intervals as in s2_endpoints.py (10,000 resamples, fixed seed).

usage:
  python -I s2_allpairs.py score   <prep_dir> <out_dir> [n_proc]
  python -I s2_allpairs.py analyse <prep_dir> <scores_dir> <dockq_A25x25.csv[.gz]> <endpoints_dir> <out_dir>
"""
import collections
import csv
import gzip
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
SEEDS = (1, 2, 3, 4, 5)
THR = 0.23
BOOT_SEED = 20261113


def samples(prep):
    by = collections.defaultdict(list)
    for p in csv.DictReader(open(os.path.join(prep, "predictions.csv"))):
        by[(p["model"], p["iface"])].append(p)
    return by


def score(prep, out, n_proc):
    import s2_score_dockq as SD
    os.makedirs(out, exist_ok=True)
    by = samples(prep)
    ifaces = sorted({i for (_, i) in by})
    pair = lambda m, i, p: os.path.join(prep, "pred", m, i, f"{SD.sid(p)}_pair.pdb")
    jobs = [("A5", i, m, SD.sid(a), n, SD.sid(b), pair(m, i, a), pair(n, i, b))
            for i in ifaces for m, n in itertools.permutations(MODELS, 2) for a in by[(m, i)] for b in by[(n, i)]]
    t0 = time.time()
    with Pool(n_proc) as pool:
        rows = list(pool.imap(SD.run_job, jobs, chunksize=16))
    path = os.path.join(out, "dockq_A25x25.csv")
    with open(path + ".part", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=SD.FIELDS)
        w.writeheader()
        w.writerows(rows)
    os.replace(path + ".part", path)
    print(f"{len(rows)} jobs, {sum(1 for r in rows if r['error'])} without a reference interface, {time.time() - t0:.0f} s")


def analyse(prep, scores, pairs_csv, endpoints, out):
    from s2_endpoints import auroc, ci
    os.makedirs(out, exist_ok=True)
    by = samples(prep)
    sid = lambda p: f"s{p['seed']}_{p['sample']}"
    nat = {(r["model_x"], r["iface"], r["x"]): float(r["dockq"])
           for r in csv.DictReader(open(os.path.join(scores, "dockq_nat.csv")))}
    opener = gzip.open if pairs_csv.endswith(".gz") else open
    d = {}
    with opener(pairs_csv, "rt", newline="") as fh:
        for r in csv.DictReader(fh):
            d[(r["iface"], r["model_x"], r["x"], r["model_y"], r["y"])] = 0.0 if r["error"] else float(r["dockq"])
    s = lambda i, m, a, n, b: 0.5 * (d[(i, m, a, n, b)] + d[(i, n, b, m, a)])
    pt = {r["iface"]: r for r in csv.DictReader(open(os.path.join(endpoints, "per_target_primary.csv")))}
    ifaces = sorted(pt)
    S = {(m, i, sd): [p for p in by[(m, i)] if int(p["seed"]) == sd] for m in MODELS for i in ifaces for sd in SEEDS}
    top = {k: sid(max(v, key=lambda p: (float(p["ranking_score"]), -int(p["sample"])))) for k, v in S.items()}
    wrong = lambda m, i, x: nat[(m, i, x)] < THR
    rng = np.random.default_rng(BOOT_SEED)
    f = lambda c: f"{c['est']:+.3f} [{c['lo']:+.3f}, {c['hi']:+.3f}]"
    res, lines = {}, []

    def groups(entries):
        g = {}
        for ix, e in enumerate(entries):
            g.setdefault(e, []).append(ix)
        return {e: np.asarray(v) for e, v in g.items()}

    # ---- wrong answers: all between-model pairs of wrong samples, pooled
    k = n = 0
    for i in ifaces:
        for m, nn in itertools.combinations(MODELS, 2):
            Wm = [sid(p) for p in by[(m, i)] if wrong(m, i, sid(p))]
            Wn = [sid(p) for p in by[(nn, i)] if wrong(nn, i, sid(p))]
            ag = [s(i, m, a, nn, b) >= THR for a in Wm for b in Wn]
            k += sum(ag)
            n += len(ag)
    res["wrong_pairs_pooled"] = {"agree": int(k), "pairs": int(n), "share": k / n}
    lines.append(f"all between-model pairs of wrong samples, seeds 1 to 5: {k} of {n} agree ({100 * k / n:.1f}%)")
    # the same within the seed-1 joint failures (both seed-1 top-1s wrong): the paper's 14%
    k1 = n1 = 0
    for i in ifaces:
        for m, nn in itertools.combinations(MODELS, 2):
            if not (wrong(m, i, top[(m, i, 1)]) and wrong(nn, i, top[(nn, i, 1)])):
                continue
            Wm = [sid(p) for p in by[(m, i)] if wrong(m, i, sid(p))]
            Wn = [sid(p) for p in by[(nn, i)] if wrong(nn, i, sid(p))]
            ag = [s(i, m, a, nn, b) >= THR for a in Wm for b in Wn]
            k1 += sum(ag)
            n1 += len(ag)
    res["wrong_pairs_seed1_joint_failures"] = {"agree": int(k1), "pairs": int(n1), "share": k1 / n1}
    lines.append(f"within the seed-1 joint failures, all their pairs of wrong samples, seeds 1 to 5: {k1} of {n1} agree "
                 f"({100 * k1 / n1:.1f}%)")

    # ---- wrong answers: each seed's joint failures, top-1 pair against that seed's wrong x wrong sample pairs
    cells = []
    for sd in SEEDS:
        for i in ifaces:
            for m, nn in itertools.combinations(MODELS, 2):
                tm, tn = top[(m, i, sd)], top[(nn, i, sd)]
                if not (wrong(m, i, tm) and wrong(nn, i, tn)):
                    continue
                Wm = [sid(p) for p in S[(m, i, sd)] if wrong(m, i, sid(p))]
                Wn = [sid(p) for p in S[(nn, i, sd)] if wrong(nn, i, sid(p))]
                cells.append({"seed": sd, "entry": pt[i]["entry"], "t": int(s(i, m, tm, nn, tn) >= THR),
                              "share": float(np.mean([s(i, m, a, nn, b) >= THR for a in Wm for b in Wn]))})
    g = groups([c["entry"] for c in cells])
    T = np.array([c["t"] for c in cells], float)
    SH = np.array([c["share"] for c in cells])
    jf = {"cells": len(cells), "top1_agree": int(T.sum()),
          "top1_rate": ci(lambda ix: T[ix].mean(), g, rng),
          "sample_pair_rate": ci(lambda ix: SH[ix].mean(), g, rng),
          "top1_minus_sample_pairs": ci(lambda ix: T[ix].mean() - SH[ix].mean(), g, rng),
          "per_seed": {str(sd): {"cells": sum(1 for c in cells if c["seed"] == sd),
                                 "top1_agree": sum(c["t"] for c in cells if c["seed"] == sd),
                                 "sample_pair_rate": float(np.mean([c["share"] for c in cells if c["seed"] == sd]))}
                       for sd in SEEDS}}
    res["joint_failures"] = jf
    lines += [f"joint failures of seeds 1 to 5: {jf['cells']}, top-1 pairs agreeing {jf['top1_agree']}",
              f"  top-1 pair rate              {f(jf['top1_rate'])}",
              f"  wrong x wrong sample pairs   {f(jf['sample_pair_rate'])}",
              f"  difference                   {f(jf['top1_minus_sample_pairs'])}"]
    lines += [f"  seed {sd}: {v['top1_agree']} of {v['cells']}; sample pairs {v['sample_pair_rate']:.3f}"
              for sd, v in jf["per_seed"].items()]

    # ---- no confidence: per seed, top-1s and samples
    nc = {}
    for sd in SEEDS:
        y, ip, att, a55, ent = [], [], [], [], []
        ys, ips, ss, es = [], [], [], []
        for i in ifaces:
            for m in MODELS:
                oth = [x for x in MODELS if x != m]
                tm = top[(m, i, sd)]
                y.append(nat[(m, i, tm)] >= THR)
                ip.append(float(next(p["iptm"] for p in S[(m, i, sd)] if sid(p) == tm)))
                att.append(np.mean([s(i, m, tm, x, top[(x, i, sd)]) for x in oth]))
                a55.append(np.mean([np.mean([s(i, m, sid(a), x, sid(b)) for a in S[(m, i, sd)] for b in S[(x, i, sd)]])
                                    for x in oth]))
                ent.append(pt[i]["entry"])
                for a in S[(m, i, sd)]:
                    ys.append(nat[(m, i, sid(a))] >= THR)
                    ips.append(float(a["iptm"]))
                    ss.append(np.mean([s(i, m, sid(a), x, sid(b)) for x in oth for b in S[(x, i, sd)]]))
                    es.append(pt[i]["entry"])
        y, ip, att, a55, ys, ips, ss = map(np.asarray, (y, ip, att, a55, ys, ips, ss))
        g1, g2 = groups(ent), groups(es)
        nc[str(sd)] = {
            "top1": {"failures": int((~y).sum()),
                     "auroc_iptm": ci(lambda ix: auroc(y[ix], ip[ix]), g1, rng),
                     "auroc_agreement_top1": ci(lambda ix: auroc(y[ix], att[ix]), g1, rng),
                     "auroc_agreement_all_pairs": ci(lambda ix: auroc(y[ix], a55[ix]), g1, rng),
                     "all_pairs_minus_iptm": ci(lambda ix: auroc(y[ix], a55[ix]) - auroc(y[ix], ip[ix]), g1, rng)},
            "samples": {"n": int(len(ys)), "failures": int((~ys).sum()),
                        "auroc_iptm": ci(lambda ix: auroc(ys[ix], ips[ix]), g2, rng),
                        "auroc_agreement": ci(lambda ix: auroc(ys[ix], ss[ix]), g2, rng),
                        "agreement_minus_iptm": ci(lambda ix: auroc(ys[ix], ss[ix]) - auroc(ys[ix], ips[ix]), g2, rng)}}
        t1, sm = nc[str(sd)]["top1"], nc[str(sd)]["samples"]
        lines.append(f"seed {sd}, top-1s ({t1['failures']} wrong): AUROC ipTM {f(t1['auroc_iptm'])}, agreement of top-1s "
                     f"{f(t1['auroc_agreement_top1'])}, over all 5 x 5 pairs {f(t1['auroc_agreement_all_pairs'])}; "
                     f"all pairs minus ipTM {f(t1['all_pairs_minus_iptm'])}")
        lines.append(f"seed {sd}, samples ({sm['n']}, {sm['failures']} wrong): AUROC own ipTM {f(sm['auroc_iptm'])}, "
                     f"agreement {f(sm['auroc_agreement'])}; difference {f(sm['agreement_minus_iptm'])}")
    res["no_confidence"] = nc
    with open(os.path.join(out, "allpairs.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    with open(os.path.join(out, "allpairs.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    if len(sys.argv) >= 4 and sys.argv[1] == "score":
        score(sys.argv[2], sys.argv[3], int(sys.argv[4]) if len(sys.argv) > 4 else 16)
    elif len(sys.argv) == 7 and sys.argv[1] == "analyse":
        analyse(*sys.argv[2:7])
    else:
        sys.exit(__doc__)
