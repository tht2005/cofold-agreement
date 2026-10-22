"""Amendment A12(e) (docs/report/s2_protocol.tex): reference rates for "the same wrong interface".

Agreement is A_xy as in E1: DockQ of x scored with y as reference, averaged with the reverse, on the
predicted-interface pair files, best chain map (a DockQ error counts as 0, as in s2_endpoints). Agree: A_xy >= 0.23.
Rates over pairs of failing top-1s (DockQ to the native < 0.23):
  between  different models, same seed (seed 1: the paper's 15 of 93; also seeds 1-5)
  within   one model, top-1s of two different seeds s < s' in 1-5
  chance   each seed-1 joint failure, both orders: one model's real top-1 against 50 random docked poses built
           from the other model's two chains (rigid), and for homomers 50 2-fold symmetric poses built from its
           chain A (c2). A pose slides the moving chain toward A in 0.5 A steps and stops at the last step before
           an inter-chain CA-CA distance falls below 4 A; it needs a heavy-atom contact within 5 A (else redrawn).
All CIs: 95% percentile bootstrap over PDB entries, 10,000 draws, seed 20261023; differences use the same draws.

Usage: python -I s2_same_way.py <prep_dir> <scores_dir> <out_dir> [n_proc]
Writes <out_dir>/same_way_pairs.csv and same_way.json.
"""
import csv
import itertools
import json
import os
import sys
from multiprocessing import Pool

import gemmi
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # our own scripts dir; -I leaves it out
from s2_score_dockq import MODELS, dockq_best, sid, top1  # noqa: E402

SEED = 20261023
N_DECOY = 50
MAX_TRY = 20
STEP, CA_CLASH, CONTACT = 0.5, 4.0, 5.0
SUCCESS = AGREE = 0.23
N_BOOT = 10_000
SEEDS = range(1, 6)
TMP = None


def dockq0(x, y):
    try:
        return float(dockq_best(x, y)[0]["DockQ"])
    except Exception:  # noqa: BLE001 - as in s2_endpoints, an error counts as 0
        return 0.0


def unit(rng):
    v = rng.normal(size=3)
    return v / np.linalg.norm(v)


def make_decoy(path, null, rng, out):
    st = gemmi.read_structure(path)
    ch = {c.name: c for c in st[0]}
    xyz = lambda c: np.array([a.pos.tolist() for r in c for a in r])
    ca = lambda c: np.array([a.pos.tolist() for r in c for a in r if a.name == "CA"])
    src = ch["A"] if null == "c2" else ch["B"]
    fixed, fixed_ca, mov, mov_ca = xyz(ch["A"]), ca(ch["A"]), xyz(src), ca(src)
    c_fix, c_mov = fixed.mean(0), mov.mean(0)
    rad = np.linalg.norm(fixed - c_fix, axis=1).max() + np.linalg.norm(mov - c_mov, axis=1).max()
    t_ca, t_all = cKDTree(fixed_ca), cKDTree(fixed)
    for _ in range(MAX_TRY):
        if null == "c2":
            w = unit(rng)
            v = unit(rng)
            v = v - w * (v @ w)
            v /= np.linalg.norm(v)
            M = 2 * np.outer(w, w) - np.eye(3)  # 2-fold rotation about w (symmetric matrix)
            place = lambda X, d: (c_fix + d / 2 * v) + (X - (c_fix + d / 2 * v)) @ M
        else:
            R, u = Rotation.random(random_state=rng).as_matrix(), unit(rng)
            place = lambda X, d: (X - c_mov) @ R.T + c_fix + d * u
        d, last = rad + 2 * CONTACT, None
        while d > 0:
            if t_ca.query(place(mov_ca, d))[0].min() < CA_CLASH:
                break
            last, d = d, d - STEP
        if last is None:
            continue
        pose = place(mov, last)
        if np.isfinite(t_all.query(pose, distance_upper_bound=CONTACT)[0]).any():
            break
    else:
        raise RuntimeError("no decoy pose")
    st2 = st.clone()
    m2 = st2[0]
    if null == "c2":
        m2.remove_chain("B")
        nb = m2["A"].clone()
        nb.name = "B"
        m2.add_chain(nb)
    it = iter(pose)
    for r in m2["B"]:
        for a in r:
            a.pos = gemmi.Position(*next(it))
    st2.write_pdb(out)


def run(job):
    row = {k: job[k] for k in ("kind", "iface", "entry", "homo", "tag", "model_x", "x", "model_y", "y")}
    ypath, tmp = job["ypath"], None
    try:
        if job.get("null"):
            tmp = os.path.join(TMP, f"{job['job_id']}.pdb")
            make_decoy(ypath, job["null"], np.random.default_rng(job["rng"]), tmp)
            ypath = tmp
        a, b = dockq0(job["xpath"], ypath), dockq0(ypath, job["xpath"])
        row.update({"dockq_xy": f"{a:.4f}", "dockq_yx": f"{b:.4f}", "A": f"{(a + b) / 2:.4f}", "error": ""})
    except Exception as e:  # noqa: BLE001 - recorded, never dropped
        row.update({"dockq_xy": "", "dockq_yx": "", "A": "", "error": f"{type(e).__name__}: {e}"[:200]})
    finally:
        if tmp and os.path.exists(tmp):
            os.remove(tmp)
    return row


def build(prep, scores):
    preds = list(csv.DictReader(open(os.path.join(prep, "predictions.csv"))))
    q = {(r["iface"], r["model_x"], r["x"]): (0.0 if r["error"] else float(r["dockq"]))
         for r in csv.DictReader(open(os.path.join(scores, "dockq_nat.csv")))}
    by = {}
    for p in preds:
        by.setdefault((p["model"], p["iface"]), []).append(p)
    meta = {p["iface"]: (p["pdb_id"], p["kind"] == "homo") for p in preds}
    pair = lambda m, i, p: os.path.join(prep, "pred", m, i, f"{sid(p)}_pair.pdb")
    fails = lambda m, i, p: q[(i, m, sid(p))] < SUCCESS
    jobs, missing = [], 0

    def add(kind, i, tag, m, tm, n, tn, **kw):
        e, homo = meta[i]
        jobs.append({"kind": kind, "iface": i, "entry": e, "homo": int(homo), "tag": tag, "model_x": m,
                     "x": sid(tm), "model_y": n, "y": sid(tn), "xpath": pair(m, i, tm), "ypath": pair(n, i, tn),
                     "job_id": len(jobs), **kw})

    for i in sorted(meta):
        top = {}
        for m in MODELS:
            for s in SEEDS:
                if any(int(p["seed"]) == s for p in by[(m, i)]):
                    top[(m, s)] = top1(by[(m, i)], {s})
                else:
                    missing += 1
        for s in SEEDS:
            for m, n in itertools.combinations(MODELS, 2):
                if (m, s) in top and (n, s) in top and fails(m, i, top[(m, s)]) and fails(n, i, top[(n, s)]):
                    add("between", i, f"s{s}", m, top[(m, s)], n, top[(n, s)])
        for m in MODELS:
            for s, s2 in itertools.combinations(SEEDS, 2):
                if (m, s) in top and (m, s2) in top and fails(m, i, top[(m, s)]) and fails(m, i, top[(m, s2)]):
                    add("within", i, f"s{s}-s{s2}", m, top[(m, s)], m, top[(m, s2)])
        for m, n in itertools.combinations(MODELS, 2):
            if not (fails(m, i, top[(m, 1)]) and fails(n, i, top[(n, 1)])):
                continue
            for o, (real, dec) in enumerate(((m, n), (n, m))):
                for nk, null in enumerate(("rigid", "c2") if meta[i][1] else ("rigid",)):
                    for k in range(N_DECOY):
                        add(f"chance_{null}", i, f"{m}-{n}:o{o}:k{k}", real, top[(real, 1)], dec, top[(dec, 1)],
                            null=null, rng=[SEED, len(jobs), o, nk, k])
    return jobs, missing


def boot_rates(rowsets, diffs, rng):
    """Rates with entry-bootstrap CIs; rowsets: name -> list of (entry, agree). Same draws for all."""
    entries = sorted({e for rs in rowsets.values() for e, _ in rs})
    ix = {e: j for j, e in enumerate(entries)}
    S, N = {}, {}
    for name, rs in rowsets.items():
        S[name], N[name] = np.zeros(len(entries)), np.zeros(len(entries))
        for e, a in rs:
            S[name][ix[e]] += a
            N[name][ix[e]] += 1
    W = rng.multinomial(len(entries), np.full(len(entries), 1 / len(entries)), size=N_BOOT)
    draws = {name: (W @ S[name]) / np.maximum(W @ N[name], 1e-12) for name in rowsets}
    out = {}
    for name in rowsets:
        lo, hi = np.percentile(draws[name], [2.5, 97.5])
        out[name] = {"k": int(S[name].sum()), "n": int(N[name].sum()), "est": float(S[name].sum() / N[name].sum()),
                     "lo": float(lo), "hi": float(hi)}
    for a, b in diffs:
        d = draws[a] - draws[b]
        lo, hi = np.percentile(d, [2.5, 97.5])
        out[f"{a} - {b}"] = {"est": out[a]["est"] - out[b]["est"], "lo": float(lo), "hi": float(hi)}
    return out


def main():
    global TMP
    prep, scores, out = sys.argv[1:4]
    n_proc = int(sys.argv[4]) if len(sys.argv) > 4 else 32
    os.makedirs(out, exist_ok=True)
    TMP = os.path.join(out, "tmp_decoys")
    os.makedirs(TMP, exist_ok=True)
    jobs, missing = build(prep, scores)
    print(f"{len(jobs)} jobs; {missing} model-seed-interface combinations missing; "
          + str({k: sum(j['kind'] == k for j in jobs) for k in sorted({j['kind'] for j in jobs})}), flush=True)
    with Pool(n_proc) as pool:
        rows = list(pool.imap(run, jobs, chunksize=8))
    fields = ["kind", "iface", "entry", "homo", "tag", "model_x", "x", "model_y", "y", "dockq_xy", "dockq_yx", "A",
              "error"]
    with open(os.path.join(out, "same_way_pairs.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    errs = {k: sum(1 for r in rows if r["kind"] == k and r["error"]) for k in sorted({r["kind"] for r in rows})}
    print("errors:", errs, flush=True)

    ok = [r for r in rows if not r["error"]]
    agree = lambda r: float(float(r["A"]) >= AGREE)
    b1 = [r for r in ok if r["kind"] == "between" and r["tag"] == "s1"]
    # reproduction gate: the paper's 15 of 93, and A values equal to the shipped A5 table
    a5 = {}
    for r in csv.DictReader(open(os.path.join(scores, "dockq_A5.csv"))):
        a5[(r["iface"], r["model_x"], r["model_y"])] = 0.0 if r["error"] else float(r["dockq"])
    dev = max(abs(float(r["A"]) - (a5[(r["iface"], r["model_x"], r["model_y"])]
                                   + a5[(r["iface"], r["model_y"], r["model_x"])]) / 2) for r in b1)
    k1 = int(sum(agree(r) for r in b1))
    assert (k1, len(b1)) == (15, 93) and dev < 1e-3, (k1, len(b1), dev)
    print(f"reproduction OK: {k1}/{len(b1)}, max |A - A5| = {dev:.5f}", flush=True)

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
    res = {"n_jobs": len(jobs), "missing": missing, "errors": errs,
           "rates": boot_rates({k: [(r["entry"], agree(r)) for r in v] for k, v in sets.items()}, diffs,
                               np.random.default_rng(SEED))}
    res["mean_A"] = {k: float(np.mean([float(r["A"]) for r in v])) for k, v in sets.items() if v}
    with open(os.path.join(out, "same_way.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    for k, v in res["rates"].items():
        extra = f" ({v['k']}/{v['n']})" if "k" in v else ""
        print(f"{k}: {v['est']:.3f} [{v['lo']:.3f}, {v['hi']:.3f}]{extra}")
    print("mean A:", {k: round(v, 3) for k, v in res["mean_A"].items()})


if __name__ == "__main__":
    main()
