"""Same wrong answer with any chain copy: do two wrong top-1s disagree only because each model's predicted interface
uses a different copy of a homomer chain?

score: for each seed's pairwise joint failures (both top-1s wrong), copy-invariant agreement A* is the larger of
       model m's predicted pair against every candidate chain pair of model n's whole top-1 assembly that has at least
       one heavy-atom contact within 5 A, and the reverse. Candidate pairs follow s2_prep_structures.py (chains at least
       90% identical to the target proteins, amino acids only; for a homomer every pair of matching chains); scores
       are symmetric DockQ by s2_score_dockq.py. In joint failures with one candidate pair on each side, A* equals the
       shipped top-1 agreement (checked). Writes <out_dir>/copyinv.csv.
count: from copyinv.csv, per seed, the joint failures whose top-1s agree (DockQ >= 0.23) and those that agree with
       any chain copy (the paper's 17% at seed 1: 16 of 93); writes <out_dir>/copyinv.txt.

usage:
  python -I s2_copyinv.py score <prep_dir> <scores_dir> <per_seed_scores_dir> <s2_targets.csv> <out_dir> [n_proc]
  python -I s2_copyinv.py count <copyinv.csv> <out_dir>
"""
import collections
import csv
import itertools
import os
import sys
import tempfile
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)  # -I leaves the script dir out; the release modules live here

MODELS = ("B2", "C1", "P1")
SEEDS = (1, 2, 3, 4, 5)
THR = 0.23


def candidates(whole_pdb, seq1, seq2, tmpdir, tag):
    """Write every candidate chain pair with at least one heavy-atom contact within 5 A; return the paths."""
    import gemmi
    from scipy.spatial import cKDTree
    import s2_prep_structures as PREP
    st = gemmi.read_structure(whole_pdb)
    chains = [(ch.name, list(ch)) for ch in st[0]]
    seqs = {n: gemmi.one_letter_code([r.name for r in res]) for n, res in chains}
    side1 = [n for n in seqs if PREP.seq_identity(seqs[n], seq1) >= PREP.SEQ_ID_MIN]
    side2 = [n for n in seqs if PREP.seq_identity(seqs[n], seq2) >= PREP.SEQ_ID_MIN]
    if seq1 == seq2:
        pairs = [(a, b) for i, a in enumerate(side1) for b in side1[i + 1:]]
    else:
        pairs = [(a, b) for a in side1 for b in side2 if a != b]
    by_name = dict(chains)
    trees = {n: cKDTree(PREP.heavy_xyz(res)) for n, res in chains}
    out = []
    for a, b in pairs:
        if trees[a].count_neighbors(trees[b], PREP.CONTACT_A) == 0:
            continue
        path = os.path.join(tmpdir, f"{tag}_{a}{b}.pdb")
        PREP.write_chains([("A", by_name[a]), ("B", by_name[b])], path)
        out.append(path)
    return out, len(pairs)


def sym(x, y):
    import s2_score_dockq as SD
    v = lambda r: 0.0 if r["error"] else float(r["dockq"])
    return 0.5 * (v(SD.run_job(("X", "", "", "", "", "", x, y))) + v(SD.run_job(("X", "", "", "", "", "", y, x))))


def cell_job(job):
    (sd, i, m, n, tm, tn, pm, pn, wm, wn, seq1, seq2, a_ship, tmproot) = job
    with tempfile.TemporaryDirectory(dir=tmproot) as td:
        cm, nm = candidates(wm, seq1, seq2, td, "m")
        cn, nn = candidates(wn, seq1, seq2, td, "n")
        vals = [sym(pm, c) for c in cn] + [sym(c, pn) for c in cm]
        a_pair = sym(pm, pn)
    return {"seed": sd, "iface": i, "pair": f"{m}-{n}", "top_m": tm, "top_n": tn, "A_top1": f"{a_ship:.6f}",
            "A_any_copy": f"{max(vals + [a_pair]):.6f}", "cand_m": nm, "cand_n": nn,
            "contact_cand_m": len(cm), "contact_cand_n": len(cn), "check": f"{abs(a_pair - a_ship):.1e}"}


def score(prep, scores, per_seed, targets, out, n_proc):
    os.makedirs(out, exist_ok=True)
    tmproot = os.environ.get("TMPDIR") or out
    by = collections.defaultdict(list)
    for p in csv.DictReader(open(os.path.join(prep, "predictions.csv"))):
        by[(p["model"], p["iface"], int(p["seed"]))].append(p)
    sid = lambda p: f"s{p['seed']}_{p['sample']}"
    top = {k: max(v, key=lambda p: (float(p["ranking_score"]), -int(p["sample"]))) for k, v in by.items()}
    nat = {(r["model_x"], r["iface"], r["x"]): float(r["dockq"])
           for r in csv.DictReader(open(os.path.join(scores, "dockq_nat.csv")))}
    tg = {f"{r['pdb_id']}_{r['chain_1']}_{r['chain_2']}": r for r in csv.DictReader(open(targets))}
    A = {}
    for sd in SEEDS:
        for r in csv.DictReader(open(os.path.join(per_seed, f"dockq_A5_s{sd}.csv"))):
            A[(sd, r["iface"], r["model_x"], r["x"], r["model_y"], r["y"])] = 0.0 if r["error"] else float(r["dockq"])
    jobs = []
    for sd in SEEDS:
        for i in sorted(tg):
            e = tg[i]["pdb_id"]
            for m, n in itertools.combinations(MODELS, 2):
                tm, tn = top[(m, i, sd)], top[(n, i, sd)]
                if nat[(m, i, sid(tm))] >= THR or nat[(n, i, sid(tn))] >= THR:
                    continue
                a_ship = 0.5 * (A[(sd, i, m, sid(tm), n, sid(tn))] + A[(sd, i, n, sid(tn), m, sid(tm))])
                pair = lambda mm, p: os.path.join(prep, "pred", mm, i, f"{sid(p)}_pair.pdb")
                whole = lambda mm, p: os.path.join(prep, "pred", mm, e, f"{sid(p)}.pdb")
                jobs.append((sd, i, m, n, sid(tm), sid(tn), pair(m, tm), pair(n, tn), whole(m, tm), whole(n, tn),
                             tg[i]["seq_1"], tg[i]["seq_2"], a_ship, tmproot))
    with Pool(n_proc) as pool:
        rows = list(pool.imap(cell_job, jobs, chunksize=1))
    bad = [r for r in rows if float(r["check"]) > 1e-9
           or (r["contact_cand_m"] <= 1 and r["contact_cand_n"] <= 1 and r["A_any_copy"] != r["A_top1"])]
    if bad:
        sys.exit(f"check failed for {len(bad)} joint failures, first: {bad[0]}")
    with open(os.path.join(out, "copyinv.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} joint failures over seeds 1 to 5; checks passed")


def count(copyinv_csv, out):
    os.makedirs(out, exist_ok=True)
    rows = list(csv.DictReader(open(copyinv_csv)))
    lines = []
    for sd in SEEDS:
        rs = [r for r in rows if int(r["seed"]) == sd]
        k = sum(float(r["A_top1"]) >= THR for r in rs)
        ks = sum(float(r["A_any_copy"]) >= THR for r in rs)
        amb = sum(int(r["contact_cand_m"]) > 1 or int(r["contact_cand_n"]) > 1 for r in rs)
        flips = [f"{r['iface']} {r['pair']}" for r in rs if float(r["A_top1"]) < THR <= float(r["A_any_copy"])]
        lines.append(f"seed {sd}: {len(rs)} joint failures; top-1s agree {k}; agree with any chain copy {ks} "
                     f"({100 * ks / len(rs):.1f}%); with more than one candidate pair {amb}; changed: {', '.join(flips) or 'none'}")
    k = sum(float(r["A_top1"]) >= THR for r in rows)
    ks = sum(float(r["A_any_copy"]) >= THR for r in rows)
    lines.append(f"seeds 1 to 5: {len(rows)} joint failures; top-1s agree {k}; agree with any chain copy {ks}")
    with open(os.path.join(out, "copyinv.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    if len(sys.argv) >= 7 and sys.argv[1] == "score":
        score(*sys.argv[2:7], int(sys.argv[7]) if len(sys.argv) > 7 else 16)
    elif len(sys.argv) == 4 and sys.argv[1] == "count":
        count(sys.argv[2], sys.argv[3])
    else:
        sys.exit(__doc__)
