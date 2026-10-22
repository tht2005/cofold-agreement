"""DockQ v2 scoring for S2: against the native, within a model and between models.

Job kinds (x -> y means x is scored with y as the reference):
  nat    every prediction (3 models x 25) -> native; optimal chain mapping over all model chains.
         Also the C-alpha RMSD and coverage of each mapped chain (for the G1 self-template screen).
  C5     top-1 of seed 1 <-> each other seed-1 sample, on the predicted interfaces.
  C25    top-1 of seeds 1-5 <-> each other of the 25 samples (robustness check only).
  A5     top-1 of model m <-> top-1 of model n, on the predicted interfaces.
  A25    the same with the 25-sample top-1s (robustness check only).
Top-1 is the highest ranking_score (ties: lowest seed, then sample).

Usage: python -I s2_score_dockq.py <prep_dir> <out_dir> [n_proc] [kinds]
Writes <out_dir>/dockq_<kind>.csv. A failed job is written with its error, never dropped.
"""
import csv
import itertools
import logging
import os
import sys
from multiprocessing import Pool

import gemmi
from DockQ.DockQ import (get_all_chain_maps, group_chains, load_PDB,
                         run_on_all_native_interfaces)

logging.disable(logging.CRITICAL)  # DockQ logs and exits on unmatched chains; we retry instead
MODELS = ("B2", "C1", "P1")
FIELDS = ["kind", "iface", "model_x", "x", "model_y", "y", "dockq", "fnat", "irmsd", "lrmsd",
          "mapping", "n_maps", "mismatch_allowed", "ca_rmsd_A", "ca_cov_A", "ca_rmsd_B", "ca_cov_B", "error"]


def dockq_best(model_path, native_path):
    """Best DockQ over all chain maps, as DockQ's own main() picks it (max total DockQ)."""
    model, native = load_PDB(model_path), load_PDB(native_path)
    mch, nch = [c.id for c in model], [c.id for c in native]
    clusters = None
    for allowed in (0, 20):
        try:
            clusters, reverse = group_chains(model, native, mch, nch, allowed)
            break
        except SystemExit:
            continue
    if clusters is None:
        raise RuntimeError("no model chain matches a native chain")
    best, n_maps = (-1.0, None, None), 0
    for cmap in get_all_chain_maps(clusters, {}, reverse, mch, nch):
        n_maps += 1
        res, total = run_on_all_native_interfaces(model, native, chain_map=cmap)
        if res and total > best[0]:
            best = (total, res, cmap)
    if best[1] is None:
        raise RuntimeError("no native interface")
    info = best[1]["AB"] if "AB" in best[1] else next(iter(best[1].values()))
    return info, best[2], n_maps, allowed


def ca_fit(model_path, native_path, cmap):
    """C-alpha RMSD after superposition (sequence-aligned), and coverage of native residues."""
    mod, nat = gemmi.read_structure(model_path), gemmi.read_structure(native_path)
    for st in (mod, nat):
        st.setup_entities()
    out = {}
    for nc in ("A", "B"):
        np_ = nat[0][nc].get_polymer()
        mp = mod[0][cmap[nc]].get_polymer()
        sup = gemmi.calculate_superposition(np_, mp, gemmi.PolymerType.PeptideL, gemmi.SupSelect.CaP)
        n_ca = sum(1 for r in np_ if r.find_atom("CA", "*"))
        out[f"ca_rmsd_{nc}"] = f"{sup.rmsd:.3f}"
        out[f"ca_cov_{nc}"] = f"{sup.count / max(1, n_ca):.3f}"
    return out


def run_job(job):
    kind, iface, mx, x, my, y, xpath, ypath = job
    row = {"kind": kind, "iface": iface, "model_x": mx, "x": x, "model_y": my, "y": y}
    try:
        info, cmap, n_maps, allowed = dockq_best(xpath, ypath)
        row.update({"dockq": f"{info['DockQ']:.4f}", "fnat": f"{info['fnat']:.4f}",
                    "irmsd": f"{info['iRMSD']:.3f}", "lrmsd": f"{info['LRMSD']:.3f}",
                    "mapping": ";".join(f"{k}>{v}" for k, v in sorted(cmap.items())),
                    "n_maps": n_maps, "mismatch_allowed": allowed, "error": ""})
        if kind == "nat":
            row.update(ca_fit(xpath, ypath, cmap))
    except Exception as e:  # recorded, never silently dropped
        row["error"] = f"{type(e).__name__}: {e}"[:200]
    return row


def top1(preds, seeds):
    cand = [p for p in preds if int(p["seed"]) in seeds]
    return max(cand, key=lambda p: (float(p["ranking_score"]), -int(p["seed"]), -int(p["sample"])))


def sid(p):
    return f"s{p['seed']}_{p['sample']}"


def build_jobs(prep, kinds):
    preds = list(csv.DictReader(open(os.path.join(prep, "predictions.csv"))))
    by = {}
    for p in preds:
        by.setdefault((p["model"], p["iface"]), []).append(p)
    ifaces = sorted({p["iface"] for p in preds})
    pair = lambda m, i, p: os.path.join(prep, "pred", m, i, f"{sid(p)}_pair.pdb")
    jobs = {k: [] for k in kinds}
    for i in ifaces:
        top = {}
        for m in MODELS:
            ps = by[(m, i)]
            top[(m, 5)], top[(m, 25)] = top1(ps, {1}), top1(ps, set(range(1, 6)))
            if "nat" in kinds:
                for p in ps:
                    jobs["nat"].append(("nat", i, m, sid(p), "native", "native",
                                        os.path.join(prep, "pred", m, p["pdb_id"], f"{sid(p)}.pdb"),
                                        os.path.join(prep, "native", f"{i}.pdb")))
            for kname, K, seeds in (("C5", 5, {1}), ("C25", 25, set(range(1, 6)))):
                if kname not in kinds:
                    continue
                t = top[(m, K)]
                for p in ps:
                    if int(p["seed"]) in seeds and p is not t:
                        jobs[kname].append((kname, i, m, sid(t), m, sid(p), pair(m, i, t), pair(m, i, p)))
                        jobs[kname].append((kname, i, m, sid(p), m, sid(t), pair(m, i, p), pair(m, i, t)))
        for kname, K in (("A5", 5), ("A25", 25)):
            if kname not in kinds:
                continue
            for m, n in itertools.permutations(MODELS, 2):
                tm, tn = top[(m, K)], top[(n, K)]
                jobs[kname].append((kname, i, m, sid(tm), n, sid(tn), pair(m, i, tm), pair(n, i, tn)))
    return jobs


def main():
    prep, out = sys.argv[1:3]
    n_proc = int(sys.argv[3]) if len(sys.argv) > 3 else 16
    kinds = sys.argv[4].split(",") if len(sys.argv) > 4 else ["nat", "C5", "A5", "C25", "A25"]
    os.makedirs(out, exist_ok=True)
    jobs = build_jobs(prep, kinds)
    with Pool(n_proc) as pool:
        for kname in kinds:
            rows = list(pool.imap(run_job, jobs[kname], chunksize=4))
            with open(os.path.join(out, f"dockq_{kname}.csv"), "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=FIELDS)
                w.writeheader()
                w.writerows(rows)
            n_err = sum(1 for r in rows if r["error"])
            n_mm = sum(1 for r in rows if str(r.get("mismatch_allowed")) == "20")
            print(f"{kname}: {len(rows)} jobs, {n_err} errors, {n_mm} needed mismatches allowed", flush=True)


if __name__ == "__main__":
    main()
