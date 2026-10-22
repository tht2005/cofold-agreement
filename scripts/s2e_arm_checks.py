"""E+ analysis steps 2-3 (A8): familiar against novel for E2's delta1, and the size-matched check.

Rules, fixed on 22 Oct before any matched or between-arm number was computed:
  delta1 = AUROC(ipTM+A) - AUROC(ipTM) exactly as in s2_endpoints.py: pooled model-target pairs, success DockQ >= 0.23,
           ipTM+A = mean of the two ranks, ranks taken within the set analysed.
  Check A  delta1(novel) - delta1(familiar) for all / hetero / homo; 95% percentile CI from 10,000 bootstrap draws,
           each arm resampled over its own PDB entries, independently (seed 20261020). Also reported: the same
           difference for AUROC(ipTM) and AUROC(A).
  Check B  size = protein residues (CA atoms) of the prepared whole-assembly prediction (B2, seed 1, sample 0), the
           same measure in both arms. Within each kind, 1:1 nearest-neighbour matching on log(size), without
           replacement, greedy smallest gap first, caliper 0.2. Check A is then run on the matched interfaces.
  Ligands  a core run "had ligands" if its raw B2 seed-1 sample-0 file has a non-water HETATM residue. Check A is
           repeated with the core arm cut to runs without ligands (E+ omitted ligands).
Usage: python -I s2e_arm_checks.py <core_prep> <core_scores> <s2_targets.csv> <novelty_labels.csv>
                                   <fam_prep> <fam_scores> <familiar_targets.csv> <novelty_familiar.csv> <out_json>
                                   [<entry_features.csv>]
With entry_features.csv (from s2e_entry_features.py), size and ligands are read from it instead of the structure files.
"""
import glob
import importlib.util
import json
import os
import sys

import numpy as np
from scipy.stats import rankdata

spec = importlib.util.spec_from_file_location("ep", os.path.join(os.path.dirname(os.path.abspath(__file__)), "s2_endpoints.py"))
ep = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ep)
MODELS, N_BOOT, SUCCESS, CALIPER = ep.MODELS, ep.N_BOOT, 0.23, 0.2


def size(prep, entry):
    with open(os.path.join(prep, "pred", "B2", entry, "s1_0.pdb")) as fh:
        return sum(1 for l in fh if l.startswith("ATOM") and l[12:16] == " CA ")


def had_ligands(run_dir, entry):
    f = glob.glob(os.path.join(run_dir, f"{entry}_seed_1_sample_0.pdb"))
    with open(f[0]) as fh:
        return any(l.startswith("HETATM") and l[17:20].strip() not in ("HOH", "WAT") for l in fh)


def arm(prep, scores, targets, novelty, feats=None):
    rows = list(ep.load(prep, scores, targets, novelty, 5).values())
    for r in rows:
        r["size"] = int(feats[r["entry"]]["size"]) if feats else size(prep, r["entry"])
        for m in MODELS:
            r[f"y_{m}"] = int(r[f"q_{m}"] >= SUCCESS)
    return rows


def prepared(T):
    """Pooled pairs of T with scores ranked within T, plus the pair indices of each entry (for resampling)."""
    P = [(k, m) for k in range(len(T)) for m in MODELS]
    y = np.array([T[k][f"y_{m}"] for k, m in P])
    S = {s: np.array([T[k][f"{s}_{m}"] for k, m in P], float) for s in ("iptm", "A")}
    pr = {s: rankdata(v) / len(v) for s, v in S.items()}
    S["iptm+A"] = (pr["iptm"] + pr["A"]) / 2
    groups = {}
    for j, (k, m) in enumerate(P):
        groups.setdefault(T[k]["entry"], []).append(j)
    return y, S, [np.array(g) for g in groups.values()]


STATS = {"delta1": lambda y, S, ix: ep.auroc(y[ix], S["iptm+A"][ix]) - ep.auroc(y[ix], S["iptm"][ix]),
         "auroc_iptm": lambda y, S, ix: ep.auroc(y[ix], S["iptm"][ix]),
         "auroc_A": lambda y, S, ix: ep.auroc(y[ix], S["A"][ix])}


def compare(nov, fam, rng):
    """Each statistic per arm, and novel - familiar, with independent entry-level bootstraps of the two arms."""
    a, b = prepared(nov), prepared(fam)
    out = {"n_novel": len(nov), "n_familiar": len(fam),
           "median_size_novel": float(np.median([r["size"] for r in nov])),
           "median_size_familiar": float(np.median([r["size"] for r in fam]))}
    draws = {s: [] for s in STATS}
    for _ in range(N_BOOT):
        ia = np.concatenate([a[2][j] for j in rng.integers(0, len(a[2]), len(a[2]))])
        ib = np.concatenate([b[2][j] for j in rng.integers(0, len(b[2]), len(b[2]))])
        for s, f in STATS.items():
            draws[s].append((f(a[0], a[1], ia), f(b[0], b[1], ib)))
    for s, f in STATS.items():
        d = np.array(draws[s], float)
        pa, pb = f(a[0], a[1], np.arange(len(a[0]))), f(b[0], b[1], np.arange(len(b[0])))
        q = lambda v: [float(x) for x in np.nanpercentile(v, [2.5, 97.5])]
        out[s] = {"novel": [float(pa)] + q(d[:, 0]), "familiar": [float(pb)] + q(d[:, 1]),
                  "novel_minus_familiar": [float(pa - pb)] + q(d[:, 0] - d[:, 1])}
    return out


def match(nov, fam):
    """Greedy 1:1 nearest-neighbour pairs on log(size), smallest gap first, within the caliper."""
    gaps = sorted((abs(np.log(n["size"]) - np.log(f["size"])), i, j)
                  for i, n in enumerate(nov) for j, f in enumerate(fam))
    used_n, used_f, pairs = set(), set(), []
    for g, i, j in gaps:
        if g > CALIPER:
            break
        if i not in used_n and j not in used_f:
            used_n.add(i), used_f.add(j), pairs.append((i, j))
    return [nov[i] for i, _ in pairs], [fam[j] for _, j in pairs]


def main():
    cp, cs, ct, cn, fp, fs, ft, fn, out_json = sys.argv[1:10]
    feats = {"core": None, "familiar": None}
    if len(sys.argv) > 10:
        for r in ep.csv.DictReader(open(sys.argv[10])):
            feats[r["arm"]] = {**(feats[r["arm"]] or {}), r["entry"]: r}
    core, fam = arm(cp, cs, ct, cn, feats["core"]), arm(fp, fs, ft, fn, feats["familiar"])
    runs = {r["pdb_id"]: r["run_B2"] for r in ep.csv.DictReader(open(ct))}
    for r in core:
        r["ligands"] = (feats["core"][r["entry"]]["ligands"] == "1" if feats["core"]
                        else had_ligands(runs[r["entry"]], r["entry"]))
    n_lig = len({r["entry"] for r in core if r["ligands"]})
    res = {"rules": __doc__.split("Usage:")[0].strip(),
           "core_entries_with_ligands": f"{n_lig} of {len({r['entry'] for r in core})}"}
    rng = np.random.default_rng(20261020)
    kinds = {"all": lambda r: True, "hetero": lambda r: r["kind"] == "hetero", "homo": lambda r: r["kind"] == "homo"}
    res["A_unmatched"] = {k: compare([r for r in core if f(r)], [r for r in fam if f(r)], rng) for k, f in kinds.items()}
    matched = {k: match([r for r in core if r["kind"] == k], [r for r in fam if r["kind"] == k]) for k in ("hetero", "homo")}
    matched["all"] = (matched["hetero"][0] + matched["homo"][0], matched["hetero"][1] + matched["homo"][1])
    res["B_size_matched"] = {k: compare(*matched[k], rng) for k in ("all", "hetero", "homo")}
    res["ligand_free_core"] = {k: compare([r for r in core if f(r) and not r["ligands"]], [r for r in fam if f(r)], rng)
                               for k, f in kinds.items()}
    with open(out_json, "w") as fh:
        json.dump(res, fh, indent=1)
    fmt = lambda v: f"{v[0]:+.3f} [{v[1]:+.3f}, {v[2]:+.3f}]"
    print("core entries with ligands:", res["core_entries_with_ligands"])
    for sec in ("A_unmatched", "B_size_matched", "ligand_free_core"):
        for k, v in res[sec].items():
            print(f"{sec:16s} {k:6s} n {v['n_novel']:3d}/{v['n_familiar']:3d}  median size "
                  f"{v['median_size_novel']:.0f}/{v['median_size_familiar']:.0f}")
            for s in STATS:
                print(f"    {s:10s} novel {fmt(v[s]['novel'])}  familiar {fmt(v[s]['familiar'])}  "
                      f"novel-familiar {fmt(v[s]['novel_minus_familiar'])}")


if __name__ == "__main__":
    main()
