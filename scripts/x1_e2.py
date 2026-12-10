"""X1 line (e2) = proposed fact line X1-12b: one other model against one second run of the same model.

Defined by the user on 2026-12-05 after the first numbers of X1 were seen (log 2026-12-05, "X1-12b"); line (e) of
the X1 rule (X1-12, "two other models against one second run") stays as ruled and is not recomputed here.

  per model m: for each other model n, AUROC of A_mn over m's 434 seed-1 top-1s; the mean of the two AUROCs,
               minus the AUROC of the agreement with m's own seed-2 top-1 (symmetric DockQ, as A_mn).
  pooled:      assignment 1 pairs B2 with C1, C1 with P1, P1 with B2; assignment 2 the reverse (B2 with P1,
               C1 with B2, P1 with C1). Pooled AUROC over the 1,302 seed-1 top-1s for each assignment; their
               mean minus the pooled AUROC of the seed-2 signal.
  intervals:   95% percentile bootstrap over PDB entries, 10,000 draws (s2_extra_checks.ci), seed 20261022, as
               line (e); every statistic of one line is computed on the same draws.

Inputs (the X1 output folder): ep/per_target_s1_all_all.csv (y_m, A_mn), agree5.json and tops.json (the
seed-2 signal, as x1_lines.within_agree). Usage: python -I x1_e2.py <rel_dir> <x1_out> <x1_lines_dir>
"""
import json
import sys

import numpy as np

rel, out, x1dir = sys.argv[1:4]
sys.path.insert(0, rel)
sys.path.insert(0, x1dir)
import s2_extra_checks as X  # noqa: E402
import x1_lines as L  # noqa: E402

M3 = L.M3
SEED = 20261022
assert X.N_BOOT == 10_000


def a_mn(r, m, n):
    k = "".join(sorted((m, n), key=M3.index))
    return float(r[f"A_{k}"])


T = L.load_T(X, f"{out}/ep/per_target_s1_all_all.csv")
agree, tops = json.load(open(f"{out}/agree5.json")), json.load(open(f"{out}/tops.json"))
assert len(T) == 434
P = [(k, m) for k in range(len(T)) for m in M3]
y = np.array([T[k][f"y_{m}"] for k, m in P])
sw = np.array([L.within_agree(agree, tops, T[k]["iface"], m) for k, m in P], float)
others = {m: [n for n in M3 if n != m] for m in M3}
# signal with each single other model, by position of that model in others[m]
s_n = {j: np.array([a_mn(T[k], m, others[m][j]) for k, m in P], float) for j in (0, 1)}
A1 = {"B2": "C1", "C1": "P1", "P1": "B2"}
A2 = {m: n for n, m in A1.items()}  # reverse: B2 with P1, C1 with B2, P1 with C1
s_a1 = np.array([a_mn(T[k], m, A1[m]) for k, m in P], float)
s_a2 = np.array([a_mn(T[k], m, A2[m]) for k, m in P], float)
# check: the mean of the two single-model signals is A_m of the release table
s_am = np.array([float(T[k][f"A_{m}"]) for k, m in P])
chk_am = float(np.max(np.abs((s_n[0] + s_n[1]) / 2 - s_am)))
assert chk_am < 1e-6, chk_am

entries = sorted({r["entry"] for r in T})
pg = {e: np.array([j for j, (k, _) in enumerate(P) if T[k]["entry"] == e]) for e in entries}


def ci(fn, groups):
    return X.ci(fn, groups, np.random.default_rng(SEED))


au = X.auroc
res = {"definition": __doc__.strip().split("\n\n")[1], "check_max_abs_mean_single_minus_A_m": chk_am,
       "n_top1": len(P), "n_entries": len(entries)}
res["pooled"] = {
    "auroc_assignment_1": ci(lambda ix: au(y[ix], s_a1[ix]), pg),
    "auroc_assignment_2": ci(lambda ix: au(y[ix], s_a2[ix]), pg),
    "auroc_one_other_model_mean": ci(lambda ix: (au(y[ix], s_a1[ix]) + au(y[ix], s_a2[ix])) / 2, pg),
    "auroc_second_seed": ci(lambda ix: au(y[ix], sw[ix]), pg),
    "one_other_model_minus_second_seed": ci(
        lambda ix: (au(y[ix], s_a1[ix]) + au(y[ix], s_a2[ix])) / 2 - au(y[ix], sw[ix]), pg),
    "assignment_1": A1, "assignment_2": A2}
for m in M3:
    ix_m = np.array([j for j, (k, mm) in enumerate(P) if mm == m])
    gm = {en: np.intersect1d(v, ix_m) for en, v in pg.items()}
    d = {f"auroc_with_{others[m][j]}": ci(lambda ix, j=j: au(y[ix], s_n[j][ix]), gm) for j in (0, 1)}
    d["auroc_one_other_model_mean"] = ci(lambda ix: (au(y[ix], s_n[0][ix]) + au(y[ix], s_n[1][ix])) / 2, gm)
    d["auroc_second_seed"] = ci(lambda ix: au(y[ix], sw[ix]), gm)
    d["one_other_model_minus_second_seed"] = ci(
        lambda ix: (au(y[ix], s_n[0][ix]) + au(y[ix], s_n[1][ix])) / 2 - au(y[ix], sw[ix]), gm)
    res[m] = d


def grade(c):
    lo, hi = c["lo"], c["hi"]
    return "a second model beats a second run" if lo > 0 else (
        "a second run beats a second model" if hi < 0 else "no difference shown")


res["grade"] = {k: grade(res[k]["one_other_model_minus_second_seed"]) for k in ("pooled",) + M3}
with open(f"{out}/extra_e2.json", "w") as fh:
    json.dump(res, fh, indent=1)
print(json.dumps(res, indent=1))
