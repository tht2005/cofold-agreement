"""Holm's adjustment over the differences reported in the paper's Results, from recorded bootstrap draws.

Each row of <family.csv> is one difference (null 0): its id, the script that computes it (`script`, as the recorder
names it), its interval and how precisely the paper prints it (`scale` 1: three decimals; 100: points with one
decimal; `exact`: the bounds are the computing script's own full-precision output, for differences the paper
summarises without printing). A recorded interval matches a row when it comes from that script and both bounds round
to the row's bounds. Records of one interval computed more than once (same bounds and counts) count once; a row that
matches no record, or matches records with different counts, is an error, and nothing is adjusted.
p-value, two-sided: p = min(1, 2 * min(#draws <= 0, #draws >= 0) / #draws), from the recorder's counts.
Holm at family-wise 0.05: sort by p; the k-th smallest is rejected if p <= 0.05 / (m - k + 1) and every smaller p was.
A p-value within a factor of 2 of its threshold is recomputed with 100,000 draws (N_BOOT = 100_000 in s2_endpoints.py
and s2_extra_checks.py, which the other scripts import); a draw whose statistic is undefined (NaN) is left out of the
interval and of the counts, so such a row can have a little under 100,000 draws. With --from-counts, rows already recomputed are not listed again for a recheck.
Writes <out_dir>/holm.csv and <out_dir>/holm.txt.
Usage: python -I s2_holm_match.py <family.csv> <records_dir> [<records_dir> ...] <out_dir>
       python -I s2_holm_match.py --from-counts <holm.csv> <out_dir>   (redo p-values and Holm from shipped counts)
"""
import csv
import glob
import json
import os
import sys

ALPHA = 0.05


def holm(rows, out):
    m = len(rows)
    for r in rows:
        r["p"] = min(1.0, 2 * min(int(r["le0"]), int(r["ge0"])) / int(r["n_draws"]))
    order = sorted(rows, key=lambda r: (r["p"], r["id"]))
    still = True
    for k, r in enumerate(order, 1):
        r["holm_rank"], r["holm_threshold"] = k, ALPHA / (m - k + 1)
        still = still and r["p"] <= r["holm_threshold"]
        r["holm_reject"] = int(still)
        r["near_threshold"] = int(r["holm_threshold"] / 2 <= r["p"] <= 2 * r["holm_threshold"])
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "holm.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(order[0]))
        w.writeheader()
        w.writerows(order)
    det = lambda r: int(r["detectable_as_written"])
    lost = [r["id"] for r in order if det(r) and not r["holm_reject"]]
    gained = [r["id"] for r in order if not det(r) and r["holm_reject"]]
    near = [r["id"] for r in order if r["near_threshold"]]
    todo = [i for i in near if int(next(r for r in order if r["id"] == i)["n_draws"]) < 99_000]
    lines = [f"m = {m}; detectable as written: {sum(det(r) for r in order)}; rejected by Holm at {ALPHA}: "
             f"{sum(r['holm_reject'] for r in order)}",
             f"detectable as written but not after Holm: {', '.join(lost) or 'none'}",
             f"not detectable as written but rejected by Holm: {', '.join(gained) or 'none'}",
             f"within a factor of 2 of the Holm threshold: {', '.join(near) or 'none'}; of these, with fewer than "
             f"99,000 draws (recheck with 100,000): {', '.join(todo) or 'none'}"]
    lines += [f"{r['holm_rank']:2d} {r['id']} p={r['p']:.4f} threshold={r['holm_threshold']:.5f} "
              f"reject={r['holm_reject']} detectable_as_written={det(r)} [{float(r['lo']):.4f}, {float(r['hi']):.4f}] "
              f"n={r['n_draws']} {r['script']}" for r in order]
    with open(os.path.join(out, "holm.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines[:4]))


def bounds_match(row, rec):
    if row["scale"] == "exact":
        return abs(rec["lo"] - float(row["lo"])) < 1e-9 and abs(rec["hi"] - float(row["hi"])) < 1e-9
    scale = float(row["scale"])
    tol = (0.05 if scale == 100 else 0.0005) + 1e-12
    return abs(rec["lo"] * scale - float(row["lo"])) <= tol and abs(rec["hi"] * scale - float(row["hi"])) <= tol


def main():
    if sys.argv[1] == "--from-counts":
        rows = [{k: r[k] for k in ("id", "script", "est", "lo", "hi", "n_draws", "le0", "ge0", "detectable_as_written")}
                for r in csv.DictReader(open(sys.argv[2]))]
        holm(rows, sys.argv[3])
        return
    family, rec_dirs, out = sys.argv[1], sys.argv[2:-1], sys.argv[-1]
    recs = [json.loads(l) for d in rec_dirs for f in sorted(glob.glob(os.path.join(d, "*.jsonl"))) for l in open(f)]
    rows, errors = [], []
    for row in csv.DictReader(open(family)):
        hits = [r for r in recs if r["script"] == row["script"] and bounds_match(row, r)]
        keys = {(round(r["lo"], 12), round(r["hi"], 12), r["n"], r["le0"], r["ge0"]) for r in hits}
        if len(keys) != 1:
            errors.append(f"{row['id']}: {len(hits)} records, {len(keys)} distinct")
            continue
        lo, hi, n, le0, ge0 = keys.pop()
        rows.append({"id": row["id"], "script": row["script"], "est": row["est"], "lo": lo, "hi": hi, "n_draws": n,
                     "le0": le0, "ge0": ge0, "detectable_as_written": row["detectable_as_written"]})
    if errors:
        sys.exit("matching failed, nothing adjusted:\n  " + "\n  ".join(errors))
    holm(rows, out)


if __name__ == "__main__":
    main()
