"""Compare every file reproduce_from_data.sh wrote with the shipped file at the same path under data/, then print the
paper's headline numbers from the recomputed files (skipped when they are not all there, as after run_from_scratch.sh).

JSON and CSV are compared value by value (numbers within a relative 1e-9, so only float noise passes); TXT line by line.
CSV rows are compared after sorting (parallel scoring writes them in any order), and run_* columns (paths to the
predictions on the machine that made the file) are ignored. All bootstraps use fixed seeds, so a match is expected
to be exact.

Usage: python -I compare_with_shipped.py <out_dir> [<data_dir>=data]
Exit status 1 if any file differs or is missing.
"""
import csv
import json
import math
import os
import sys


def same(a, b):
    if isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool):
        if math.isnan(a) or math.isnan(b):
            return math.isnan(a) and math.isnan(b)
        return abs(a - b) <= 1e-9 * max(1.0, abs(a), abs(b))
    return a == b


def num(s):
    try:
        return float(s)
    except ValueError:
        return s


def diff_json(a, b, path, out):
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b), key=str):
            if k not in a or k not in b:
                out.append(f"{path}.{k}: only in {'shipped' if k in b else 'recomputed'}")
            else:
                diff_json(a[k], b[k], f"{path}.{k}", out)
    elif isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        for i, (x, y) in enumerate(zip(a, b)):
            diff_json(x, y, f"{path}[{i}]", out)
    elif not same(a, b):
        out.append(f"{path}: recomputed {a!r} vs shipped {b!r}")


def read_csv(p):
    rows = list(csv.reader(open(p)))
    keep = [j for j, c in enumerate(rows[0]) if not c.startswith("run_")]
    rows = [[r[j] for j in keep if j < len(r)] for r in rows]
    return rows[:1] + sorted(rows[1:])


def diff_csv(p, q, out):
    a, b = read_csv(p), read_csv(q)
    if a[:1] != b[:1]:
        out.append("header differs")
    if len(a) != len(b):
        out.append(f"{len(a) - 1} rows recomputed vs {len(b) - 1} shipped")
    for i, (r, s) in enumerate(zip(a[1:], b[1:]), 2):
        for j, (x, y) in enumerate(zip(r, s)):
            if not same(num(x), num(y)):
                out.append(f"line {i}, column {a[0][j] if j < len(a[0]) else j}: {x!r} vs {y!r}")


def main():
    out_dir = sys.argv[1]
    data_dir = sys.argv[2] if len(sys.argv) > 2 else "data"
    rec = os.path.join(out_dir, "data")
    n_ok, bad = 0, 0
    for root, _, files in sorted(os.walk(rec)):
        for f in sorted(files):
            if not f.endswith((".json", ".csv", ".txt")):
                continue
            p = os.path.join(root, f)
            rel = os.path.relpath(p, rec)
            q = os.path.join(data_dir, rel)
            out = []
            if not os.path.exists(q):
                out.append("no shipped file")
            elif f.endswith(".json"):
                diff_json(json.load(open(p)), json.load(open(q)), "", out)
            elif f.endswith(".csv"):
                diff_csv(p, q, out)
            elif open(p).read().splitlines() != open(q).read().splitlines():
                out.append("text differs")
            if out:
                bad += 1
                print(f"DIFF  {rel}  ({len(out)} differences)")
                for line in out[:5]:
                    print("        " + line)
            else:
                n_ok += 1
                print(f"same  {rel}")
    print(f"\n{n_ok} files identical to the shipped ones, {bad} differ")

    heads = [os.path.join(rec, "endpoints", "endpoints_primary.json"),
             os.path.join(rec, "extra_checks_2026-10-22", "extra_checks.json"),
             os.path.join(rec, "eplus", "final_2026-10-22", "arm_checks.json")]
    if not all(os.path.exists(p) for p in heads):  # run_from_scratch.sh writes the low-homology files only
        print("Headline numbers skipped: they need the full output of reproduce_from_data.sh")
        sys.exit(1 if bad else 0)
    e, x, arm = (json.load(open(p)) for p in heads)
    ci = lambda v: f"{v['est']:+.3f} [{v['lo']:.3f}, {v['hi']:.3f}]"
    au = e["E2"]["auroc"]
    agree = sum(e["E1"][p]["n_both_fail_agree"] for p in ("B2-C1", "B2-P1", "C1-P1"))
    both = sum(e["E1"][p]["n_both_fail"] for p in ("B2-C1", "B2-P1", "C1-P1"))
    nf = arm["A_unmatched"]["all"]["delta1"]["novel_minus_familiar"]
    print("\nHeadline numbers (recomputed; paper values in brackets):")
    print(f"  interfaces / entries          {e['n_interfaces']} / {e['n_entries']}   [122 / 104]")
    print(f"  AUROC A, ipTM, C              {au['A']['est']:.3f}, {au['iptm']['est']:.3f}, {au['C']['est']:.3f}   [0.951, 0.860, 0.866]")
    print(f"  delta1                        {ci(e['E2']['delta1_iptmA_minus_iptm'])}   [+0.092 [0.053, 0.131]]")
    print(f"  delta2                        {ci(e['E2']['delta2_iptmA_minus_iptmC'])}   [+0.054 [0.021, 0.093]]")
    print(f"  joint failures that agree     {agree} of {both}   [15 of 93]")
    print(f"  medoid / max rank-ipTM / oracle success  {100 * e['E3']['medoid_max_A']['est']:.1f} / "
          f"{100 * e['E3']['max_rank_iptm']['est']:.1f} / {100 * e['E3']['oracle']['est']:.1f} %   [72.1 / 73.0 / 76.2]")
    print(f"  delta1 novel minus familiar, ligand-free control (earlier)  {nf[0]:+.3f} [{nf[1]:.3f}, {nf[2]:.3f}]")
    print(f"  AUROC other models' ipTM      {x['a_core']['auroc']['O_mean_r']['est']:.3f}   [0.868]")
    g = os.path.join(rec, "a13_checks_2026-10-23")
    if os.path.exists(os.path.join(g, "direct_contrasts.json")):
        dc = json.load(open(os.path.join(g, "direct_contrasts.json")))
        print(f"  AUROC A minus ipTM            {ci(dc['pooled_A_minus_iptm'])}   [+0.091 [0.036, 0.146]]")
        print(f"  ... Boltz-2 only              {ci(dc['B2_A_minus_iptm'])}   [+0.166 [0.069, 0.261]]")
    if os.path.exists(os.path.join(g, "ligand", "a13h_stats.json")):
        lg = json.load(open(os.path.join(g, "ligand", "a13h_stats.json")))
        print(f"  ligand reruns: delta1 pair    {ci(lg['ligand']['delta1_pair'])}   [+0.078 [0.040, 0.115]]")
        print(f"  ... pooled with bridge        {ci(lg['pooled']['delta1_pair'])}   [+0.087 [0.051, 0.124]]")
    wp = os.path.join(rec, "weakpoints_2026-10-31", "weakpoints.json")
    if os.path.exists(wp):  # post hoc, no rule written first
        w1 = json.load(open(wp))["w1"]
        print(f"  delta1 without Boltz-2        {ci(w1['pooled_without_B2']['delta1'])}   [+0.057 [0.023, 0.094]]")
    sub = os.path.join(rec, "iptm_level_2026-10-22", "check_a_subsets.txt")
    if os.path.exists(sub):  # post hoc, no rule written first
        lines = open(sub).read().splitlines()
        i = lines.index(next(s for s in lines if s.startswith("2 chains, no ligands:")))
        get = lambda key: next(s.split(key, 1)[1].strip() for s in lines[i + 1:i + 7] if key in s)
        print(f"  2 protein chains, no ligands  AUROC ipTM {get('AUROC iptm ')[:5]}, A {get('AUROC A ')[:5]}; "
              f"delta1 {get('delta1 (ipTM+A - ipTM)')}   [0.920, 0.926; +0.039 [-0.009, 0.093]]")
    fs = os.path.join(rec, "flags_seeds_2026-11-09", "flags_seeds.json")
    if os.path.exists(fs):
        fs = json.load(open(fs))
        fl, sd = fs["flags"], fs["seeds"]
        pts = lambda v: f"{100 * v['est']:+.1f} [{100 * v['lo']:.1f}, {100 * v['hi']:.1f}]"
        print(f"  flags without labels: caught  {fl['rule_caught']} of {fl['n_fail']} with {fl['rule_flags']} flags, "
              f"{fl['signals']['iptm']['caught']} by the lowest ipTM   [87 of 113 with 96; 69]")
        print(f"  ... rule minus ipTM (points)  {pts(fl['signals']['iptm']['rule_minus_signal_recall'])}   "
              f"[+15.9 [7.1, 25.6]]")
        print(f"  joint failure, two seeds / two models  {100 * sd['within_joint']['est']:.0f} / "
              f"{100 * sd['between_joint_seed1']['est']:.0f} %; difference {pts(sd['within_minus_between_seed1'])}   "
              f"[30 / 25; +4.7 [1.9, 7.9]]")
    fa = os.path.join(rec, "famlig_2026-11-10", "arm_checks.json")
    if os.path.exists(fa):  # the familiar control with ligands, the paper's
        fl_ = json.load(open(fa))
        for label, key, paper in (("delta1 novel minus familiar    ", "A_unmatched", "+0.085 [0.029, 0.142]"),
                                  ("... size-matched               ", "B_size_matched", "+0.086 [0.018, 0.153]")):
            v = fl_[key]["all"]["delta1"]["novel_minus_familiar"]
            print(f"  {label}{v[0]:+.3f} [{v[1]:.3f}, {v[2]:.3f}]   [{paper}]")
    nw = os.path.join(rec, "nowindow_2026-11-10", "decision_nowindow.json")
    if os.path.exists(nw):
        print(f"  without the 5 W = 1 interfaces: see nowindow_2026-11-10/endpoints_nowindow.txt   [+0.091 [0.051, 0.131]; +14.2 [6.4, 25.0]]")
    ps = os.path.join(rec, "per_seed_2026-11-10", "analysis", "per_seed.json")
    if os.path.exists(ps):
        per = json.load(open(ps))["per_seed"]
        d1 = [per[s]["delta1"]["est"] for s in "2345"]
        print(f"  delta1, seeds 2 to 5          {min(d1):+.3f} to {max(d1):+.3f}   [+0.093 to +0.100]")
    hm = os.path.join(rec, "holm_2026-11-11", "holm.csv")
    if os.path.exists(hm):
        rows = list(csv.DictReader(open(hm)))
        det = [r for r in rows if r["detectable_as_written"] == "1"]
        lost = [r["id"] for r in det if r["holm_reject"] != "1"]
        print(f"  Holm at 0.05 over {len(rows)} differences: {len(det) - len(lost)} of {len(det)} detectable stay so; "
              f"not: {', '.join(sorted(lost))}   [42; 31 of 35; R04, R09, R31, I08]")
    ap = os.path.join(rec, "allpairs_2026-11-11", "allpairs.json")
    if os.path.exists(ap):
        w = json.load(open(ap))["wrong_pairs_seed1_joint_failures"]
        print(f"  seed-1 joint failures, their wrong sample pairs that agree (seeds 1 to 5): {w['agree']} of {w['pairs']} "
              f"({100 * w['share']:.0f}%)   [14%]")
    cv = os.path.join(rec, "copyinv_2026-11-11", "copyinv.txt")
    if os.path.exists(cv):
        first = open(cv).readline()
        print(f"  seed 1, joint failures agreeing with any chain copy: "
              f"{first.split('agree with any chain copy ')[1].split(';')[0]}   [17%]")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
