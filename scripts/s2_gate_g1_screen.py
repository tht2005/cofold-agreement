"""Gate G1, supporting evidence: a self-template fingerprint screen.

A prediction built on the target's own crystal structure as a template would copy that chain
almost exactly. The locked rule: count chains whose seed-1 top-1 matches the crystal to
<= 0.5 A C-alpha RMSD over >= 95% of residues in all three models, among chains with no
pre-cutoff homolog. Also reported: the same among chains with no homolog a template could have
offered (no >= 40% hit released by 2023-05-17, ColabFold's pdb100 snapshot), and the counts at
<= 1.0 A. Each native chain is counted once, even if it sits in several interfaces.

Usage: python -I s2_gate_g1_screen.py <prep_dir> <scores_dir> <s2_targets.csv> <novelty_labels.csv> <out.csv>
"""
import csv
import os
import sys

MODELS = ("B2", "C1", "P1")


def main():
    prep, scores, targets_csv, novelty_csv, out_csv = sys.argv[1:]
    preds = list(csv.DictReader(open(os.path.join(prep, "predictions.csv"))))
    nat = {(r["model_x"], r["iface"], r["x"]): r for r in csv.DictReader(open(os.path.join(scores, "dockq_nat.csv")))}
    nov = {r["iface"]: r for r in csv.DictReader(open(novelty_csv))}
    by = {}
    for p in preds:
        if p["seed"] == "1":
            by.setdefault((p["model"], p["iface"]), []).append(p)
    chains = {}
    for t in csv.DictReader(open(targets_csv)):
        i = f"{t['pdb_id']}_{t['chain_1']}_{t['chain_2']}"
        for side, c in (("1", t["chain_1"]), ("2", t["chain_2"])):
            key = (t["pdb_id"], c)
            if key in chains:
                continue
            fits = []
            for m in MODELS:
                top = max(by[(m, i)], key=lambda p: (float(p["ranking_score"]), -int(p["sample"])))
                r = nat[(m, i, f"s1_{top['sample']}")]
                ab = "A" if side == "1" else "B"
                fits.append((float(r[f"ca_rmsd_{ab}"]), float(r[f"ca_cov_{ab}"])))
            chains[key] = {"pdb_id": t["pdb_id"], "chain": c, "iface": i, "len": t[f"len_{side}"],
                           "hom_pre": nov[i][f"hom_pre_{side}"], "tmpl_identity": nov[i][f"tmpl_{side}"],
                           **{f"rmsd_{m}": f"{f[0]:.3f}" for m, f in zip(MODELS, fits)},
                           **{f"cov_{m}": f"{f[1]:.3f}" for m, f in zip(MODELS, fits)}}
    rows = list(chains.values())
    with open(out_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    def exact(r, cut):
        return all(float(r[f"rmsd_{m}"]) <= cut and float(r[f"cov_{m}"]) >= 0.95 for m in MODELS)

    groups = {
        "all chains": rows,
        "no pre-cutoff homolog (locked rule)": [r for r in rows if r["hom_pre"] == "0"],
        "no homolog in the template snapshot": [r for r in rows if float(r["tmpl_identity"]) < 0.4],
        "near-identical template available (>= 95%)": [r for r in rows if float(r["tmpl_identity"]) >= 0.95],
    }
    for name, g in groups.items():
        n5 = [r for r in g if exact(r, 0.5)]
        n10 = [r for r in g if exact(r, 1.0)]
        print(f"{name}: {len(g)} chains; all three <= 0.5 A: {len(n5)}; <= 1.0 A: {len(n10)}"
              + (f"  e.g. {[(r['pdb_id'], r['chain'], r['rmsd_B2'], r['tmpl_identity']) for r in n10[:6]]}" if n10 else ""))
    med = sorted(min(float(r[f"rmsd_{m}"]) for m in MODELS) for r in rows)
    print(f"best-of-three C-alpha RMSD over chains: median {med[len(med) // 2]:.2f} A, "
          f"10th percentile {med[len(med) // 10]:.2f} A, minimum {med[0]:.2f} A")


if __name__ == "__main__":
    main()
