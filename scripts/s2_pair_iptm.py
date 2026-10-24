"""Chain-pair ipTM for the scored (predicted) interface of each E+ prediction, from the models' own confidence files.

For each row of prep predictions.csv (model, iface, seed 1, sample k, pair_1, pair_2, complex iptm):
  - finds the model's raw confidence file for that sample;
  - checks that its complex ipTM equals the row's (to 0.002), so the sample is matched correctly;
  - maps pair_1/pair_2 to chain indices by order of appearance in the Thal-Kak 'common' PDB of that sample;
  - writes pair ipTM = mean of [i][j] and [j][i].
Usage: python -I s2_pair_iptm.py <predictions.csv> <targets.csv (run_B2/run_C1/run_P1)> <S2 base> <out.csv>
"""
import csv, glob, json, os, sys
import numpy as np

pred_csv, tg_csv, base, out = sys.argv[1:5]
runs = {}
for r in csv.DictReader(open(tg_csv)):
    runs[r["pdb_id"]] = {m: os.path.join(base, r[f"run_{m}"]) for m in ("B2", "C1", "P1")}

def chain_order(pdb):
    seen = []
    for line in open(pdb):
        if line.startswith(("ATOM", "HETATM")):
            c = line[21]
            if c not in seen: seen.append(c)
    return seen

def conf(model, common, entry, k):
    root = os.path.dirname(common)
    if model == "B2":
        f = glob.glob(f"{root}/predictions/{entry}_seed_1/confidence_{entry}_model_{k}.json")[0]
        d = json.load(open(f)); n = len(d["chains_ptm"])
        P = np.array([[d["pair_chains_iptm"][str(i)][str(j)] for j in range(n)] for i in range(n)])
        return d["iptm"], P
    if model == "C1":
        z = np.load(glob.glob(f"{root}/output_seed1/scores.model_idx_{k}.npz")[0])
        return float(z["iptm"][0]), z["per_chain_pair_iptm"][0]
    f = glob.glob(f"{root}/{entry}/seed_1/predictions/{entry}_summary_confidence_sample_{k}.json")[0]
    d = json.load(open(f))
    return d["iptm"], np.array(d["chain_pair_iptm"])

rows, bad = [], 0
for r in csv.DictReader(open(pred_csv)):
    if r["seed"] != "1": continue
    e, m, k = r["pdb_id"], r["model"], int(r["sample"])
    common = runs[e][m]
    order = chain_order(f"{common}/{e}_seed_1_sample_{k}.pdb")
    iptm, P = conf(m, common, e, k)
    ok = abs(iptm - float(r["iptm"])) <= 0.002
    bad += not ok
    i, j = order.index(r["pair_1"]), order.index(r["pair_2"])
    rows.append({"model": m, "iface": r["iface"], "sample": k, "iptm_release_csv": r["iptm"],
                 "iptm_conf_file": f"{iptm:.4f}", "match": int(ok), "n_chains": len(order),
                 "pair": f"{r['pair_1']}{r['pair_2']}", "pair_iptm": f"{(P[i, j] + P[j, i]) / 2:.4f}"})
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print(f"{len(rows)} rows, {bad} with complex-ipTM mismatch")
