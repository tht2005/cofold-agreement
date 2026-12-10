"""Pass-2 table for fam_holm99.py (M29's recheck, 100,000 draws; log 2026-12-05 23:54). Reads the copied pass-2
outputs and writes key,est,p,draws,source; checks each point estimate against its 10,000-draw value. Pure Python.
Usage: python3 -I fam_pass2_table.py <p2_dir> <family_new_pvalues_10000.csv> <x1_pvalues_10000.csv> <out.csv>
"""
import csv
import json
import os
import sys

p2, pnew, p10, out = sys.argv[1:5]
new = {r["member"]: r for r in csv.DictReader(open(pnew))}
x1 = {(r["file"], r["path"]): r for r in csv.DictReader(open(p10))}
rows = []

# R15: pooled agreement minus ipTM on the 122 (fam_pvals.py contrasts122, 100,000 draws)
c = json.load(open(f"{p2}/../out/contrasts122_n100000.json"))["pooled_A_minus_iptm"]
ref = new["cross-check only: 122 pooled_A_minus_iptm"]
assert c["est"] == float(ref["est"]) and c["n_draws"] == 100_000
rows.append({"key": "R15", "est": c["est"], "p": c["p"], "draws": c["n_defined"],
             "source": "fam_pvals.py contrasts122, 100,000 draws"})

# follow-up +0.393: s3_label_check1_n100000.py under the recorder
c1 = json.load(open(f"{p2}/label1/check1.json"))["all 72"]
recs = [json.loads(x) for f in sorted(os.listdir(f"{p2}/rec_label1")) for x in open(f"{p2}/rec_label1/{f}")]
hit = [r for r in recs if r["lo"] == c1["lo"] and r["hi"] == c1["hi"]]
assert len(hit) == 1 and hit[0]["n"] == 100_000, hit
k = "follow-up PISA stable, R minus F, 9 of 26 against 34 of 46"
assert c1["diff"] == float(new[k]["est"])
h = hit[0]
rows.append({"key": "job: " + k, "est": c1["diff"], "p": min(1.0, 2 * min(h["le0"], h["ge0"]) / h["n"]), "draws": h["n"],
             "source": f"s3_label_check1_n100000.py under the recorder ({h['caller']} call {h['call']})"})

# X1-13 Chai-1 and Protenix-v1 gains: x1_pvals.py five job, 100,000 draws
five = json.load(open(f"{p2}/x1five/five/lines_five.json"))["gain_per_model"]
for m in ("C1", "P1"):
    g = five[m]["gain"]
    assert g["est"] == float(x1[("five/lines_five.json", f"gain_per_model/{m}/gain")]["est"]) and g["n_draws"] == 100_000
    rows.append({"key": f"X1-13 {m} gain", "est": g["est"], "p": g["p"], "draws": g["n_defined"],
                 "source": "x1_pvals.py five, 100,000 draws"})

with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
for r in rows:
    print(r)
