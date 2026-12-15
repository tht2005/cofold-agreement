"""The agreed case of the pair of pictures (Fig. 1a), chosen from the study's tables.

Usage:
    python3 -I scripts/fig1_agreed_case.py [RESIDUES ...]    # from the repository root

The rule: an interface of the main set on
which all three models are correct at each of seeds 1 to 5 with a DockQ to the experiment of
at least 0.49, with a supported label, between two copies of one chain; of these, the nearest
in size to the missed case. RESIDUES are the chain lengths of the missed cases to compare
with (default 132 144 292: 9ARD, 8TLF, 8Z2M). Prints the count at each rule in turn, the
interfaces that meet all of them, and for each RESIDUES the nearest five.
Reads: paper_results/main-per-interface.csv, label-support-per-interface.csv,
data/per_seed_2026-11-10/analysis/per_target_seed<k>.csv, data/s2_targets.csv,
data/prep/predictions.csv (the chains of the predicted pair), data/scores/dockq_A5.csv
(which sample is the top prediction of seed 1).
"""
import csv
import sys

R, D = "paper_results/", "data/"
M = ("B2", "C1", "P1")
sizes = [int(x) for x in sys.argv[1:]] or [132, 144, 292]
main = {r["iface"]: r for r in csv.DictReader(open(R + "main-per-interface.csv"))}
sup = {r["iface"]: r for r in csv.DictReader(open(R + "label-support-per-interface.csv"))}
seed = {k: {r["iface"]: r for r in csv.DictReader(open(D + "per_seed_2026-11-10/analysis/per_target_seed%d.csv" % k))} for k in range(1, 6)}
tgt = {"%s_%s_%s" % (r["pdb_id"], r["chain_1"], r["chain_2"]): r for r in csv.DictReader(open(D + "s2_targets.csv"))}
assert set(main) == set(sup) == set(tgt) and all(set(seed[k]) == set(main) for k in seed)
for i in main:   # seed 1 of the per-seed files is the main table
    assert all(abs(float(seed[1][i]["q_" + m]) - float(main[i]["q_" + m])) < 1e-9 for m in M)
top = {}
for r in csv.DictReader(open(D + "scores/dockq_A5.csv")):
    top[(r["iface"], r["model_x"])] = r["x"]
pair = {}
for r in csv.DictReader(open(D + "prep/predictions.csv")):
    pair[(r["iface"], r["model"], "s%s_%s" % (r["seed"], r["sample"]))] = (r["pair_1"], r["pair_2"], r["n_chains"])

ifaces = sorted(main)
print("interfaces of the main set:", len(ifaces))
a = [i for i in ifaces if all(float(seed[1][i]["q_" + m]) >= 0.23 for m in M)]
print("all three models correct at seed 1 (DockQ at least 0.23):", len(a))
b = [i for i in ifaces if all(float(seed[k][i]["q_" + m]) >= 0.23 for m in M for k in seed)]
print("all three correct at each of seeds 1 to 5:", len(b))
c = [i for i in ifaces if all(float(seed[k][i]["q_" + m]) >= 0.49 for m in M for k in seed)]
print("all three at each of seeds 1 to 5 with a DockQ of at least 0.49:", len(c))
d = [i for i in c if sup[i]["support"] == "supported"]
print("and a supported label:", len(d))
e = [i for i in d if main[i]["kind"] == "homo"]
print("and two copies of one chain:", len(e), "(between two different chains: %d)" % (len(d) - len(e)))


def row(i):
    t, s = tgt[i], sup[i]
    q = [min(float(seed[k][i]["q_" + m]) for k in seed) for m in M]
    ab = [float(main[i][k]) for k in ("A_B2C1", "A_B2P1", "A_C1P1")]
    tops = ["%s:%s(%s,%s of %s)" % ((m, top[(i, m)]) + pair[(i, m, top[(i, m)])]) for m in M]
    return "%-24s len %s/%s  entities in entry %s  PISA dG_diss %s, area %s, residues %s/%s  lowest DockQ over seeds B2 %.2f C1 %.2f P1 %.2f  between models at seed 1 %.2f %.2f %.2f  top of seed 1 %s" % (
        i, t["len_1"], t["len_2"], t["n_protein_entities"], s["pisa_dG_diss"], s["pisa_area"], s["ref_res_1"], s["ref_res_2"], q[0], q[1], q[2], ab[0], ab[1], ab[2], " ".join(tops))


print()
for i in sorted(e, key=lambda i: int(tgt[i]["len_1"])):
    print(row(i))
for n in sizes:
    print("\nnearest in size to a missed case of %d residues:" % n)
    for i in sorted(e, key=lambda i: (abs(int(tgt[i]["len_1"]) - n), i))[:5]:
        print("  %+4d  %s" % (int(tgt[i]["len_1"]) - n, row(i)))
print("\nthe missed cases:")
for i in ("9ard-assembly1_A_B", "8tlf-assembly1_A_A-2", "8z2m-assembly1_A_A-2"):
    print(row(i))
