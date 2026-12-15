"""Holm's adjustment over the 67 differences that the paper prints or cites (release 1.2.0).

Usage, from the repository root:
    python3 -I scripts/holm67.py > out.txt    # equals data/paper_displays_2026-12-15/holm67.txt

The differences are rows of paper_results/multiple-comparisons.csv, named here by their row
number in that file and the start of their description (checked). A bootstrap p-value of 0
is taken as 1 over the number of draws. The list is fixed by what the text says, before the
adjusted values are looked at; a difference that the paper reports as not detectable is in
the list too. The last two columns of that file hold the earlier adjustment over all 107
rows and are not read here.
"""
import csv

PRINTED = [
    # both fail against separate errors: main set, supported labels, newer set, stable newer, newer between different chains
    (19, "Both fail minus"), (20, "Both fail minus"), (21, "Both fail minus"),
    (24, "Both fail minus"), (25, "Both fail minus"), (26, "Both fail minus"),
    (30, "Both fail minus"), (31, "Both fail minus"), (32, "Both fail minus"),
    (45, "Both fail minus"), (46, "Both fail minus"), (47, "Both fail minus"),
    (33, "Both fail minus"), (34, "Both fail minus"), (35, "Both fail minus"),
    # two runs against two models, both fail
    (1, "Two seeds of one model minus two models, joint failure"), (36, "Two seeds of one model minus two models, both fail"),
    # wrong structures match: two models against two runs
    (22, "Wrong top-1s agree, two models"), (37, "Wrong top-1s agree, two seeds"), (48, "Wrong top-1s agree, two seeds"), (52, "Wrong top-1s agree, two seeds"),
    # agreement alone against confidence alone, pooled
    (69, "Agreement alone minus ipTM alone, pooled"), (27, "Agreement alone minus ipTM alone, pooled"),
    # the gain from adding agreement to confidence
    (2, "Adding agreement to ipTM"), (38, "Adding agreement to ipTM, pooled"), (13, "Adding agreement to ipTM, 72"), (49, "Adding agreement to ipTM"),
    (51, "Adding agreement to ipTM, pooled, five models"), (105, "Familiar control"), (76, "Adding agreement to ipTM, the 122 minus familiar control"),
    # by model, agreement alone against confidence alone
    (14, "Agreement alone minus ipTM alone, Boltz-2"), (99, "Agreement alone minus ipTM alone, Chai-1"), (100, "Agreement alone minus ipTM alone, Protenix-v1"),
    (28, "Agreement alone minus ipTM alone, Boltz-2"), (104, "Agreement alone minus ipTM alone, Chai-1"), (106, "Agreement alone minus ipTM alone, Protenix-v1"),
    # without Boltz-2
    (65, "Adding agreement to ipTM without Boltz-2"), (68, "Adding agreement to ipTM without Boltz-2"),
    # against the other models' confidence without their structures; against a second run
    (87, "Agreement minus same-information baseline"), (86, "Agreement alone minus the same-information baseline"),
    (43, "Agreement with the two other models minus"),
    # the newer set by similarity to earlier complexes
    (50, "Adding agreement to ipTM"), (101, "Adding agreement to ipTM"), (84, "Adding agreement to ipTM, similarity below 0.5 minus"),
    # two rules of choice
    (107, "Medoid minus highest ipTM"),
    # the appendix table
    (8, "Adding agreement to ipTM, top-1 among 25"), (9, "Adding agreement to ipTM, DockQ 0.49"), (11, "Adding agreement to ipTM, Whole"),
    (15, "Adding agreement to ipTM, seed 2"), (16, "Adding agreement to ipTM, seed 3"), (17, "Adding agreement to ipTM, seed 4"), (18, "Adding agreement to ipTM, seed 5"),
    (12, "Adding agreement to ipTM without the 5"), (29, "Adding agreement to ipTM of the scored chain pair"),
    (10, "Adding agreement to ipTM, Homomers"), (77, "Adding agreement to ipTM, Heteromers"), (42, "Adding agreement to ipTM, seed 2"),
    (88, "Adding agreement to ipTM, the 122 minus familiar control, 73"),
    (55, "Wrong top-1s agree from DockQ 0.10"), (56, "Wrong top-1s agree from DockQ 0.49"), (60, "Wrong top-1s agree from DockQ 0.10"), (61, "Wrong top-1s agree from DockQ 0.49"),
    (58, "Wrong top-1s agree from DockQ 0.23"), (63, "Wrong top-1s agree from DockQ 0.23"),
    (91, "Wrong top-1s match another crystal contact"), (4, "The rule minus the 96 lowest ipTM"), (93, "The rule minus as many lowest ipTM"),
]

rows = list(csv.reader(open("paper_results/multiple-comparisons.csv")))[1:]
fam = []
for i, start in PRINTED:
    r = rows[i - 1]
    assert r[0].startswith(start), (i, r[0])
    draws = float(r[8]) if r[8] and float(r[8]) > 0 else 10000.0  # a row without a count of draws: the table's usual 10,000
    p = max(float(r[7]), 1.0 / draws)
    fam.append((p, i, r))
assert len({i for _, i, _ in fam}) == len(fam)
fam.sort(key=lambda t: (t[0], t[1]))
m = len(fam)
print("# Holm's adjustment over the %d differences the paper prints or cites\n" % m)
print("| Row | Difference | Interfaces | Estimate | p | Holm p | Detectable before | after |")
print("|---|---|---|---|---|---|---|---|")
run = 0.0
lost = []
for k, (p, i, r) in enumerate(fam):
    run = max(run, min(1.0, p * (m - k)))
    after = "yes" if run < 0.05 else "no"
    if r[6] == "yes" and after == "no":
        lost.append(i)
    print("| %d | %s | %s | %s | %.5f | %.4f | %s | %s |" % (i, r[0][:110], r[1], r[2], p, run, r[6], after))
print("\nDetectable before the adjustment and not after it: rows %s." % (", ".join(map(str, lost)) or "none"))
