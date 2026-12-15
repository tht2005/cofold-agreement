"""Build the appendix table of checks (Table 3 of the paper) from the result files (release 1.2.0).

Usage, from the repository root:
    python3 -I scripts/paper_appendix_table.py
Writes data/paper_displays_2026-12-15/table2.tex and appendix-trace.tsv there
(cell, value as printed, file, key). Rows of multiple-comparisons.csv are named by their row
number and the start of their description (checked); the same numbers are in holm67.py.
"""
import csv
import json
import re

R = "paper_results/"
MC = list(csv.reader(open(R + "multiple-comparisons.csv")))[1:]
trace = []


def tr(cell, text, src, key):
    trace.append((cell, text, src, key))
    return text


def num(x, dec):
    return ("%+.*f" % (dec, float(x))).replace("-", "$-$")


def mc(i, start, cell, dec=2, unit=""):
    r = MC[i - 1]
    assert r[0].startswith(start), (i, r[0])
    lo, hi = num(r[3], dec).lstrip("+"), num(r[4], dec).lstrip("+")
    text = "%s%s\\,[%s,\\,%s]" % (num(r[2], dec), unit, lo, hi)
    return tr(cell, text, "multiple-comparisons.csv", "row %d: %s (%s)" % (i, r[0][:70], r[1]))


def row_of(name, *subs, first=False):
    hits = [r for r in csv.reader(open(R + name)) if all(s in ",".join(r) for s in subs)]
    exact = [r for r in hits if len(subs) == 1 and subs[0] in r]
    hits = exact or hits
    assert len(hits) == 1 or (first and hits), (name, subs, len(hits))
    return hits[0]


def cnt(cell, name, *subs, col=2):
    r = row_of(name, *subs)
    return tr(cell, re.sub(r"\.0+$", "", r[col]), name, " | ".join(subs))


# the block of the main-set interfaces whose runs carry no ligand, from the printout
_log = open(R + "control-vs-main.log").read().split("ligand_free_core all")[1].split("\n")
assert "n  65/100" in _log[0] and "delta1" in _log[1]
_m = re.findall(r"([+-]\d\.\d+) \[([+-]\d\.\d+), ([+-]\d\.\d+)\]", _log[1])
LF = ["%s\\,[%s,\\,%s]" % (num(e, 2), num(lo, 2).lstrip("+"), num(hi, 2).lstrip("+")) for e, lo, hi in (_m[0], _m[2])]
G = "Gain"
W = "Wrong and matching, two runs minus two models (points)"
rows = []
rows.append(("Top prediction among 25 samples, five runs", "gain " + mc(8, "Adding agreement to ipTM, top-1 among 25", "25 samples")))
rows.append(("Correct from DockQ 0.49", "gain " + mc(9, "Adding agreement to ipTM, DockQ 0.49", "correct from 0.49")))
rows.append(("Whole assemblies in place of chain pairs (120 interfaces)", "gain " + mc(11, "Adding agreement to ipTM, Whole", "whole assemblies")))
seeds = [MC[i - 1] for i in (15, 16, 17, 18)]
assert all(r[0].startswith("Adding agreement to ipTM, seed") and r[6] == "yes" for r in seeds)
e = sorted(float(r[2]) for r in seeds)
rows.append(("Each of the seeds 2 to 5 in place of seed 1", "gain " + tr("seeds 2 to 5", "+%.2f to +%.2f" % (e[0], e[-1]), "multiple-comparisons.csv", "rows 15 to 18, lowest and highest estimate") + ", every interval above 0"))
rows.append(("Without the 5 interfaces with a homologous complex in Boltz-2's training window", "gain " + mc(12, "Adding agreement to ipTM without the 5", "without the 5")))
d = json.load(open(R + "baseline-and-flagging.json"))["c_doubtful_removed"]["delta1"]
rows.append(("Two doubtful labels removed (120 left)", "gain " + tr("two labels removed", "%s\\,[%.2f,\\,%.2f]" % (num(d["est"], 2), d["lo"], d["hi"]), "baseline-and-flagging.json", "c_doubtful_removed.delta1")))
d = json.load(open(R + "per-model-gain.json"))["w1"]["pooled_rank_iptm"]["delta1_r"]
rows.append(("Confidence ranked within each model first", "gain " + tr("confidence ranked within each model", "%s\\,[%.2f,\\,%.2f]" % (num(d["est"], 2), d["lo"], d["hi"]), "per-model-gain.json", "w1.pooled_rank_iptm.delta1_r")))
rows.append(("Confidence of the scored chain pair in place of the whole complex (112 interfaces)", "gain " + mc(29, "Adding agreement to ipTM of the scored chain pair", "chain-pair confidence")))
rows.append(("Same-chain interfaces (86); different-chain interfaces (36)", "gain " + mc(10, "Adding agreement to ipTM, Homomers", "homomers") + "; " + mc(77, "Adding agreement to ipTM, Heteromers", "heteromers")))
rows.append(("Second seed of the newer set", "gain " + mc(42, "Adding agreement to ipTM, seed 2", "newer, seed 2")))
rows.append(("Main set against a familiar set matched by size (73 pairs)", "difference of gains " + mc(88, "Adding agreement to ipTM, the 122 minus familiar control, 73", "size-matched") + "$^\\ddagger$"))
rows.append(("The 65 main-set interfaces whose runs carry no ligand, against the familiar set", "gain " + tr("no ligand, gain", LF[0], "control-vs-main.log", "ligand_free_core all, delta1 novel") + "; difference of gains " + tr("no ligand, difference", LF[1], "control-vs-main.log", "ligand_free_core all, delta1 novel-familiar") + " (not detectable)"))
rows.append(("A match from DockQ 0.10; from 0.49 (main set)", "wrong and matching, two runs minus two models: " + mc(55, "Wrong top-1s agree from DockQ 0.10", "match from 0.10, main", 0) + "; " + mc(56, "Wrong top-1s agree from DockQ 0.49", "match from 0.49, main", 0) + " points"))
rows.append(("The same on the newer set", mc(60, "Wrong top-1s agree from DockQ 0.10", "match from 0.10, newer", 0) + "; " + mc(61, "Wrong top-1s agree from DockQ 0.49", "match from 0.49, newer", 0) + " points"))
rows.append(("Only interfaces with wrong pairs of both kinds, each counted once", "main set (35 interfaces) " + mc(58, "Wrong top-1s agree from DockQ 0.23", "same interfaces, main", 0) + "; newer set (153) " + mc(63, "Wrong top-1s agree from DockQ 0.23", "same interfaces, newer", 0) + " points"))
f = "wrong-pairs-and-chain-copies.csv"
rows.append(("All pairs of wrong samples of two models, in place of top predictions", tr("all sample pairs", "%s\\%%" % row_of(f, "share agreeing (percent)")[1], f, "share agreeing (percent)") + " of " + tr("all sample pairs, n", "{:,}".format(int(row_of(f, "between-model pairs of wrong samples over seeds 1 to 5")[1])), f, "between-model pairs of wrong samples") + " pairs match"))
rows.append(("A match with any copy of a chain in the other model's assembly", tr("any chain copy", "%s of %s" % (row_of(f, "of them agreeing when any chain copy", first=True)[1], row_of(f, "seed-1 pairwise joint failures")[1]), f, "agreeing when any chain copy may match; seed-1 pairwise joint failures") + " wrong pairs of two models match"))
f = "forty-seeds-and-label-checks.csv"
rows.append(("40 seeds for each model (main set)", cnt("40 seeds, all wrong", f, "wrong in more than 90% of the 40 seeds") + " interfaces are missed by all three models in more than 90\\% of the seeds; where one model alone fails at seed 1 it fails again in " + tr("one model fails again", "%.0f\\%%" % (100 * float(row_of(f, "that one model fails again")[2])), f, "share of seeds 2 to 40 in which that one model fails again") + " of the later seeds, the other two in " + tr("the others fail", "%.0f\\%%" % (100 * float(row_of(f, "the two other models fail on those")[2])), f, "share of seeds 2 to 40 in which the two other models fail")))
rows.append(("Two further models and newer Protenix-v1 weights on 20 interfaces that all three miss", "correct on " + cnt("RoseTTAFold3 of 20", f, "of those 20, RoseTTAFold3") + ", " + cnt("OpenFold3 of 20", f, "of those 20, OpenFold3") + " and " + cnt("newer weights of 20", f, "of those 20, correct at any seed with Protenix-v1 weights") + " of the 20"))
rows.append(("Is the missed contact its crystal's largest?", "for " + cnt("largest contact, wrong", f, "crystal's largest, almost always wrong") + " of 25 interfaces that all models miss, against " + cnt("largest contact, correct", f, "crystal's largest, almost always correct") + " of 46 that all solve"))
rows.append(("Do wrong predictions match another contact of the crystal?", "no more often than chance: " + mc(91, "Wrong top-1s match another crystal contact", "other contacts", 3)))
rows.append(("Is the alignment shallower where all fail?", "probability " + tr("alignment depth", "%.2f\\,[%.2f,\\,%.2f]" % tuple(float(x) for x in row_of(f, "shallower alignment")[2:5]), f, "chance that an all-wrong interface has a shallower alignment") + " (0.5 means no difference)"))
g = "all 434 newer interfaces, seed 1"
ni = {r[1]: r for r in csv.reader(open(R + "newer-interfaces.csv")) if r[0] == g}
by = []
for m in ("Boltz-2", "Chai-1", "Protenix-v1"):
    r = ni["one other model minus the model's own second run, " + m]
    by.append(tr("one other model against a second run, " + m, "%s\\,[%.2f,\\,%.2f]" % (num(r[2], 2), float(r[3]), float(r[4])), "newer-interfaces.csv", g + " | " + r[1]))
rows.append(("Agreement with one other model against agreement with a second run of the same model, by model (newer set, AUROC)$^\\dagger$", "; ".join(by)))
rows.append(("Flagging the top predictions that match neither other model, against as many with the lowest confidence: share of the failures caught", "main set " + mc(4, "The rule minus the 96 lowest ipTM", "the rule, main", 0) + " points; newer set " + mc(93, "The rule minus as many lowest ipTM", "the rule, newer", 0) + " points$^\\ddagger$"))
dc = {r[0]: r for r in csv.reader(open(R + "derived-counts.csv"))}
lab = [dc["rerun check: matching correct-or-wrong labels, " + m][1] for m in ("Boltz-2", "Chai-1", "Protenix-v1")]
rows.append(("Our reruns against the released predictions (37 interfaces)", "same correct-or-wrong label for " + tr("reruns", "%s, %s and %s" % tuple(lab), "derived-counts.csv", "rerun check: matching correct-or-wrong labels, per model") + " of the 37"))

with open("data/paper_displays_2026-12-15/table2.tex", "w") as fh:
    fh.write("% made by appendix.py; do not edit\n\\begin{tabular}{@{}p{0.43\\linewidth}p{0.54\\linewidth}@{}}\n\\toprule\nWhat was changed or asked & Result \\\\\n\\midrule\n")
    for a, b in rows:
        fh.write("%s & %s \\\\\n" % (a, b))
    fh.write("\\bottomrule\n\\end{tabular}\n")
with open("data/paper_displays_2026-12-15/appendix-trace.tsv", "w") as fh:
    fh.write("cell\tprinted\tfile\tkey\n")
    for t in trace:
        fh.write("\t".join(t) + "\n")
print(len(rows), "rows;", len(trace), "traced values")
for a, b in rows:
    print("-", a[:60], "=>", b.replace("\\,", " ")[:150])
