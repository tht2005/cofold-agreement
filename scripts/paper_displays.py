"""Build Table 1, the grid and the bars of Fig. 1 (Fig. 1b, 1c), Fig. 2, and the values of the
missed case of Fig. 1 from the result files (release 1.2.0).

Usage, from the repository root:
    python3 -I scripts/paper_displays.py [INTERFACE]

INTERFACE is the missed case of Fig. 1 (default 8tlf-assembly1_A_A-2; its pictures are made by
scripts/fig1_render_pair.py). For this case the script draws the grid of Fig. 1b (the DockQ
between two top predictions, five runs of each model) and writes into the trace what the text
says of it in words (how many pairs of a model's five runs match, the largest DockQ between
two models and to the experiment, the fit of the single chains). Writes LaTeX into
data/paper_displays_2026-12-15/ and, for the trace, one line per printed value into
displays-trace.tsv there (display, cell, value as printed, file, key).
No value is typed by hand: every printed number is read here from a file of this release.
"""
import collections
import csv
import gzip
import json
import os
import sys

R = "paper_results/"
D = "data/"
OUT = "data/paper_displays_2026-12-15/"
TRACE = "data/paper_displays_2026-12-15/displays-trace.tsv"
CASE = sys.argv[1] if len(sys.argv) > 1 else "8tlf-assembly1_A_A-2"
MODELS = ("B2", "C1", "P1")
PAIRS = ("B2-C1", "B2-P1", "C1-P1")
os.makedirs(OUT, exist_ok=True)
trace = []


def J(name):
    return json.load(open(R + name))


def pr(display, cell, text, src, key):
    trace.append((display, cell, text, src, key))
    return text


def mean(xs):
    xs = list(xs)
    return sum(xs) / len(xs)


def est(x):
    return x["est"] if isinstance(x, dict) else x


def pct(x):
    return "%.0f" % (100 * x)


def pct_iv(x, lo, hi):
    return "%.0f\\,{\\scriptsize[%.0f,\\,%.0f]}" % (100 * x, 100 * lo, 100 * hi)


def gain_iv(x, lo, hi):
    def f(v):
        return ("%+.2f" % v).replace("-", "$-$")
    return "%s\\,{\\scriptsize[%s,\\,%s]}" % (f(x), f(lo).lstrip("+"), f(hi).lstrip("+"))


# ---------------------------------------------------------------- the newer-interfaces table
NI = collections.defaultdict(dict)
for g, q, v, lo, hi, unit in list(csv.reader(open(R + "newer-interfaces.csv")))[1:]:
    NI[g][q] = (float(v), float(lo) if lo else None, float(hi) if hi else None)
G434 = "all 434 newer interfaces, seed 1"
G330 = "330 newer interfaces that PISA calls stable, seed 1"
G5 = "all 434 newer interfaces, five models, seed 1"
NAMES3 = ("Boltz-2", "Chai-1", "Protenix-v1")
NPAIRS = ("Boltz-2 and Chai-1", "Boltz-2 and Protenix-v1", "Chai-1 and Protenix-v1")

main = J("main-endpoints.json")
seeds = J("flags-seeds.json")["seeds"]
wrong = J("same-wrong-answer.json")["rates"]
sup = J("label-support.json")["f2_supported_only"]
ctl = J("control-endpoints.json")

# pairs of failing top predictions: check the counts of the result files, then count the
# within-model pairs on the interfaces with supported labels (no file holds that share)
support = {r["iface"]: r["support"] for r in csv.DictReader(open(R + "label-support-per-interface.csv"))}
sw = list(csv.DictReader(open(D + "a12_checks_2026-10-23/same_way_pairs.csv")))
within = [r for r in sw if r["kind"] == "within"]
between = [r for r in sw if r["kind"] == "between" and r["tag"] == "s1"]
assert (sum(float(r["A"]) >= 0.23 for r in within), len(within)) == (wrong["within_s1to5"]["k"], wrong["within_s1to5"]["n"])
assert (sum(float(r["A"]) >= 0.23 for r in between), len(between)) == (wrong["between_s1"]["k"], wrong["between_s1"]["n"])
w_sup = [r for r in within if support[r["iface"]] == "supported"]
b_sup = [r for r in between if support[r["iface"]] == "supported"]
k_ws, n_ws = sum(float(r["A"]) >= 0.23 for r in w_sup), len(w_sup)
k_bs, n_bs = sum(float(r["A"]) >= 0.23 for r in b_sup), len(b_sup)
assert "%d/%d" % (k_bs, n_bs) == sup["agree_on_wrong"]["summed"]

rows = []


def newer_row(label, g, five=False):
    T = "Table 1, " + label
    names = NAMES3 + (("OpenFold3", "RoseTTAFold3") if five else ())
    f = "newer-interfaces.csv"
    n = "434" if five else "%d" % NI[g]["interfaces"][0]
    cells = [label, pr(T, "n", n, f, g + " | interfaces")]
    cells.append(pr(T, "correct", pct(mean(NI[g]["fraction correct, " + m][0] for m in names)), f, g + " | fraction correct, mean of the models"))
    both = NI[g]["two models both fail (mean over pairs)"][0]
    if five:
        sep = both - mean(v[0] for q, v in NI[g].items() if q.startswith("both fail minus the independent rate")) / 100
        key = "two models both fail (mean over pairs) minus the mean of the 10 'both fail minus the independent rate'"
    else:
        sep = mean(NI[g]["both fail if errors were independent, " + p][0] for p in NPAIRS)
        key = "both fail if errors were independent, mean of the pairs"
    cells.append(pr(T, "both fail, two models", pct(both), f, g + " | two models both fail (mean over pairs)"))
    cells.append(pr(T, "both fail, if separate", pct(sep), f, g + " | " + key))
    cells.append(pr(T, "both fail, two runs", pct(NI[g]["two seeds of one model both fail (mean over models)"][0]), f, g + " | two seeds of one model both fail (mean over models)"))
    q = "two models both fail: the two wrong top-1s agree, share"
    cells.append(pr(T, "wrong and matching, two models", pct_iv(*NI[g][q]), f, g + " | " + q))
    q = "two seeds of one model both fail: the two wrong top-1s agree, share"
    cells.append(pr(T, "wrong and matching, two runs", pct_iv(*NI[g][q]), f, g + " | " + q))
    q = "adding agreement to ipTM, pooled"
    cells.append(pr(T, "gain", gain_iv(*NI[g][q]), f, g + " | " + q))
    return cells


T = "Table 1, main set"
rows.append([
    "Main set",
    pr(T, "n", "%d" % main["n_interfaces"], "main-endpoints.json", "n_interfaces"),
    pr(T, "correct", pct(mean(est(main["success_rate"][m]) for m in MODELS)), "main-endpoints.json", "success_rate, mean of the models"),
    pr(T, "both fail, two models", pct(seeds["between_joint_seed1"]["est"]), "flags-seeds.json", "seeds.between_joint_seed1"),
    pr(T, "both fail, if separate", pct(mean(est(main["E1"][p]["product_of_marginals"]) for p in PAIRS)), "main-endpoints.json", "E1.<pair>.product_of_marginals, mean of the pairs"),
    pr(T, "both fail, two runs", pct(seeds["within_joint"]["est"]), "flags-seeds.json", "seeds.within_joint"),
    pr(T, "wrong and matching, two models", pct_iv(wrong["between_s1"]["est"], wrong["between_s1"]["lo"], wrong["between_s1"]["hi"]), "same-wrong-answer.json", "rates.between_s1"),
    pr(T, "wrong and matching, two runs", pct_iv(wrong["within_s1to5"]["est"], wrong["within_s1to5"]["lo"], wrong["within_s1to5"]["hi"]), "same-wrong-answer.json", "rates.within_s1to5"),
    pr(T, "gain", gain_iv(*[main["E2"]["delta1_iptmA_minus_iptm"][k] for k in ("est", "lo", "hi")]), "main-endpoints.json", "E2.delta1_iptmA_minus_iptm"),
])
T = "Table 1, supported labels"
rows.append([
    "\\quad supported labels",
    pr(T, "n", "%d" % sup["n_interfaces"], "label-support.json", "f2_supported_only.n_interfaces"),
    pr(T, "correct", pct(mean(sup["success"][m] for m in MODELS)), "label-support.json", "f2_supported_only.success, mean of the models"),
    pr(T, "both fail, two models", pct(mean(sup["joint_" + p] for p in PAIRS)), "label-support.json", "f2_supported_only.joint_<pair>, mean of the pairs"),
    pr(T, "both fail, if separate", pct(mean(sup["product_" + p] for p in PAIRS)), "label-support.json", "f2_supported_only.product_<pair>, mean of the pairs"),
    "--",
    pr(T, "wrong and matching, two models", "%d of %d" % (k_bs, n_bs), "label-support.json", "f2_supported_only.agree_on_wrong.summed"),
    pr(T, "wrong and matching, two runs", "%d of %d" % (k_ws, n_ws), "data/a12_checks_2026-10-23/same_way_pairs.csv with label-support-per-interface.csv", "within rows on supported interfaces, A at least 0.23, counted by displays.py"),
    pr(T, "gain", gain_iv(*[sup["delta1"][k] for k in ("est", "lo", "hi")]), "label-support.json", "f2_supported_only.delta1"),
])
rows.append(newer_row("Newer set", G434))
rows.append(newer_row("\\quad stable by PISA", G330))
rows.append(newer_row("\\quad five models", G5, five=True))
T = "Table 1, familiar set"
kf = sum(ctl["E1"][p]["n_both_fail_agree"] for p in PAIRS)
nf = sum(ctl["E1"][p]["n_both_fail"] for p in PAIRS)
rows.append([
    "Familiar set",
    pr(T, "n", "%d" % ctl["n_interfaces"], "control-endpoints.json", "n_interfaces"),
    pr(T, "correct", pct(mean(est(ctl["success_rate"][m]) for m in MODELS)), "control-endpoints.json", "success_rate, mean of the models"),
    pr(T, "both fail, two models", pct(mean(est(ctl["E1"][p]["joint_failure"]) for p in PAIRS)), "control-endpoints.json", "E1.<pair>.joint_failure, mean of the pairs"),
    pr(T, "both fail, if separate", pct(mean(est(ctl["E1"][p]["product_of_marginals"]) for p in PAIRS)), "control-endpoints.json", "E1.<pair>.product_of_marginals, mean of the pairs"),
    "--",
    pr(T, "wrong and matching, two models", "%d of %d" % (kf, nf), "control-endpoints.json", "E1.<pair>.n_both_fail_agree and n_both_fail, summed over the pairs"),
    "--",
    pr(T, "gain", gain_iv(*[ctl["E2"]["delta1_iptmA_minus_iptm"][k] for k in ("est", "lo", "hi")]), "control-endpoints.json", "E2.delta1_iptmA_minus_iptm"),
])
with open(OUT + "table1.tex", "w") as fh:
    fh.write("% made by displays.py; do not edit\n")
    fh.write("\\begin{tabular}{@{}l@{\\hskip 5pt}r@{\\hskip 5pt}c@{\\hskip 7pt}c@{\\hskip 5pt}c@{\\hskip 5pt}c@{\\hskip 7pt}c@{\\hskip 5pt}c@{\\hskip 7pt}c@{}}\n\\toprule\n")
    fh.write(" & & & \\multicolumn{3}{c}{Both fail (\\%)} & \\multicolumn{2}{c}{Wrong and matching (\\%)} & \\\\\n")
    fh.write("\\cmidrule(lr){4-6}\\cmidrule(lr){7-8}\n")
    fh.write("Interfaces & $n$ & \\shortstack{Correct\\\\(\\%)} & \\shortstack{two\\\\models} & \\shortstack{if\\\\separate} & \\shortstack{two\\\\runs} & two models & two runs & Gain \\\\\n\\midrule\n")
    for r in rows:
        fh.write(" & ".join(r) + " \\\\\n")
    fh.write("\\bottomrule\n\\end{tabular}\n")

# ---------------------------------------------------------------- Fig. 1b: bars on the main set
bf_runs, bf_models = seeds["within_joint"], seeds["between_joint_seed1"]
sep = mean(est(main["E1"][p]["product_of_marginals"]) for p in PAIRS)
wm_runs, wm_models = wrong["within_s1to5"], wrong["between_s1"]
F = "Fig. 1b"
for cell, v, src, key in (
        ("both fail, two runs", bf_runs, "flags-seeds.json", "seeds.within_joint"),
        ("both fail, two models", bf_models, "flags-seeds.json", "seeds.between_joint_seed1"),
        ("wrong and matching, two runs", wm_runs, "same-wrong-answer.json", "rates.within_s1to5"),
        ("wrong and matching, two models", wm_models, "same-wrong-answer.json", "rates.between_s1")):
    pr(F, cell, "%.1f [%.1f, %.1f] (drawn)" % (100 * v["est"], 100 * v["lo"], 100 * v["hi"]), src, key)
pr(F, "if separate", "%.1f (drawn)" % (100 * sep), "main-endpoints.json", "E1.<pair>.product_of_marginals, mean of the pairs")


def bar(x, v):
    return "(%s,%.2f) +- (0,%.2f) -= (0,%.2f)" % (x, 100 * v["est"], 100 * (v["hi"] - v["est"]), 100 * (v["est"] - v["lo"]))


with open(OUT + "fig1_bars.tex", "w") as fh:
    fh.write("""%% made by displays.py; do not edit
\\begin{tikzpicture}
\\begin{axis}[width=3.45cm, height=3.45cm, ybar, bar width=6.5pt, ymin=0, ymax=75,
  xmin=0.64, xmax=2.36, xtick={1,2}, xticklabels={{\\shortstack{both fail\\\\on one\\\\interface}},{\\shortstack{both\\\\wrong and\\\\matching}}},
  ylabel={\\%%}, ylabel style={at={(axis description cs:-0.2,0.5)}}, tick label style={font=\\tiny}, label style={font=\\tiny},
  axis lines*=left, ytick={0,25,50,75}, enlarge x limits=false,
  legend style={font=\\tiny, draw=none, at={(0.5,1.03)}, anchor=south, legend cell align=left}, legend image code/.code={\\draw[#1] (0cm,-0.08cm) rectangle (0.18cm,0.1cm);},
  error bars/y dir=both, error bars/y explicit, error bars/error bar style={black, line width=0.5pt}]
\\addplot[fill=black!25, draw=black!60] coordinates {%s %s};
\\addplot[fill=cbblue, draw=cbblue!70!black] coordinates {%s %s};
\\addlegendimage{legend image code/.code={\\draw[densely dashed, line width=0.6pt] (0cm,0.01cm) -- (0.18cm,0.01cm);}}
\\legend{two runs of one model, two models, if errors were separate}
\\draw[densely dashed, line width=0.6pt] (axis cs:0.68,%.2f) -- (axis cs:1.32,%.2f);
\\end{axis}
\\end{tikzpicture}
""" % (bar(1, bf_runs), bar(2, wm_runs), bar(1, bf_models), bar(2, wm_models), 100 * sep, 100 * sep))

# ---------------------------------------------------------------- the missed case of Fig. 1a (Sect. 3.3): values for the trace
case_between = [r for r in sw if r["iface"] == CASE and r["kind"] == "between"]
top = {}
for r in case_between:
    s = r["tag"]
    top[(r["model_x"], s)] = r["x"]
    top[(r["model_y"], s)] = r["y"]
order = [(m, "s%d" % k) for m in MODELS for k in range(1, 6)]
assert all(o in top for o in order), "the case needs failing top predictions of every model at seeds 1 to 5"
A = {}
for r in sw:
    if r["iface"] == CASE and r["kind"] == "within":
        a, b = r["tag"].split("-")
        A[((r["model_x"], a), (r["model_x"], b))] = A[((r["model_x"], b), (r["model_x"], a))] = float(r["A"])
one_way = collections.defaultdict(dict)
ids = {(m, top[(m, s)]): (m, s) for m, s in order}
with gzip.open(D + "allpairs_2026-11-11/dockq_A25x25.csv.gz", "rt") as fh:
    for r in csv.DictReader(fh):
        if r["iface"] == CASE and (r["model_x"], r["x"]) in ids and (r["model_y"], r["y"]) in ids:
            one_way[(ids[(r["model_x"], r["x"])], ids[(r["model_y"], r["y"])])] = float(r["dockq"]) if r["dockq"] else 0.0
for (a, b), v in list(one_way.items()):
    if a[0] != b[0]:
        A[(a, b)] = (v + one_way[(b, a)]) / 2
nat, fit = {}, []
for r in csv.DictReader(open(D + "scores/dockq_nat.csv")):
    if r["iface"] == CASE and (r["model_x"], r["x"]) in ids:
        nat[ids[(r["model_x"], r["x"])]] = float(r["dockq"])
        fit.append(max(float(r["ca_rmsd_A"]), float(r["ca_rmsd_B"])))
# the same-seed pairs of two models must give the values of the result file
for r in case_between:
    a, b = (r["model_x"], r["tag"]), (r["model_y"], r["tag"])
    assert abs(A[(a, b)] - float(r["A"])) < 6e-4, (a, b, A[(a, b)], r["A"])
F = "Fig. 1a, the missed case (%s)" % CASE
off = [A[(a, b)] for a in order for b in order if a < b]
pr(F, "pairs of two models", "largest %.3f of %d pairs" % (max(A[(a, b)] for a in order for b in order if a[0] < b[0]), 75), "data/allpairs_2026-11-11/dockq_A25x25.csv.gz", "rows of the case, top predictions of seeds 1 to 5, mean of the two directions")
for m in MODELS:
    w = [A[(a, b)] for a in order for b in order if a < b and a[0] == b[0] == m]
    pr(F, "pairs of runs, " + m, "%d of %d at least 0.23" % (sum(x >= 0.23 for x in w), len(w)), "data/a12_checks_2026-10-23/same_way_pairs.csv", "within rows of the case")
NAT_MAX = pr(F, "against the experiment", "%.3f" % max(nat.values()), "data/scores/dockq_nat.csv", "rows of the case, top predictions of seeds 1 to 5")
assert len(nat) == 15 and len(fit) == 15
pr(F, "fit of the single chains", "largest CA RMSD %.1f A" % max(fit), "data/scores/dockq_nat.csv", "ca_rmsd_A, ca_rmsd_B of the rows of the case, top predictions of seeds 1 to 5")

# the grid of Fig. 1b: the missed case, five runs of each model, the DockQ between two top predictions
NAMES = {"B2": "Boltz-2", "C1": "Chai-1", "P1": "Protenix-v1"}
COL = {"B2": "cbblue", "C1": "cbred", "P1": "cbgreen"}
L = ["% made by displays.py; do not edit", "\\begin{tikzpicture}[x=0.21cm,y=0.21cm]"]
for i_, a in enumerate(order):
    for j_, b in enumerate(order):
        v = 1.0 if a == b else A[(a, b)]
        L.append("\\fill[black!%d] (%d,%d) rectangle ++(1,-1);" % (round(100 * max(0.0, min(1.0, v))), j_, -i_))
L.append("\\draw[black!40, line width=0.2pt] (0,0) grid (15,-15);")
for k_, m in enumerate(MODELS):
    L.append("\\draw[line width=0.7pt] (%d,%d) rectangle ++(5,-5);" % (5 * k_, -5 * k_))
    L.append("\\node[font=\\tiny, rotate=90, anchor=south, inner sep=1.5pt, text=%s] at (0,%.1f) {%s};" % (COL[m], -5 * k_ - 2.5, NAMES[m]))
    L.append("\\draw[%s, line width=1.6pt] (%.2f,-15.45) -- (%.2f,-15.45);" % (COL[m], 5 * k_ + 0.15, 5 * k_ + 4.85))
L += ["\\node[font=\\tiny, anchor=south, inner sep=1.5pt] at (7.5,1.9) {DockQ between two predictions};",
      "\\shade[left color=white, right color=black] (4.5,0.7) rectangle (10.5,1.6);",
      "\\draw[black!40, line width=0.2pt] (4.5,0.7) rectangle (10.5,1.6);",
      "\\node[font=\\tiny, anchor=east, inner sep=2pt] at (4.5,1.15) {0};",
      "\\node[font=\\tiny, anchor=west, inner sep=2pt] at (10.5,1.15) {1};", "\\end{tikzpicture}"]
with open(OUT + "fig1_grid.tex", "w") as fh:
    fh.write("\n".join(L) + "\n")
pr("Fig. 1b", "the grid", "15 by 15 cells (drawn)", "data/allpairs_2026-11-11/dockq_A25x25.csv.gz; data/a12_checks_2026-10-23/same_way_pairs.csv", "rows of %s, top predictions of seeds 1 to 5" % CASE)

# ---------------------------------------------------------------- Fig. 2
F = "Fig. 2a"
sets = [("Main", "main-endpoints.json", {k: main["E2"]["auroc"][k] for k in ("iptm", "A", "iptm+A")}),
        ("Newer", "newer-interfaces.csv", {k: dict(zip(("est", "lo", "hi"), NI[G434][q])) for k, q in (("iptm", "pooled AUROC of ipTM"), ("A", "pooled AUROC of agreement"), ("iptm+A", "pooled AUROC of ipTM with agreement"))}),
        ("Familiar", "control-endpoints.json", {k: ctl["E2"]["auroc"][k] for k in ("iptm", "A", "iptm+A")})]
series = (("iptm", "confidence", "black!55", "*", -0.22), ("A", "agreement", "cbblue", "square*", 0.0), ("iptm+A", "both", "black", "diamond*", 0.22))
with open(OUT + "fig2a.tex", "w") as fh:
    fh.write("""%% made by displays.py; do not edit
\\begin{tikzpicture}
\\begin{axis}[width=5.6cm, height=4.4cm, ymin=0.70, ymax=1.0, xmin=0.5, xmax=3.5, xtick={1,2,3}, xticklabels={Main,Newer,Familiar},
  ylabel={AUROC}, tick label style={font=\\scriptsize}, label style={font=\\scriptsize}, axis lines*=left, ytick={0.7,0.8,0.9,1.0},
  legend style={font=\\scriptsize, draw=none, at={(0.5,1.02)}, anchor=south, legend columns=3, /tikz/every even column/.append style={column sep=3pt}},
  error bars/y dir=both, error bars/y explicit, error bars/error bar style={line width=0.5pt}]
""")
    for key, name, colour, mark, shift in series:
        pts = []
        for i, (label, src, vals) in enumerate(sets):
            v = vals[key]
            pr(F, "%s, %s" % (label, name), "%.3f [%.3f, %.3f] (drawn)" % (v["est"], v["lo"], v["hi"]), src, ("E2.auroc." + key) if src.endswith("json") else G434 + " | pooled AUROC")
            pts.append("(%.2f,%.4f) +- (0,%.4f) -= (0,%.4f)" % (i + 1 + shift, v["est"], v["hi"] - v["est"], v["est"] - v["lo"]))
        fh.write("\\addplot[only marks, mark=%s, mark size=1.6pt, color=%s] coordinates {%s};\n\\addlegendentry{%s}\n" % (mark, colour, " ".join(pts), name))
    fh.write("\\end{axis}\n\\end{tikzpicture}\n")

F = "Fig. 2b"
dc = J("direct-contrasts.json")
with open(OUT + "fig2b.tex", "w") as fh:
    fh.write("""%% made by displays.py; do not edit
\\begin{tikzpicture}
\\begin{axis}[width=5.6cm, height=4.4cm, ymin=-0.1, ymax=0.3, xmin=0.5, xmax=3.5, xtick={1,2,3}, xticklabels={Boltz-2,Chai-1,Protenix-v1},
  ylabel={AUROC, agreement $-$ confidence}, tick label style={font=\\scriptsize}, label style={font=\\scriptsize}, axis lines*=left, ytick={-0.1,0,0.1,0.2,0.3},
  legend style={font=\\scriptsize, draw=none, at={(0.5,1.02)}, anchor=south, legend columns=2, /tikz/every even column/.append style={column sep=3pt}},
  error bars/y dir=both, error bars/y explicit, error bars/error bar style={line width=0.5pt}]
\\draw[black!50, line width=0.4pt] (axis cs:0.5,0) -- (axis cs:3.5,0);
""")
    pts = []
    for i, m in enumerate(MODELS):
        v = dc[m + "_A_minus_iptm"]
        pr(F, "main set, " + m, "%+.3f [%+.3f, %+.3f] (drawn)" % (v["est"], v["lo"], v["hi"]), "direct-contrasts.json", m + "_A_minus_iptm")
        pts.append("(%.2f,%.4f) +- (0,%.4f) -= (0,%.4f)" % (i + 1 - 0.13, v["est"], v["hi"] - v["est"], v["est"] - v["lo"]))
    fh.write("\\addplot[only marks, mark=*, mark size=1.6pt, color=black] coordinates {%s};\n\\addlegendentry{main set}\n" % " ".join(pts))
    pts = []
    for i, name in enumerate(NAMES3):
        q = "agreement alone minus ipTM alone, " + name
        v, lo, hi = NI[G434][q]
        pr(F, "newer set, " + name, "%+.3f [%+.3f, %+.3f] (drawn)" % (v, lo, hi), "newer-interfaces.csv", G434 + " | " + q)
        pts.append("(%.2f,%.4f) +- (0,%.4f) -= (0,%.4f)" % (i + 1 + 0.13, v, hi - v, v - lo))
    fh.write("\\addplot[only marks, mark=o, mark size=1.6pt, color=black] coordinates {%s};\n\\addlegendentry{newer set$^\\dagger$}\n" % " ".join(pts))
    fh.write("\\end{axis}\n\\end{tikzpicture}\n")

with open(TRACE, "w") as fh:
    fh.write("display\tcell\tprinted\tfile\tkey\n")
    for t in trace:
        fh.write("\t".join(t) + "\n")
print("wrote", len(trace), "traced values;", len(rows), "rows of Table 1")
for r in rows:
    print(" | ".join(x.replace("\\,{\\scriptsize", " ").replace("}", "").replace("\\,", " ").replace("\\quad ", "  ") for x in r))
