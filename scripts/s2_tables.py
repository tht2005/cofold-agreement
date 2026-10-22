"""Write the S2 results tables as LaTeX, straight from s2_endpoints.py's JSON (no hand copying).

Usage: python -I s2_tables.py <endpoints_dir> <out.tex>
Defines \\input-able table bodies: \\STwoTableAUROC, \\STwoTableEone, \\STwoTableEthree, \\STwoTableRobust,
and the agreement counts quoted in the text (from per_target_primary.csv): \\STwoAgreeAny, \\STwoAgreeNone (per
model-target top-1: agrees with at least one / no other model), \\STwoPairAgree, \\STwoPairDisagree (per ordered model
pair), \\STwoAllAgree, \\STwoAllAgreeMedoid, \\STwoNoneAgree, \\STwoNoneAgreeAny.
"""
import csv
import itertools
import json
import sys

MODELS = ("B2", "C1", "P1")
NAMES = {"B2": "Boltz-2", "C1": "Chai-1", "P1": "Protenix-v1"}
SUCCESS = AGREE = 0.23  # as in s2_endpoints.py


def f(d, pct=False, signed=False):
    k = 100 if pct else 1
    p = 1 if pct else 3
    s = "+" if signed else ""
    return f"{k * d['est']:{s}.{p}f} [{k * d['lo']:.{p}f}, {k * d['hi']:.{p}f}]".replace("-", "$-$")


def main():
    d, out = sys.argv[1:3]
    R = {t: json.load(open(f"{d}/endpoints_{t}.json")) for t in ("primary", "K25", "medium", "homo", "hetero")}
    P = R["primary"]
    L = []
    # Table 1: AUROC
    rows = [("ipTM", "iptm"), ("within-model consensus $C$", "C"), ("between-model agreement $A$", "A"),
            ("ipTM$\\oplus C$", "iptm+C"), ("ipTM$\\oplus A$", "iptm+A")]
    body = []
    for lab, k in rows:
        cells = [f(P["E2"]["auroc"][k])] + [f(P["E2"]["per_model"][m][k]) for m in MODELS]
        body.append(f"{lab} & " + " & ".join(cells) + r" \\")
    body.append(r"\midrule")
    body.append(r"$\Delta_1$ = ipTM$\oplus A$ $-$ ipTM & " + f(P["E2"]["delta1_iptmA_minus_iptm"], signed=True) + r" & & & \\")
    body.append(r"$\Delta_2$ = ipTM$\oplus A$ $-$ ipTM$\oplus C$ & " + f(P["E2"]["delta2_iptmA_minus_iptmC"], signed=True) + r" & & & \\")
    nf = P["E2"]["n_fail"]
    L.append(r"\newcommand{\STwoTableAUROC}{" + "\n".join(body) + "}")
    L.append(r"\newcommand{\STwoAUROCheader}{\textbf{Signal} & \textbf{Pooled} (" + str(P["E2"]["n_pairs"]) + f"; {nf} fail) & "
             + " & ".join(f"\\textbf{{{NAMES[m]}}} ({P['E2']['per_model'][m]['n_fail']})" for m in MODELS) + r" \\}")
    # E1
    body = []
    for pair, v in P["E1"].items():
        if pair == "all_three_fail":
            continue
        a, b = pair.split("-")
        body.append(f"{NAMES[a]}--{NAMES[b]} & {f(v['joint_failure'])} & {f(v['product_of_marginals'])} & "
                    f"{f(v['kappa'])} & {f(v['spearman_q'])} & {v['n_both_fail_agree']}/{v['n_both_fail']} "
                    f"({100 * v['agree_on_wrong']['est']:.0f}\\%) \\\\")
    L.append(r"\newcommand{\STwoTableEone}{" + "\n".join(body) + "}")
    # E3
    names = [("random", "random model (expectation)"), ("always_B2", "always Boltz-2"), ("always_C1", "always Chai-1"),
             ("always_P1", "always Protenix-v1"), ("max_iptm", "highest ipTM"), ("max_rank_iptm", "highest rank-transformed ipTM $r_m$"),
             ("max_C", "highest $C_m$"), ("medoid_max_A", "medoid (highest $A_m$)"), ("oracle", "oracle (any model right)")]
    body = [f"{lab} & {f(P['E3'][k], pct=True)} \\\\" for k, lab in names]
    body.append(r"\midrule")
    body.append(r"medoid $-$ highest $r_m$ (primary contrast), points & " + f(P["E3"]["medoid_minus_max_rank_iptm"], pct=True, signed=True) + r" \\")
    body.append(r"medoid $-$ highest $C_m$, points & " + f(P["E3"]["medoid_minus_max_C"], pct=True, signed=True) + r" \\")
    L.append(r"\newcommand{\STwoTableEthree}{" + "\n".join(body) + "}")
    # robustness
    body = []
    for t, lab in (("primary", "primary (seed 1, $\\ge 0.23$)"), ("K25", "$K=25$ samples"), ("medium", "success $\\ge 0.49$"),
                   ("homo", "homo only"), ("hetero", "hetero only")):
        r = R[t]
        e1 = [v for k, v in r["E1"].items() if k != "all_three_fail"]
        ag = sum(v["n_both_fail_agree"] for v in e1)
        bf = sum(v["n_both_fail"] for v in e1)
        kap = sum(v["kappa"]["est"] for v in e1) / 3
        body.append(f"{lab} & {r['n_interfaces']} & {r['E1']['all_three_fail']['n']} & {kap:.2f} & "
                    f"{ag}/{bf} & {f(r['E2']['delta1_iptmA_minus_iptm'], signed=True)} & "
                    f"{f(r['E2']['delta2_iptmA_minus_iptmC'], signed=True)} & "
                    f"{f(r['E3']['medoid_minus_max_rank_iptm'], pct=True, signed=True)} \\\\")
    L.append(r"\newcommand{\STwoTableRobust}{" + "\n".join(body) + "}")
    # agreement counts quoted in the text
    T = list(csv.DictReader(open(f"{d}/per_target_primary.csv")))
    A = lambda r, m, n: float(r["A_" + "".join(sorted((m, n), key=MODELS.index))])
    y = lambda r, m: float(r[f"q_{m}"]) >= SUCCESS
    frac = lambda v: f"{100 * sum(v) / len(v):.0f}\\% ({sum(v)}/{len(v)})"
    any_ = [y(r, m) for r in T for m in MODELS if any(A(r, m, n) >= AGREE for n in MODELS if n != m)]
    none_ = [y(r, m) for r in T for m in MODELS if not any(A(r, m, n) >= AGREE for n in MODELS if n != m)]
    pair_a = [y(r, m) for r in T for m, n in itertools.permutations(MODELS, 2) if A(r, m, n) >= AGREE]
    pair_d = [y(r, m) for r in T for m, n in itertools.permutations(MODELS, 2) if A(r, m, n) < AGREE]
    all3 = [r for r in T if all(A(r, m, n) >= AGREE for m, n in itertools.combinations(MODELS, 2))]
    no2 = [r for r in T if all(A(r, m, n) < AGREE for m, n in itertools.combinations(MODELS, 2))]
    medoid = lambda r: max(MODELS, key=lambda m: float(r[f"A_{m}"]))  # ties: first in MODELS, as np.argmax
    for name, val in (("AgreeAny", frac(any_)), ("AgreeNone", frac(none_)), ("PairAgree", frac(pair_a)),
                      ("PairDisagree", frac(pair_d)), ("AllAgree", len(all3)),
                      ("AllAgreeMedoid", sum(y(r, medoid(r)) for r in all3)), ("NoneAgree", len(no2)),
                      ("NoneAgreeAny", sum(any(y(r, m) for m in MODELS) for r in no2))):
        L.append(f"\\newcommand{{\\STwo{name}}}{{{val}}}")
    open(out, "w").write("% generated by scripts/s2_tables.py from data/endpoints/*.json; do not edit\n" + "\n".join(L) + "\n")


if __name__ == "__main__":
    main()
