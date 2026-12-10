"""X1 summary: tables and grades by the reading rules of docs/discussion/log.md, 2026-12-05 19:25 +07 (fixed before
any number). Reads the job outputs copied from the server into <dir> and writes <dir>/x1_summary.md.
Usage: python3 -I x1_collect.py <dir>
"""
import json
import os
import sys

M3 = ("B2", "C1", "P1")
M5 = ("B2", "C1", "P1", "O3", "R3")
NM = {"B2": "Boltz-2", "C1": "Chai-1", "P1": "Protenix-v1", "O3": "OpenFold3 p2", "R3": "RoseTTAFold3"}


def f3(d):
    return f"{d['est']:.3f} [{d['lo']:.3f}, {d['hi']:.3f}]"


def pts(d):
    return f"{100 * d['est']:+.1f} [{100 * d['lo']:+.1f}, {100 * d['hi']:+.1f}]"


def pc(d):
    return f"{100 * d['est']:.1f}% [{100 * d['lo']:.1f}, {100 * d['hi']:.1f}]"


def g_c1(pairs_jmp, b_over_w):
    a = "holds" if all(d["lo"] > 0 for d in pairs_jmp) else "not shown for every pair"
    b = "holds" if b_over_w["est"] >= 0.8 else "does not hold"
    return f"fail together: {a}; nearly as often as two seeds (B/W >= 0.8): {b}"


def g_c2(sw):
    if "between" not in sw:
        return "not computable (no joint failures or no within-model double failures)"
    d = sw["within - between"]
    if d["lo"] > 0 and sw["between"]["est"] <= 0.25:
        return "holds"
    if d["lo"] > 0:
        return "weakened (share above 0.25)"
    return "fails (within minus between interval includes 0 or is below)"


def g_c7(d):
    return "holds" if d["lo"] > 0 else ("weakened (interval includes 0)" if d["est"] > 0 else "fails")


def g_c3(d):
    return "holds" if d["lo"] > 0 else ("not shown (interval includes 0)" if d["est"] > 0 else "reversed or zero")


def g_seed(d1, d2):
    if (d1["est"] > 0) != (d2["est"] > 0):
        return "contradicts"
    ex1 = d1["lo"] > 0 or d1["hi"] < 0
    ex2 = d2["lo"] > 0 or d2["hi"] < 0
    return "weaker" if ex1 and not ex2 else "consistent"


def block(D, tag, seeds_key):
    ep = json.load(open(f"{D}/ep/endpoints_{tag}.json"))
    ln = json.load(open(f"{D}/ep/lines_{tag}.json"))
    sd = json.load(open(f"{D}/extra.json"))["seeds"][seeds_key]
    return ep, ln, sd


def lines_md(ep, ln, sd, models=M3, pooled=None, flags=None, pairwise=None, gpm=None):
    out = []
    n = ep["n_interfaces"] if ep else pairwise["n"]
    sr = ep["success_rate"] if ep else pairwise["fraction_correct"]
    out.append("| (a) fraction correct | " + "; ".join(f"{NM[m]} {pc(sr[m])}" for m in models) + " |")
    E1 = ep["E1"] if ep else pairwise
    jmp = []
    for k, v in E1.items():
        if k in ("all_three_fail", "fraction_correct", "all_fail", "n") or not isinstance(v, dict):
            continue
        m, nn = k.split("-")
        jmp.append(v["joint_minus_product"])
        out.append(f"| (b1) {NM[m]} / {NM[nn]} | joint {pc(v['joint_failure'])} vs product {pc(v['product_of_marginals'])}; "
                   f"ratio {v['joint_failure']['est'] / v['product_of_marginals']['est']:.2f}; joint - product "
                   f"{pts(v['joint_minus_product'])} points; joint failures {v['n_both_fail']}, agreeing {v['n_both_fail_agree']} |")
    out.append(f"| (b1) two seeds of one model | W {pc(sd['within_joint_W'])}; B {pc(sd['between_joint_B'])}; W - B "
               f"{pts(sd['W_minus_B'])} points; B/W {sd['B_over_W']['est']:.2f}; W ratio {sd['within_ratio']['est']:.2f}, "
               f"B ratio {sd['between_ratio']['est']:.2f} |")
    sw = sd["same_wrong_answer"]
    if "between" in sw:
        out.append(f"| (b2) same wrong answer | between models {sw['between']['k']} of {sw['between']['n']} "
                   f"{pc(sw['between'])}; one model, seeds 1 and 2 {sw['within']['k']} of {sw['within']['n']} "
                   f"{pc(sw['within'])}; within - between {pts(sw['within - between'])} points |")
    else:
        out.append(f"| (b2) same wrong answer | {sw} |")
    fl = ln["flags"] if ln else flags
    s = fl["signals"]["iptm"]
    out.append(f"| (c) rule, no labels | flags {fl['rule_flags']} of {fl['n_top1']}; wrong among flags {fl['rule_caught']}; "
               f"catches {fl['rule_caught']} of {fl['n_fail']} failures ({100 * fl['rule_recall']:.0f}%); as many lowest ipTM "
               f"catch {s['caught']} ({100 * s['recall']:.0f}%); rule - ipTM {pts(s['rule_minus_signal_recall'])} points; "
               f"rule - r_m {pts(fl['signals']['r']['rule_minus_signal_recall'])} |")
    E2 = ep["E2"] if ep else pooled
    au = E2["auroc"]
    gain = E2["delta1_iptmA_minus_iptm"] if ep else E2["gain_over_iptm"]
    out.append(f"| (d) pooled AUROC | A {f3(au['A'])}; ipTM {f3(au['iptm'])}; ipTM+A {f3(au['iptm+A'])}; gain over ipTM "
               f"{f3(gain)} ({E2['n_pairs']} top-1s, {E2['n_fail']} failures) |")
    gp = ln["gain_per_model"] if ln else gpm
    out.append("| (d) per model | " + "; ".join(
        f"{NM[m]}: A {gp[m]['auroc_A']['est']:.3f}, ipTM {gp[m]['auroc_iptm']['est']:.3f}, gain {f3(gp[m]['gain'])}"
        for m in models) + " |")
    grades = {"C1": g_c1(jmp, sd["B_over_W"]), "C2": g_c2(sw), "C7": g_c7(s["rule_minus_signal_recall"]),
              "C3": g_c3(gain) + f"; per model, interval above 0: {sum(gp[m]['gain']['lo'] > 0 for m in models)} of {len(models)}"}
    return n, out, grades, {"gain": gain, "rule": s["rule_minus_signal_recall"],
                            "share_diff": sw.get("within - between"), "jmp": jmp}


def main():
    D = sys.argv[1]
    md = ["# X1 summary (generated by scripts/x1_collect.py; grades by the rule of log 2026-12-05 19:25 +07)", ""]
    heads = {}
    for kind in ("all", "homo", "hetero"):
        for s in (1, 2):
            tag = f"s{s}_{kind}_all"
            ep, ln, sd = block(D, tag, tag)
            n, out, gr, hd = lines_md(ep, ln, sd)
            heads[(kind, s)] = hd
            md += [f"## Main lines: {kind} interfaces, seed {s} (n = {n}, entries {ep['n_entries']})", "",
                   "| Line | Value [95% interval] |", "| --- | --- |"] + out + [""]
            md += [f"- Grade {k}: {v}" for k, v in gr.items()] + [""]
        h1, h2 = heads[(kind, 1)], heads[(kind, 2)]
        rep = {"gain over ipTM": g_seed(h1["gain"], h2["gain"]), "rule - ipTM": g_seed(h1["rule"], h2["rule"])}
        if h1["share_diff"] and h2["share_diff"]:
            rep["within - between share"] = g_seed(h1["share_diff"], h2["share_diff"])
        rep.update({f"joint - product, pair {j + 1}": g_seed(a, b) for j, (a, b) in enumerate(zip(h1["jmp"], h2["jmp"]))})
        md += [f"- Seed 2 against seed 1 ({kind}): " + "; ".join(f"{k} {v}" for k, v in rep.items()), ""]
    for sset, label in (("stable", "(g) PISA stable"), ("simhi", "(h) similarity 0.5 or more"), ("simlo", "(h) similarity below 0.5")):
        tag = f"s1_all_{sset}"
        ep, ln, sd = block(D, tag, tag)
        n, out, gr, _ = lines_md(ep, ln, sd)
        md += [f"## Secondary {label} (seed 1, n = {n}, entries {ep['n_entries']})", "",
               "| Line | Value [95% interval] |", "| --- | --- |"] + out + [""] + [f"- Grade {k}: {v}" for k, v in gr.items()] + [""]
    ex = json.load(open(f"{D}/extra.json"))
    h = ex["similarity_gain_below_minus_above"]
    md += [f"- (h) gain over ipTM, below 0.5 minus 0.5 or more: {f3(h)} ({h['entries']} entries)", ""]
    e = ex["equal_cost"]
    md += ["## Secondary (e): a second run of the same model against a second model (seed-1 top-1s, all interfaces)", "",
           "| Set | AUROC, agreement with other models (A_m) | AUROC, agreement with own seed-2 top-1 | Other minus own seed 2 |",
           "| --- | --- | --- | --- |"]
    for k in ("pooled",) + M3:
        v = e[k]
        md.append(f"| {NM.get(k, k)} | {f3(v['auroc_other_model'])} | {f3(v['auroc_second_seed'])} | {f3(v['other_minus_second_seed'])} |")
    md.append("")
    fv = json.load(open(f"{D}/five/lines_five.json"))
    pw = dict(fv["pairwise"], n=434)
    n, out, gr, _ = lines_md(None, None, fv["seeds"], models=M5, pooled=fv["pooled"], flags=fv["flags"], pairwise=pw,
                           gpm=fv["gain_per_model"])
    gp = fv["gain_per_model"]
    out[-1] = "| (d) per model | " + "; ".join(f"{NM[m]}: A {gp[m]['auroc_A']['est']:.3f}, ipTM {gp[m]['auroc_iptm']['est']:.3f}, "
                                           f"gain {f3(gp[m]['gain'])}" for m in M5) + " |"
    gr["C3"] = g_c3(fv["pooled"]["gain_over_iptm"]) + f"; per model, interval above 0: {sum(gp[m]['gain']['lo'] > 0 for m in M5)} of 5"
    md += ["## Secondary (f): five models (seed 1, all 434)", "", "| Line | Value [95% interval] |", "| --- | --- |"] + out + [""]
    md += [f"- Grade {k}: {v}" for k, v in gr.items()] + [f"- All five fail at seed 1: {fv['pairwise']['all_fail']}", ""]
    open(f"{D}/x1_summary.md", "w").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
