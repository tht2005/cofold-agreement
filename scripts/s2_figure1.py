"""Figure 1 of S2: (a) error dependence, (b) calibration of the three signals, (c) selection.

Reads endpoints_<tag>.json and per_target_<tag>.csv from s2_endpoints.py.
Usage: python -I s2_figure1.py <endpoints_dir> <out_prefix> [tag]
Writes <out_prefix>.pdf and <out_prefix>.png.
"""
import csv
import json
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import rankdata

MODELS = ("B2", "C1", "P1")
NAMES = {"B2": "Boltz-2", "C1": "Chai-1", "P1": "Protenix-v1"}
SIG = {"iptm": ("ipTM", "#2a78d6"), "C": ("consensus C", "#eb6834"), "A": ("agreement A", "#1baf7a")}
INK, INK2, MUTED, GRID = "#0b0b0b", "#52514e", "#8a8984", "#e4e3df"
N_BOOT = 2000

plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "axes.edgecolor": MUTED,
                     "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.spines.top": False, "axes.spines.right": False})


def panel_a(ax, res):
    pairs = [k for k in res["E1"] if k != "all_three_fail"]
    for j, p in enumerate(pairs):
        d = res["E1"][p]
        yv = len(pairs) - 1 - j
        for key, mk, face, lab, dy in (("joint_failure", "o", INK, "both fail", 0.12),
                                       ("product_of_marginals", "o", "white", "if independent", -0.12)):
            v = d[key]
            ax.plot([v["lo"], v["hi"]], [yv + dy] * 2, color=INK2, lw=1.2, solid_capstyle="round")
            ax.plot(v["est"], yv + dy, mk, ms=6, mfc=face, mec=INK, mew=1.2, label=lab if j == 0 else None)
    ax.set_yticks(range(len(pairs)))
    ax.set_yticklabels([f"{' – '.join(NAMES[m] for m in p.split('-'))}\n"
                        f"κ {res['E1'][p]['kappa']['est']:.2f}; same wrong answer "
                        f"{res['E1'][p]['n_both_fail_agree']}/{res['E1'][p]['n_both_fail']}"
                        for p in reversed(pairs)], fontsize=6.5)
    ax.set_xlim(0, 0.62)
    ax.set_xlabel("fraction of interfaces")
    ax.grid(axis="x", color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.set_ylim(-0.5, len(pairs) - 0.05)
    ax.legend(loc="upper right", frameon=False, fontsize=6.5, handletextpad=0.3, borderaxespad=0.1)
    ax.set_title("a  Joint failures", loc="left", fontsize=8.5, color=INK, fontweight="bold")


def panel_b(ax, T):
    y = np.array([T[k][f"y_{m}"] for k in range(len(T)) for m in MODELS], float)
    ent = np.array([T[k]["entry"] for k in range(len(T)) for m in MODELS])
    ents = sorted(set(ent))
    groups = [np.flatnonzero(ent == e) for e in ents]
    rng = np.random.default_rng(1)
    edges = np.linspace(0, 1, 6)
    xs = (edges[:-1] + edges[1:]) / 2
    for s, (lab, color) in SIG.items():
        v = np.array([T[k][f"{s}_{m}"] for k in range(len(T)) for m in MODELS], float)
        pct = rankdata(v) / len(v)
        b = np.clip(np.digitize(pct, edges[1:-1]), 0, 4)
        rate = lambda ix: np.array([y[ix][b[ix] == q].mean() if (b[ix] == q).any() else np.nan for q in range(5)])
        boots = np.array([rate(np.concatenate([groups[j] for j in rng.integers(0, len(groups), len(groups))]))
                          for _ in range(N_BOOT)])
        lo, hi = np.nanpercentile(boots, [2.5, 97.5], axis=0)
        est = rate(np.arange(len(y)))
        ax.fill_between(xs, lo, hi, color=color, alpha=0.12, lw=0)
        ax.plot(xs, est, "-o", color=color, lw=2, ms=4.5, mec="white", mew=0.8)
        ax.plot([], [], "-o", color=color, lw=2, ms=4.5, mec="white", label=lab)
    ax.legend(loc="lower right", frameon=False, fontsize=6.5, handlelength=1.4, borderaxespad=0.1)
    ax.set_xlim(0, 1.0)
    ax.set_ylim(0, 1.02)
    ax.set_xticks(xs)
    ax.set_xticklabels(["Q1", "Q2", "Q3", "Q4", "Q5"])
    ax.set_xlabel("quintile of the signal (pooled)")
    ax.set_ylabel("fraction correct (DockQ ≥ 0.23)")
    ax.grid(axis="y", color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.set_title("b  Signal vs. correctness", loc="left", fontsize=8.5, color=INK, fontweight="bold")


def panel_c(ax, res):
    order = [("random", "random"), ("max_iptm", "max ipTM"), ("max_rank_iptm", "max ipTM rank"),
             ("max_C", "max C"), ("medoid_max_A", "medoid (max A)"), ("oracle", "oracle")]
    color = {"max_iptm": SIG["iptm"][1], "max_rank_iptm": SIG["iptm"][1], "max_C": SIG["C"][1],
             "medoid_max_A": SIG["A"][1]}
    for j, (k, lab) in enumerate(order):
        v = res["E3"][k]
        yv = len(order) - 1 - j
        c = color.get(k, INK2)
        ax.plot([v["lo"], v["hi"]], [yv, yv], color=c, lw=1.6, solid_capstyle="round")
        ax.plot(v["est"], yv, "o", ms=6, color=c, mec="white", mew=0.8)
        ax.text(v["hi"] + 0.01, yv, f"{100 * v['est']:.0f}%", va="center", fontsize=6.5, color=INK2)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([lab for _, lab in reversed(order)])
    lo = min(res["E3"][k]["lo"] for k, _ in order)
    ax.set_xlim(max(0, lo - 0.08), 1.0)
    ax.set_xlabel("fraction correct, picked top-1")
    ax.grid(axis="x", color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.set_title("c  Selection", loc="left", fontsize=8.5, color=INK, fontweight="bold")


def main():
    d, out = sys.argv[1:3]
    tag = sys.argv[3] if len(sys.argv) > 3 else "primary"
    res = json.load(open(f"{d}/endpoints_{tag}.json"))
    T = []
    for r in csv.DictReader(open(f"{d}/per_target_{tag}.csv")):
        T.append({k: (r[k] if k in ("iface", "entry", "kind") else float(r[k])) for k in r})
    fig, axes = plt.subplots(1, 3, figsize=(7.1, 2.7), gridspec_kw={"width_ratios": [1, 1, 0.85], "wspace": 0.75})
    panel_a(axes[0], res)
    panel_b(axes[1], T)
    panel_c(axes[2], res)
    fig.savefig(f"{out}.pdf", bbox_inches="tight")
    fig.savefig(f"{out}.png", dpi=220, bbox_inches="tight")


if __name__ == "__main__":
    main()
