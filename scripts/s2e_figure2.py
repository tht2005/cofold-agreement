"""Figure 2 of S2 (E+): (A) delta1 per arm, novel against familiar, by kind; (B) novel - familiar for every check.

Reads arm_checks.json from s2e_arm_checks.py.
Usage: python -I s2e_figure2.py <arm_checks.json> <out_prefix>
Writes <out_prefix>.pdf and <out_prefix>.png.
"""
import json
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ARM = {"novel": ("novel (core)", "#2a78d6"), "familiar": ("familiar (E+)", "#eb6834")}
INK, INK2, MUTED, GRID = "#0b0b0b", "#52514e", "#8a8984", "#e4e3df"
KINDS = ("all", "hetero", "homo")
CHECKS = {"A_unmatched": "unmatched", "B_size_matched": "size-matched", "ligand_free_core": "core w/o ligands"}

plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "axes.edgecolor": MUTED,
                     "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.spines.top": False, "axes.spines.right": False})


def interval(ax, v, y, color, ms=6):
    ax.plot([v[1], v[2]], [y, y], color=color, lw=1.6, solid_capstyle="round")
    ax.plot(v[0], y, "o", ms=ms, color=color, mec="white", mew=0.8)


def panel_a(ax, res):
    for i, k in enumerate(KINDS):
        v = res["A_unmatched"][k]["delta1"]
        for dy, arm in ((0.15, "novel"), (-0.15, "familiar")):
            interval(ax, v[arm], len(KINDS) - 1 - i + dy, ARM[arm][1])
        n = res["A_unmatched"][k]
        ax.text(-0.13, len(KINDS) - 1 - i - 0.42, f"n = {n['n_novel']} / {n['n_familiar']}", fontsize=6, color=MUTED)
    for arm, (lab, c) in ARM.items():
        ax.plot([], [], "o-", color=c, ms=5, lw=1.6, mec="white", label=lab)
    ax.axvline(0, color=MUTED, lw=0.8)
    ax.set_yticks(range(len(KINDS)), list(reversed(KINDS)))
    ax.set_xlim(-0.14, 0.42)
    ax.set_ylim(-0.6, len(KINDS) - 0.4)
    ax.set_xlabel(r"$\Delta_1$ = AUROC(ipTM$\oplus$A) $-$ AUROC(ipTM)")
    ax.grid(axis="x", color=GRID, lw=0.6)
    ax.legend(loc="lower right", frameon=False, fontsize=6.5, handletextpad=0.3, borderaxespad=0.1)
    ax.set_title("A  Agreement's gain over ipTM", loc="left", fontsize=8.5, color=INK, fontweight="bold")


def panel_b(ax, res):
    labels, y = [], 0
    for sec, name in reversed(list(CHECKS.items())):
        for k in reversed(KINDS):
            v = res[sec][k]["delta1"]["novel_minus_familiar"]
            lead = k == "all" and sec != "ligand_free_core"  # the two pre-stated overall rows
            interval(ax, v, y, INK if lead else INK2, ms=6.5 if lead else 5)
            ax.text(0.46, y, f"{v[0]:+.2f}", va="center", fontsize=6.5, color=INK2,
                    fontweight="bold" if lead else "normal")
            labels.append(f"{name}, {k}")
            y += 1
        y += 0.5
    ticks = [t for g in range(3) for t in (g * 3.5 + j for j in range(3))]
    ax.set_yticks(ticks, labels, fontsize=6.5)
    ax.axvline(0, color=MUTED, lw=0.8)
    ax.set_xlim(-0.08, 0.5)
    ax.set_xlabel(r"$\Delta_1$(novel) $-$ $\Delta_1$(familiar)")
    ax.grid(axis="x", color=GRID, lw=0.6)
    ax.set_title("B  Novel minus familiar", loc="left", fontsize=8.5, color=INK, fontweight="bold")


def main():
    res = json.load(open(sys.argv[1]))
    out = sys.argv[2]
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 2.9), gridspec_kw={"width_ratios": [1, 1.05], "wspace": 0.7})
    panel_a(axes[0], res)
    panel_b(axes[1], res)
    fig.savefig(f"{out}.pdf", bbox_inches="tight")
    fig.savefig(f"{out}.png", dpi=220, bbox_inches="tight")


if __name__ == "__main__":
    main()
