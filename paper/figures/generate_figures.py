from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch


OUT = Path(__file__).resolve().parent
COLORS = {
    "ink": "#1f2933",
    "line": "#48677d",
    "blue": "#dceaf7",
    "green": "#dcefe9",
    "gold": "#f7e8c6",
    "gray": "#edf1f4",
    "curve": "#176e8c",
    "grid": "#d5e0e6",
}


def status_map():
    fig = plt.figure(figsize=(11.23, 6.10), dpi=100, facecolor="white")
    ax = fig.add_axes((0, 0, 1, 1))
    ax.set(xlim=(0, 11.23), ylim=(0, 6.10))
    ax.axis("off")

    def box(x, y, width, height, text, face, size=12, bold=False):
        patch = FancyBboxPatch(
            (x, y),
            width,
            height,
            boxstyle="round,pad=0.025,rounding_size=0.16",
            linewidth=1.7,
            edgecolor=COLORS["line"],
            facecolor=COLORS[face],
            zorder=2,
        )
        ax.add_patch(patch)
        ax.text(
            x + width / 2,
            y + height / 2,
            text,
            ha="center",
            va="center",
            color=COLORS["ink"],
            fontsize=size,
            fontweight="bold" if bold else "normal",
            linespacing=1.12,
            zorder=3,
        )

    box(
        0.39,
        4.76,
        3.20,
        0.96,
        "Released result\nCold-projected pairing bound",
        "blue",
        size=13,
        bold=True,
    )
    box(
        7.55,
        4.76,
        3.19,
        0.96,
        "Full-Gibbs pairing ceiling\nUnresolved",
        "gold",
        size=11.5,
        bold=True,
    )
    ax.add_patch(
        FancyArrowPatch(
            (3.60, 5.24),
            (7.53, 5.24),
            arrowstyle="-|>",
            mutation_scale=14,
            linewidth=1.4,
            color=COLORS["line"],
            zorder=1,
        )
    )
    ax.text(5.56, 5.55, "question", ha="center", va="center", fontsize=11.5, color=COLORS["line"])

    findings = (
        ("Five route estimates\nmeet specific\nobstructions", "gray"),
        ("Dimer tunnelling\nis bounded; lattice\nlocality is open", "blue"),
        ("Free kernel is\nbounded; histories\ndo not factorize", "green"),
        ("Hot weight has a\nquadratic floor in\nthe stated window", "green"),
        ("Charge order at\npositive temperature\nremains open", "gold"),
    )
    centers = []
    for index, (text, face) in enumerate(findings):
        x = 0.33 + index * 2.06
        width = 1.91
        box(x, 2.75, width, 1.25, text, face, size=11.5)
        centers.append(x + width / 2)

    for center in centers:
        ax.plot((center, center), (2.75, 2.10), color=COLORS["line"], linewidth=1.25, zorder=1)
    ax.plot((centers[0], centers[-1]), (2.10, 2.10), color=COLORS["line"], linewidth=1.25, zorder=1)
    ax.add_patch(
        FancyArrowPatch(
            (centers[2], 2.10),
            (centers[2], 1.84),
            arrowstyle="-|>",
            mutation_scale=14,
            linewidth=1.25,
            color=COLORS["line"],
            zorder=1,
        )
    )
    box(
        1.15,
        0.47,
        8.72,
        1.34,
        "Open: a normalized charged-skeleton influence bound\n"
        "Neither necessity nor sufficiency for the ceiling is proved.",
        "gold",
        size=13,
        bold=True,
    )
    ax.text(
        5.56,
        0.18,
        "Status map only: the arrows group topics and do not assert logical implication.",
        ha="center",
        va="center",
        fontsize=11.5,
        color=COLORS["ink"],
    )
    fig.savefig(OUT / "argument-map.pdf", facecolor="white")
    fig.savefig(OUT / "argument-map.png", dpi=100, facecolor="white")
    plt.close(fig)


def directed_kernel_bound():
    X = 20.0
    theta = np.linspace(0.2, 5.0, 700)
    log10_bound = (np.log(-np.expm1(-X * theta)) - X / np.tanh(theta / 4)) / np.log(10)

    fig = plt.figure(figsize=(11.23, 5.05), dpi=100, facecolor="white")
    ax = fig.add_axes((0.13, 0.17, 0.83, 0.77))
    ax.plot(theta, log10_bound, color=COLORS["curve"], linewidth=3.0)
    ax.set_xlim(0.15, 5.12)
    ax.set_ylim(-180, 0)
    ax.set_xticks([0.2, 1, 2, 3, 4, 5])
    ax.set_yticks(np.arange(-180, 1, 30))
    ax.set_xlabel(r"Inverse temperature in phonon units, $\theta = \beta\Omega$", fontsize=15, labelpad=7)
    ax.set_ylabel(r"$\log_{10}$ of normalized bound", fontsize=15, labelpad=7)
    ax.tick_params(axis="both", labelsize=14, colors=COLORS["ink"], length=4)
    ax.grid(True, which="major", color=COLORS["grid"], linewidth=0.9)
    ax.set_axisbelow(True)
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)
    for spine in ("left", "bottom"):
        ax.spines[spine].set_color(COLORS["ink"])
        ax.spines[spine].set_linewidth(1.0)
    fig.savefig(OUT / "directed-kernel-bound.pdf", facecolor="white")
    fig.savefig(OUT / "directed-kernel-bound.png", dpi=100, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    status_map()
    directed_kernel_bound()
