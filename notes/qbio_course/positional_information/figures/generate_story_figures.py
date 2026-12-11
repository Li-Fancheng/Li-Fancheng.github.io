"""Generate the hierarchy and minimal-model figures for the seven-chapter series.

Requires NumPy and Matplotlib. The calculated panels use illustrative parameters
and do not reproduce measurements or fits from the cited studies.
"""

from math import erfc, sqrt
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
import numpy as np

DIRECTORY = Path(__file__).resolve().parent
sys.path.insert(0, str(DIRECTORY.parents[1]))
from plot_style import configure_style, save_figure

INK = "#243747"
GRAY = "#657382"
BLUE = "#2767a0"
ORANGE = "#bd5b20"
TEAL = "#177569"
PURPLE = "#8057a5"

configure_style(line_width=2.15, text_color=INK)


def hierarchy():
    fig, ax = plt.subplots(figsize=(9.8, 6.1), layout="constrained")
    ax.set(xlim=(-.43, 1.31), ylim=(-.84, 4.43))
    ax.axis("off")
    x = np.linspace(0, 1, 501)
    for y, title, stage in [
        (3.25, "Maternal inputs", "Early blastoderm"),
        (2.28, "Gap genes", "Syncytial nc14"),
        (1.31, "Pair-rule genes", "Cellularization"),
        (.34, "Parasegment boundaries", "Early gastrulation"),
    ]:
        ax.hlines(y, 0, 1, color="#dce1e6", lw=1)
        ax.text(-.05, y + .3, title, ha="right", fontweight="bold", fontsize=14)
        ax.text(-.05, y + .06, stage, ha="right", color=GRAY, fontsize=12)

    ax.add_patch(Ellipse((.5, 4.13), 1, .32, edgecolor=GRAY, facecolor="#f0f4f7", lw=1.2))
    ax.annotate("", xy=(.97, 4.13), xytext=(.035, 4.13),
                arrowprops=dict(arrowstyle="->", color=INK, lw=1.3))
    ax.text(0, 3.89, "Anterior", ha="left", fontsize=12)
    ax.text(1, 3.89, "Posterior", ha="right", fontsize=12)
    ax.plot(x, 3.25 + .46 * np.exp(-x / .20), color=BLUE)
    ax.text(.07, 3.60, "Bcd", color=BLUE, fontsize=12)
    ax.text(.95, 3.51, "Other maternal inputs also act", ha="right", color=GRAY, fontsize=12)
    for label, profile, color, position in [
        ("Hb", sigmoid(21 * (.43 - x)), BLUE, .20),
        ("Kr", np.exp(-.5 * ((x - .52) / .105) ** 2), ORANGE, .52),
        ("Kni", np.exp(-.5 * ((x - .65) / .063) ** 2), TEAL, .65),
        ("Gt", .82 * np.exp(-.5 * ((x - .26) / .08) ** 2) + np.exp(-.5 * ((x - .82) / .065) ** 2), PURPLE, .82),
    ]:
        ax.plot(x, 2.28 + .43 * profile, color=color)
        ax.text(position, 2.76, label, color=color, ha="center", fontsize=12)
    for center in np.linspace(.16, .88, 7):
        ax.fill_between([center - .016, center + .016], 1.31, 1.77, color=PURPLE)
    ax.text(.06, 1.54, "Eve", ha="center", color=PURPLE, fontsize=12)
    ax.vlines(np.linspace(.11, .91, 14), .34, .70, color=ORANGE, lw=2)
    for y in (2.86, 1.89, .92):
        ax.annotate("", xy=(.47, y - .07), xytext=(.47, y + .13),
                    arrowprops=dict(arrowstyle="->", color=GRAY, lw=1.2))
    ax.text(1.04, 2.49, "Cross-regulation", color=TEAL, fontsize=11)
    ax.text(1.04, 1.48, "Cross-regulation", color=PURPLE, fontsize=11)
    ax.annotate("", xy=(-.015, 1.65), xytext=(-.015, 3.36),
                arrowprops=dict(arrowstyle="->", color=BLUE, lw=1.2, ls="--"))
    ax.text(.51, .11, "Dashed arrow: maternal input to some pair-rule enhancers",
            ha="center", color=BLUE, fontsize=11)
    ax.hlines(-.15, 0, 1, lw=1.15, color=INK)
    ticks = np.linspace(0, 1, 5)
    ax.vlines(ticks, -.22, -.15, color=INK, lw=1.05)
    for tick in ticks:
        ax.text(tick, -.28, f"{tick:g}", ha="center", va="top", fontsize=11)
    ax.text(.5, -.56, r"AP position $x/L$", ha="center", fontsize=13)
    save_figure(fig, DIRECTORY, "10_developmental_hierarchy")
    plt.close(fig)


def sigmoid(x):
    return 1 / (1 + np.exp(-x))


def stripe_logic():
    x = np.linspace(0, 1, 701)
    activation = sigmoid(23 * (.77 - x))
    giant = sigmoid(28 * (.36 - x))
    kruppel = sigmoid(28 * (x - .60))
    eve = activation * (1 - giant) * (1 - kruppel)
    fig, axes = plt.subplots(2, 1, figsize=(8.65, 5.2), sharex=True, layout="constrained")
    inputs, output = axes
    for ax in axes:
        ax.axvspan(.36, .60, color=TEAL, alpha=.12, lw=0)
        ax.set(xlim=(0, 1), ylim=(0, 1.12), yticks=(0, .5, 1))
    inputs.plot(x, activation, color=BLUE, label="Bcd/Hb activation")
    inputs.plot(x, giant, color=ORANGE, ls="--", label="Gt repression")
    inputs.plot(x, kruppel, color=PURPLE, ls="-.", label="Kr repression")
    inputs.axhline(.5, color=GRAY, lw=1, ls=":")
    inputs.set(ylim=(0, 1.28), ylabel="Regulatory input",
               title="A  |  The two repressors limit opposite edges")
    inputs.legend(loc="upper center", ncol=3, fontsize=13)
    output.plot(x, eve, color=TEAL, label="Combined output")
    output.fill_between(x, 0, eve, color=TEAL, alpha=.16)
    output.set(title="B  |  Stripe 2 forms where activation can win",
               xlabel="Relative AP position $x/L$", ylabel="Eve stripe output")
    output.legend(loc="upper right")
    save_figure(fig, DIRECTORY, "11_eve_stripe_logic")
    plt.close(fig)


def domain_shift_and_canalization():
    x = np.linspace(.42, .77, 361)
    fig, (regulation, space, phase) = plt.subplots(1, 3, figsize=(14.3, 4.2), layout="constrained")
    regulation.set(xlim=(0, 1), ylim=(0, 1), title="A  |  Asymmetric repression")
    regulation.axis("off")
    regulation.text(.5, .84, "Maternal inputs", ha="center", color=GRAY, fontweight="bold")
    for x_node, gene, color in [(.23, "Kr", BLUE), (.77, "Kni", TEAL)]:
        regulation.text(x_node, .47, gene, color=color, ha="center", va="center", fontweight="bold",
                        bbox=dict(boxstyle="round,pad=.38", facecolor="white", edgecolor=color, linewidth=1.4))
        regulation.annotate("", xy=(x_node, .57), xytext=(.5, .77),
                            arrowprops=dict(arrowstyle="->", color=GRAY, lw=1.2))
    for y, x_start, x_end, strength, color in [
        (.49, .67, .33, 3.3, TEAL), (.38, .31, .69, 1.2, BLUE)
    ]:
        regulation.plot([x_start, x_end], [y, y], color=color, lw=strength, solid_capstyle="butt")
        regulation.vlines(x_end, y - .025, y + .025, color=color, lw=strength)
    regulation.text(.5, .2, "Thicker line: stronger inhibition\nSchematic of the local mechanism",
                    ha="center", color=GRAY, fontsize=12)

    for boundary, kni_edge, style in [(.62, .62, "--"), (.58, .56, "-")]:
        space.plot(x, sigmoid(25 * (boundary - x)), color=BLUE, ls=style)
        space.plot(x, sigmoid(25 * (x - kni_edge)), color=TEAL, ls=style)
        space.vlines(boundary, 0, .5, color=BLUE, lw=1.15, linestyles=":")
        space.scatter(boundary, .5, color=BLUE, s=28, zorder=3)
    space.axhline(.5, color=GRAY, lw=1.05, ls=":")
    space.annotate("", xy=(.58, .30), xytext=(.62, .30),
                   arrowprops={"arrowstyle": "->", "color": INK, "lw": 1.45})
    space.text(.755, .52, "$K$", color=GRAY, ha="right")
    space.text(.45, .96, "Kr", color=BLUE, va="top")
    space.text(.75, .96, "Kni", color=TEAL, ha="right", va="top")
    space.text(.71, .29, r"$\Delta b=-0.04L$", ha="center", fontsize=12)
    space.set(xlabel="Relative AP position $x/L$\nDashed: early   Solid: 8 min later", ylabel="Normalized expression",
              xlim=(.42, .77), ylim=(0, 1.07), title="B  |  Kr moves anteriorly")

    t = np.linspace(0, 1, 91)
    phase.axhline(0, color=GRAY, ls=":", lw=1.35)
    for u0, color in [(.82, BLUE), (-.72, ORANGE), (.34, TEAL)]:
        s = .05 + .91 * t
        u = u0 * np.exp(-3.3 * t)
        phase.plot(s, u, color=color)
        phase.scatter(s[0], u[0], facecolors="white", edgecolors=color, s=39, zorder=4)
        phase.annotate("", xy=(s[55], u[55]), xytext=(s[43], u[43]),
                       arrowprops={"arrowstyle": "->", "color": color, "lw": 1.5})
    phase.set(xlabel="Along the trajectory $s$", ylabel="Transverse deviation $u$",
              xlim=(0, 1), ylim=(-.9, .95), yticks=[-.75, 0, .75],
              title="C  |  Local convergence")
    phase.text(.54, .75, r"$\dot s=v,\quad\dot u=-\kappa u$", fontsize=13)
    save_figure(fig, DIRECTORY, "12_domain_shift_and_canalization")
    plt.close(fig)


def finite_memory():
    time = np.linspace(0, 12, 601)
    tau = 3
    fig, axes = plt.subplots(2, 1, figsize=(8.6, 5.3), sharex=True, layout="constrained")
    signal, response = axes
    for start, end, color, label, style in [
        (3, 6, BLUE, "Early pulse", "-"), (8, 11, ORANGE, "Late pulse", "--")
    ]:
        signal.plot([0, start, start, end, end, 12], [0, 0, 1, 1, 0, 0],
                    color=color, label=label, ls=style)
        in_pulse = -np.expm1(-np.maximum(time - start, 0) / tau)
        after_pulse = -np.expm1(-(end - start) / tau) * np.exp(-np.maximum(time - end, 0) / tau)
        memory = np.where(time < end, in_pulse, after_pulse)
        response.plot(time, memory, color=color, ls=style)
        response.scatter(12, memory[-1], color=color, s=30, zorder=3)
        response.annotate(f"{memory[-1]:.3f}", xy=(12, memory[-1]), xytext=(-8, 8),
                          textcoords="offset points", color=color, ha="right", fontsize=11)
    for ax in axes:
        ax.axvline(12, color=GRAY, ls=":", lw=1.3)
        ax.set_xlim(0, 12.45)
    signal.set(title="A  |  The current inputs agree at readout", ylabel=r"Input $A/A_0$", ylim=(-.09, 1.30))
    signal.legend(loc="upper left", ncol=2)
    response.set(title="B  |  The recent pulse leaves a larger memory",
                 xlabel="Time (min)", ylabel=r"State $z/(\alpha A_0\tau)$", ylim=(0, .76))
    response.set_xticks([0, 3, 6, 9, 12], ["0", "3", "6", "9", r"$T=12$"])
    save_figure(fig, DIRECTORY, "13_finite_memory")
    plt.close(fig)


def correlated_position_errors():
    fig, (example, risk) = plt.subplots(1, 2, figsize=(10.7, 4.2), layout="constrained")
    true = (0, 1)
    for y, positions in [(1, (.62, 1.62)), (0, (.82, .29))]:
        example.hlines(y, -.23, 1.85, color="#d5dae0", lw=1.2)
        for source, target, color, lift in zip(true, positions, (BLUE, ORANGE), (.14, -.14)):
            example.scatter(source, y, facecolors="white", edgecolors=color, zorder=4)
            example.scatter(target, y, c=color, zorder=4)
            example.annotate("", xy=(target, y), xytext=(source, y),
                             arrowprops=dict(arrowstyle="->", color=color, lw=1.5,
                                             connectionstyle=f"arc3,rad={lift}"))
    example.text(.82, 1.38, "Open: true   Filled: decoded", ha="center", color=GRAY, fontsize=12)
    example.set(xlim=(-.27, 1.93), ylim=(-.35, 1.57), yticks=(0, 1),
                yticklabels=["Differential error", "Common shift"],
                xlabel="Position (nuclear spacings)", title="A  |  Displacement can preserve order")
    example.spines["left"].set_visible(False)
    example.tick_params(axis="y", length=0)
    rho = np.linspace(0, .98, 350)
    probability = np.array([.5 * erfc(1 / sqrt(4 * (1 - r))) for r in rho])
    risk.plot(rho, 100 * probability, color=TEAL)
    for correlation in (0, .8):
        p = 50 * erfc(1 / sqrt(4 * (1 - correlation)))
        risk.scatter(correlation, p, color=TEAL, zorder=4)
        risk.annotate(f"{p:.0f}%", (correlation, p), xytext=(8, 5), textcoords="offset points")
    risk.set(xlim=(-.03, 1.02), ylim=(0, 30), xlabel=r"Error correlation $\rho$",
             ylabel="One pair: reversed order (%)", title=r"B  |  Gaussian errors, $d/\sigma=1$")
    risk.grid(alpha=.16)
    save_figure(fig, DIRECTORY, "14_correlated_position_errors")
    plt.close(fig)


if __name__ == "__main__":
    hierarchy()
    stripe_logic()
    domain_shift_and_canalization()
    finite_memory()
    correlated_position_errors()
