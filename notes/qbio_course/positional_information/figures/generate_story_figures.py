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
from matplotlib.patches import FancyBboxPatch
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
    stages = [
        (r"AP position $X$", "Physical coordinate from anterior to posterior", INK),
        (r"Maternal inputs $M(x,t)$", "Bicoid, Caudal, Nanos, terminal system", BLUE),
        (r"Gap network $G(x,t)$", "Hb, Kr, Kni, Gt  ·  Dynamic joint code", TEAL),
        (r"Pair-rule network $P(x,t)$", "Eve, Ftz, Run, Prd  ·  Periodic stripes", PURPLE),
        ("Parasegment boundaries", "Later segment-polarity patterns", ORANGE),
    ]
    fig, ax = plt.subplots(figsize=(8.6, 5.45))
    ax.set(xlim=(0, 1), ylim=(0, 1))
    ax.axis("off")
    for (title, detail, color), y in zip(stages, np.linspace(.91, .09, len(stages))):
        ax.add_patch(FancyBboxPatch(
            (.08, y - .068), .84, .136, boxstyle="round,pad=0.009,rounding_size=0.018",
            facecolor="white", edgecolor=color, lw=1.45,
        ))
        ax.text(.5, y + .020, title, ha="center", va="center", color=color,
                fontweight="bold", fontsize=17)
        ax.text(.5, y - .033, detail, ha="center", va="center", fontsize=14)
        if y > .10:
            ax.annotate("", xy=(.5, y - .123), xytext=(.5, y - .081),
                        arrowprops={"arrowstyle": "-|>", "color": GRAY, "lw": 1.35})
    fig.subplots_adjust(left=.04, right=.96, top=.96, bottom=.04)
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
    fig, (space, phase) = plt.subplots(1, 2, figsize=(10.9, 4.25), layout="constrained")
    for boundary, color, label, style in [
        (.62, BLUE, "Early", "-"), (.58, ORANGE, "8 min later", "--")
    ]:
        space.plot(x, sigmoid(20 * (boundary - x)), color=color, ls=style, label=label)
        space.vlines(boundary, 0, .5, color=color, lw=1.15, linestyles=":")
        space.scatter(boundary, .5, color=color, s=28, zorder=3)
    space.axhline(.5, color=GRAY, lw=1.05, ls=":")
    space.annotate("", xy=(.58, .30), xytext=(.62, .30),
                   arrowprops={"arrowstyle": "->", "color": INK, "lw": 1.45})
    space.text(.755, .52, "$K$", color=GRAY, ha="right")
    space.set(xlabel="Relative AP position $x/L$", ylabel="Normalized expression",
              xlim=(.42, .77), ylim=(0, 1.07), title="A  |  A moving threshold crossing")
    space.legend(loc="upper right")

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
              title="B  |  Motion with shrinking variation")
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
    for y, positions in [(2, (0, 1)), (1, (.62, 1.62)), (0, (.82, .29))]:
        example.hlines(y, -.23, 1.85, color="#d5dae0", lw=1.2)
        example.scatter(positions, [y, y], c=[BLUE, ORANGE], s=92, zorder=3, edgecolor="white")
    example.set(xlim=(-.27, 1.93), ylim=(-.35, 2.35), yticks=(0, 1, 2),
                yticklabels=["Crossed", "Shared shift", "True positions"],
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
             ylabel="Reversed order (%)", title="B  |  Gaussian errors, fixed variance")
    risk.grid(alpha=.16)
    save_figure(fig, DIRECTORY, "14_correlated_position_errors")
    plt.close(fig)


if __name__ == "__main__":
    hierarchy()
    stripe_logic()
    domain_shift_and_canalization()
    finite_memory()
    correlated_position_errors()
