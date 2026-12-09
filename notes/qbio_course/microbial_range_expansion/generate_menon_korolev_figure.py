"""Plot the analytical boundary approximation used in the Menon–Korolev note."""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

TOPIC = Path(__file__).resolve().parent
sys.path.insert(0, str(TOPIC.parent))
from plot_style import configure_style, save_figure


def main():
    configure_style(line_width=2.1)
    fig, (fitness, selection) = plt.subplots(1, 2, figsize=(9.5, 3.6))
    x = np.linspace(-8, 8, 801)  # In units of the cell boundary width.
    fraction = (1 - np.tanh(x)) / 2
    overlap = fraction * (1 - fraction)

    for axis in (fitness, selection):
        axis.axvspan(-1, 1, color="#F0F2F5", zorder=0)
        axis.axhline(0, color="#627282", lw=0.9, zorder=1)
        axis.set(xlim=(-8, 8), xlabel=r"$x/L_b$")

    for reach, color, line_style in ((3, "#0072B2", "-"), (9, "#B54C12", "--")):
        # Exact metabolite profile for a sharp step in the source fractions.
        difference = np.sign(x) * -np.expm1(-np.abs(x) / reach)
        fitness.plot(x, difference, color=color, ls=line_style, label=rf"$L_n/L_b={reach}$")
        selection.plot(x, overlap * difference, color=color, ls=line_style)

    fitness.set_title("(a) Fitness difference", loc="left")
    fitness.set(ylabel=r"$(w_A-w_B)/(p/d)$", ylim=(-1, 1))
    fitness.legend(loc="upper left", handlelength=1.7)
    selection.set_title("(b) Selection on frequency", loc="left")
    selection.set(ylabel=r"$f(1-f)(w_A-w_B)/(p/d)$", ylim=(-0.056, 0.056))

    directory = TOPIC / "figures"
    directory.mkdir(exist_ok=True)
    save_figure(fig, directory, "menon_korolev_boundary")
    plt.close(fig)


if __name__ == "__main__":
    main()
