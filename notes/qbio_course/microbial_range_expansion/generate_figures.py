"""Generate the Fisher–KPP chapter figure with NumPy and Matplotlib."""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

TOPIC = Path(__file__).resolve().parent
sys.path.insert(0, str(TOPIC.parent))
from plot_style import configure_style, save_figure


def step_profiles(times, *, dx=0.1):
    """Solve nondimensional Fisher–KPP from a step with distant boundaries."""
    dt = dx**2 / 5
    right_edge = 2 * times[-1] + 24
    x = dx * np.arange(round(-24 / dx), round(right_edge / dx) + 1)
    u = (x <= 0).astype(float)
    profiles = [u.copy()]
    step = 0
    for time in times[1:]:
        target = round(time / dt)
        for _ in range(step, target):
            interior = u[1:-1]
            laplacian = (u[:-2] - 2 * interior + u[2:]) / dx**2
            interior += dt * (laplacian + interior * (1 - interior))
        profiles.append(u.copy())
        step = target
    return x, profiles


def main():
    configure_style(line_width=2.1)
    fig, (front, speed) = plt.subplots(1, 2, figsize=(9.5, 3.6))

    times = (0, 6, 12, 18)
    x, profiles = step_profiles(times)
    front.axhspan(0, 0.1, color="#E8F3FA", zorder=0)
    front.step(x, profiles[0], where="post", color="#323D46", ls="--")
    front.text(0.9, 0.55, r"$\tau=0$", color="#323D46", va="center", fontsize=13)
    for time, profile, color in zip(times[1:], profiles[1:], ("#6C58A0", "#2878AB", "#00856F")):
        front.plot(x, profile, color=color)
        midpoint = np.interp(0.55, profile[::-1], x[::-1])
        front.text(midpoint + 0.9, 0.55, rf"$\tau={time}$", color=color, va="center", fontsize=13)
    front.set(xlim=(-5, 39), ylim=(0, 1.05), xlabel=r"$x/\ell$", ylabel=r"$u$")
    front.set_title("(a) Density profiles", loc="left")

    decay = np.linspace(0.24, 3.55, 400)
    speed.plot(decay, decay + 1 / decay, color="#2878AB")
    speed.hlines(2, 0, 1, colors="#88949C", linestyles="--", linewidth=1)
    speed.vlines(1, 1.7, 2, colors="#88949C", linestyles="--", linewidth=1)
    speed.scatter([1], [2], color="#A94017", s=55, zorder=3)
    speed.annotate(r"$c_*=2\sqrt{D_cg_0}$", xy=(1, 2), xytext=(1.34, 3.28),
                   arrowprops={"arrowstyle": "-", "color": "#A94017"}, color="#A94017")
    speed.set(xlim=(0, 3.55), ylim=(1.7, 4.65), xlabel=r"$\lambda\ell$",
              ylabel=r"$c/\sqrt{D_cg_0}$")
    speed.set_title("(b) Tail decay and speed", loc="left")

    directory = TOPIC / "figures"
    directory.mkdir(exist_ok=True)
    save_figure(fig, directory, "01_fisher_kpp_front")
    plt.close(fig)


if __name__ == "__main__":
    main()
