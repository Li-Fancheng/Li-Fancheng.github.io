"""Draw the equal-time construction for a planar front and a circular colony."""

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
    fig, (triangle, colony) = plt.subplots(1, 2, figsize=(9.4, 4.0))
    slow = 1
    fast = 1.23
    lateral = np.sqrt(fast**2 - slow**2)
    slow_color = "#086A99"
    fast_color = "#AE471B"

    triangle.plot([0, 0, lateral], [0, slow, slow], color=slow_color)
    triangle.plot([0, lateral], [0, slow], color=fast_color)
    triangle.plot([0, 0.08, 0.08], [slow - 0.08, slow - 0.08, slow],
                  color=slow_color, linewidth=1.15)
    triangle.scatter([0, lateral], [0, slow], color="#243747", zorder=3, s=22)
    triangle.text(-0.10, 0.52, "Normal advance\n" + r"$v_A\,\Delta t$",
                  ha="right", va="center", fontsize=12, color=slow_color)
    triangle.text(lateral / 2, slow + 0.09, "Lateral motion\n" + r"$u\,\Delta t$",
                  ha="center", va="bottom", fontsize=12, color=slow_color)
    triangle.text(0.45, 0.49, r"$v_B\,\Delta t$", color=fast_color)
    triangle.text(0, -0.10, "Start", ha="center", va="top", fontsize=13)
    triangle.text(lateral + 0.06, slow - 0.02, "Meet", va="top", fontsize=13)
    triangle.set(xlim=(-0.88, 1.23), ylim=(-0.24, 1.45), aspect="equal")
    triangle.set_title("(a) Equal travel times", loc="left")
    triangle.set_axis_off()

    radii = np.linspace(1, 4, 240)
    half_angle = 0.14 + lateral / slow * np.log(radii)
    angle = np.linspace(0, 2 * np.pi, 361)
    for radius in (1, 2, 3, 4):
        colony.plot(radius * np.cos(angle), radius * np.sin(angle), color="#A6B1B9",
                    lw=1, ls="--" if radius == 1 else "-", zorder=1)
    rim_angle = np.linspace(-half_angle[-1], half_angle[-1], 120)
    inside_angle = np.linspace(-half_angle[0], half_angle[0], 24)
    side_x = radii * np.cos(half_angle)
    side_y = radii * np.sin(half_angle)
    colony.fill(np.r_[side_x, 4 * np.cos(rim_angle[::-1]), side_x[::-1], np.cos(inside_angle)],
                np.r_[side_y, 4 * np.sin(rim_angle[::-1]), -side_y[::-1], np.sin(inside_angle)],
                color="#FBE8DC", zorder=0)
    colony.plot(side_x, side_y, color=fast_color, zorder=2)
    colony.plot(side_x, -side_y, color=fast_color, zorder=2)
    colony.scatter([0], [0], color="#243747", s=18, zorder=3)
    colony.text(2.63, 0, "Fast sector", color=fast_color, ha="center", va="center", fontsize=13)
    meeting = np.array([side_x[-1], side_y[-1]])
    radial = meeting / radii[-1]
    tangent = np.array([-radial[1], radial[0]])
    for direction, label, offset in [
        (radial, r"$dr$", (0.12, 0.0)),
        (tangent, r"$r\,d\theta$", (0.0, -0.28)),
    ]:
        tip = meeting + 0.9 * direction
        colony.annotate("", tip, meeting,
                        arrowprops={"arrowstyle": "->", "color": slow_color, "lw": 1.5})
        colony.text(*(tip + offset), label, color=slow_color, ha="center", va="center")
    colony.scatter(*meeting, color=fast_color, s=20, zorder=3)
    colony.set(xlim=(-4.25, 4.25), ylim=(-4.25, 4.95), aspect="equal")
    colony.set_title("(b) Radial expansion", loc="left")
    colony.set_axis_off()

    fig.subplots_adjust(left=0.035, right=0.975, bottom=0.04, top=0.88, wspace=0.14)
    save_figure(fig, TOPIC / "figures", "02_equal_time_geometry")
    plt.close(fig)


if __name__ == "__main__":
    main()
