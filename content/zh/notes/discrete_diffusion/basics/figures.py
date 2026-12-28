"""Figures for the discrete diffusion primer. Run with NumPy and Matplotlib."""
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

OUT = Path(__file__).resolve().parent
fonts = {f.name for f in font_manager.fontManager.ttflist}
chinese = next((f for f in ("Hiragino Sans GB", "Noto Sans CJK SC", "Microsoft YaHei",
                            "PingFang SC", "Heiti TC", "SimHei", "Songti SC")
                if f in fonts), None)
if chinese is None:
    raise RuntimeError("Install a Chinese font such as Noto Sans CJK SC.")
INK, BLUE, RED, GREEN = "#202D3B", "#0072B2", "#D55E00", "#008565"
GRAY = "#526378"
mpl.rcParams.update({
    "font.family": ["DejaVu Sans", chinese], "font.size": 12.5,
    "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": GRAY,
    "axes.labelcolor": INK, "text.color": INK, "axes.titlelocation": "left",
    "axes.titlesize": 14.5, "axes.titlepad": 12, "lines.linewidth": 2.1,
    "xtick.color": INK, "ytick.color": INK, "legend.fontsize": 11.5,
    "legend.frameon": False, "axes.axisbelow": True, "figure.facecolor": "white",
    "axes.grid": True, "grid.color": "#E4E9EE", "grid.linewidth": .7,
})


def save(fig, name):
    fig.savefig(OUT / (name + ".png"), dpi=180, bbox_inches="tight", pad_inches=.13)
    plt.close(fig)


def channels():
    fig, (a,b) = plt.subplots(1, 2, figsize=(10.1, 3.68),
                              gridspec_kw={"width_ratios": [1.14, 1]}, layout="constrained")
    a.set_title("A   从“猫”出发的两条路径")
    a.set(xlim=(-.47, 5.52), ylim=(-.56, 2.18))
    a.axis("off")
    for y, name, path, color in [(1.43, "均匀替换", "猫猫狗狗猫狗", BLUE),
                                 (.20, "吸收掩码", "猫猫□□□□", GREEN)]:
        a.text(-.30, y+.42, name, color=color, size=13)
        for i, symbol in enumerate(path):
            if i:
                a.annotate("", (i-.29, y), (i-.71, y),
                           arrowprops={"arrowstyle": "->", "color": GRAY, "lw": 1.2})
            a.text(i, y, symbol, ha="center", va="center", fontsize=16,
                   color=color if symbol == "□" else INK,
                   bbox=dict(boxstyle="round,pad=.29", fc="white", ec=color, lw=1.55))
            if y < 1:
                a.text(i, -.26, f"{i} 步", ha="center", va="center", size=11.5, color=GRAY)
    b.set_title("B   仍读到“猫”的概率")
    n = np.arange(11)
    alpha = .6**n
    for Q, prob, color, marker, name in [
            (np.array([[.8,.2],[.2,.8]]), (1+alpha)/2, BLUE, "o", "均匀替换"),
            (np.array([[.6,.4],[0.,1.]]), alpha, GREEN, "s", "吸收掩码")]:
        np.testing.assert_allclose([np.linalg.matrix_power(Q,i)[0,0] for i in n], prob)
        b.plot(n, prob, marker=marker, ms=5.5, color=color, label=name)
    b.axhline(.5, color=GRAY, ls="--", lw=1.2)
    b.set(xlabel="加噪步数  n", xticks=n[::2], yticks=np.arange(5)*.25,
          xlim=(-.2,10.2), ylim=(-.035,1.05))
    b.legend(loc="upper right")
    save(fig, "channels")


def parallel():
    joint = np.array([[.34,.16],[.16,.34]])
    prod = np.outer(joint.sum(axis=1), joint.sum(axis=0))
    fig, (a,b,c) = plt.subplots(1,3,figsize=(10.3,3.35),layout="constrained",
                                gridspec_kw={"width_ratios":[1,1,1.44]})
    for ax, title, table in [(a, "A   逐格更新", joint), (b, "B   同时独立填词", prod)]:
        ax.set_title(title)
        ax.imshow(table, vmin=.10, vmax=.40, cmap="viridis")
        ax.grid(False)
        ax.set_xticks([0,1], ["喵","汪"])
        ax.set_yticks([0,1], ["猫","狗"])
        ax.tick_params(length=0, pad=6)
        for spine in ax.spines.values():
            spine.set_visible(False)
        for (i,j), val in np.ndenumerate(table):
            ax.text(j,i,f"{val:.2f}",ha="center",va="center",fontsize=17,
                    color=INK if val>.30 else "white",fontweight="bold")
    c.set_title("C   等分揭开概率")
    k = np.arange(1,13)
    tv = np.abs(joint-prod).sum()/2
    # Enumerate all pairs of reveal bins, including simultaneous reveals.
    error = []
    for steps in k:
        pk = sum(prod if i==j else joint for i in range(steps)
                 for j in range(steps))/steps**2
        error.append(np.abs(pk-joint).sum()/2)
    np.testing.assert_allclose(error, tv/k)
    grid = np.linspace(1,12,200)
    c.plot(grid,tv/grid,color=BLUE)
    c.scatter(k,error,s=33,color=BLUE,zorder=3)
    c.text(5.7,.136,r"$0.18/K$",color=BLUE,fontsize=16)
    c.set(xticks=[1,3,6,9,12],yticks=[0,.06,.12,.18],ylim=(0,.195),
          xlabel="采样步数  K",ylabel="总变差距离")
    save(fig,"parallel")


if __name__ == "__main__":
    channels()
    parallel()
