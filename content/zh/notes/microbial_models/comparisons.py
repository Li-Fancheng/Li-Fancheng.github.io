"""Dimensionless model comparisons A–H. Run python comparisons.py.
Requires NumPy, SciPy, Matplotlib and a Chinese font. No empirical data.
Each figure has its own seed where relevant. Output goes beside this file.
"""
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
from matplotlib import font_manager
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import binom, gamma

out = Path(__file__).resolve().parent
cjk = ["Hiragino Sans GB", "Noto Sans CJK SC", "Microsoft YaHei",
       "Heiti TC", "SimHei", "PingFang SC", "Songti SC", "Source Han Sans SC"]
fonts = {f.name for f in font_manager.fontManager.ttflist}
font = next((name for name in cjk if name in fonts), None)
if font is None:
    raise RuntimeError("Install a Chinese font such as Noto Sans CJK SC.")

ink, blue, red, green = "#20354A", "#1063A7", "#D34B2E", "#007B64"
mpl.rcParams.update({
    "font.family": ["DejaVu Sans", font], "font.size": 12,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#94A3B3", "axes.labelcolor": ink, "text.color": ink,
    "axes.titlelocation": "left", "axes.titlepad": 10, "axes.titlesize": 14,
    "xtick.color": ink, "ytick.color": ink, "lines.linewidth": 2,
    "legend.fontsize": 10.5, "legend.frameon": False,
})


def panels(title1, title2, height=3.85):
    fig, axes = plt.subplots(1, 2, figsize=(10, height), layout="constrained")
    for ax, title in zip(axes, ["A   "+title1, "B   "+title2]):
        ax.set_title(title)
        ax.grid(color="#E4EAF0", linewidth=.7)
        ax.set_axisbelow(True)
    return fig, *axes


def save(fig, name):
    fig.savefig(out/(name+".png"), dpi=165, facecolor="white")
    plt.close(fig)


def spectral_edge():
    # Same zero-diagonal realization in both panels. No feasibility conditioning.
    rng = np.random.default_rng(201)
    n, connectance = 240, .5
    noise = rng.standard_normal((n, n))*(rng.random((n, n)) < connectance)
    np.fill_diagonal(noise, 0)
    ev = np.linalg.eigvals(noise)/np.sqrt(n*connectance)
    fig, a, b = panels("特征值圆盘半径 0.75", "特征值圆盘半径 1.35", height=4.1)
    for ax, r in [(a, .75), (b, 1.35)]:
        eig = -1+r*ev
        angle = np.linspace(0, 2*np.pi, 301)
        ax.axvspan(0, .6, color=red, alpha=.065)
        ax.axvline(0, color=ink, lw=1.2)
        ax.plot(-1+r*np.cos(angle), r*np.sin(angle), "--", color=ink, lw=1.3)
        ax.scatter(eig.real, eig.imag, s=13, c=np.where(eig.real>0, red, blue))
        ax.set(xlim=(-2.6, .6), ylim=(-1.6, 1.6), xlabel="特征值实部",
               ylabel="特征值虚部", aspect="equal")
        print("A: radius, maximum real part", r, eig.real.max())
        assert (eig.real.max()>0) == (r>1)
    save(fig, "a-may")


def leakage():
    # Linear response at n=0, R=1, unit resource loss, energy units.
    # Row i of C is consumption by species i. Column j of B redistributes input j.
    rng = np.random.default_rng(202)
    C = rng.dirichlet(np.full(8, .14), size=24)
    C = C[np.argsort(C.argmax(1))]
    B = rng.dirichlet(np.full(8, .22), size=8).T
    assert np.allclose(B.sum(0), 1)
    fig, a, b = panels("只有共同消耗", "加入副产物流向", height=4.35)
    for ax, leak in [(a, 0), (b, .55)]:
        A = -(1-leak)*C@(np.eye(8)-leak*B)@C.T
        assert np.linalg.matrix_rank(A) <= 8
        pairs = A[~np.eye(len(C), dtype=bool)]
        print("B: leakage, positive off-diagonal entries", leak, (pairs>0).sum())
        ax.grid(False)
        # Identical odd transform for both plots to resolve weak interactions.
        img = ax.imshow(np.arcsinh(A/.03), cmap="RdBu_r", interpolation="nearest",
                        vmin=-np.arcsinh(1/.03), vmax=np.arcsinh(1/.03))
        ax.set(xlabel="施加影响的种群 j", ylabel="响应种群 i",
               xticks=[0, 5, 11, 17, 23], yticks=[0, 5, 11, 17, 23])
        ax.set_xticklabels([1, 6, 12, 18, 24])
        ax.set_yticklabels([1, 6, 12, 18, 24])
    vals = np.array([-1, -.3, -.1, -.03, 0, .03, .1, .3, 1])
    bar = fig.colorbar(img, ax=[a, b], shrink=.82)
    bar.set_ticks(np.arcsinh(vals/.03), labels=[f"{v:g}" for v in vals])
    bar.set_label("有效作用系数")
    save(fig, "b-leakage")


def buckling():
    # Supported elastic line: growth rate of a transverse mode, not an IBM fit.
    fig, a, b = panels("压缩使一段波数失稳", "同一微扰的线性演化")
    q = np.linspace(0, 1.65, 400)
    x = np.linspace(0, 4*np.pi, 501)
    def rate(q, load):
        return load*q**2-q**4-1
    a.axhline(0, color=ink, lw=1)
    for load, col in [(1.6, blue), (2, green), (2.4, red)]:
        a.plot(q, rate(q, load), color=col, label=f"F = {load:g}")
        modes = np.arange(1, 13)/4
        z = .002*np.sum(np.exp(5*rate(modes, load))[:, None] *
                        np.sin(np.outer(modes, x)), axis=0)
        b.plot(x, z, color=col)
    a.set(xlabel="波数 q", ylabel="增长率", ylim=(-1.35, .95))
    a.legend(loc="upper left", ncol=3, handlelength=1.1, columnspacing=1)
    b.set(xlabel="沿细胞层的位置", ylabel="离面位移", xlim=(0, 4*np.pi))
    save(fig, "c-buckling")


def persistence():
    # Matched rate of decay of the first angular harmonic in 2D.
    rng = np.random.default_rng(204)
    N, dt = 12000, .02
    t = np.arange(201)*dt
    phi = np.zeros((2, N))
    corr = np.empty((len(t), 2, 2))
    for j in range(len(t)):
        corr[j, :, 0] = np.cos(phi).mean(1)
        corr[j, :, 1] = np.cos(2*phi).mean(1)
        reset = rng.random(N)<-np.expm1(-dt)
        phi[0, reset] = rng.uniform(-np.pi, np.pi, reset.sum())
        phi[1] += np.sqrt(2*dt)*rng.normal(size=N)
    fig, a, b = panels("有向速度的记忆", "忽略正反后的方向记忆")
    for k, ax in enumerate((a, b)):
        for i, (label, col) in enumerate([("跑–翻", blue), ("旋转扩散", red)]):
            theory = np.exp(-t*(1 if i==0 else (k+1)**2))
            print("D: max correlation error", k+1, label, np.max(abs(theory-corr[:, i, k])))
            assert np.max(abs(theory-corr[:, i, k])) < .04
            ax.plot(t, theory, color=col, ls=["-", "--"][i])
            sl = slice(i*3, None, 8)
            ax.scatter(t[sl], corr[sl, i, k], color=col, s=17,
                       marker=["o", "^"][i], label=label, zorder=3)
        ax.set(xlabel="时间 / 持续时间", ylabel=f"角相关函数 C{k+1}",
               xlim=(0, 4), ylim=(-.06, 1.04))
        ax.legend()
    save(fig, "d-persistence")


def motility():
    # 2D adiabatic polar closure with v=1-rho, tau=1.
    rho = np.linspace(0, 1, 500)
    fig, a, b = panels("拥挤如何改变运动速度", "相同的减速，不同的稳定性")
    a.plot(rho, 1-rho, color=blue, label="速度 v")
    a.plot(rho, rho*(1-rho), color=green, label="密度与速度的乘积")
    a.axvline(.5, lw=1, ls=":", color=ink)
    a.legend()
    a.set(xlabel="归一化密度", ylabel="无量纲量")
    b.axhline(0, color=ink, lw=1)
    for D, col in [(.02, red), (.09, blue)]:
        eff = D+.5*(1-rho)*(1-2*rho)
        b.plot(rho, eff, color=col, label=f"平移扩散 {D}")
        b.fill_between(rho, eff, 0, where=eff<0, color=col, alpha=.25)
        assert (eff.min()<0) == (D < 1/16)
    b.set(xlabel="归一化密度", ylabel="集体扩散系数")
    b.legend()
    save(fig, "e-motility")


def fixation():
    # Absorbing finite Markov chains. No mutation in the plotted example.
    N = 60
    count = np.arange(N+1)
    x = count/N
    fig, a, b = panels("恒定相对适合度与固定概率", "中性下到达任一纯态的时间")
    for w, col in [(.93, blue), (1, ink), (1.07, red)]:
        p = w*x/(1+(w-1)*x)
        plus, minus = p*(1-x), (1-p)*x
        P = np.diag(1-plus-minus)+np.diag(plus[:-1], 1)+np.diag(minus[1:], -1)
        A = np.eye(N-1)-P[1:-1, 1:-1]
        prob = np.linalg.solve(A, P[1:-1, -1])
        exact = x if w==1 else (1-w**(-count.astype(float)))/(1-w**(-N))
        assert np.allclose(prob, exact[1:-1])
        a.plot(x, exact, label=f"w = {w:g}", color=col)
        if w==1:
            moran = np.linalg.solve(A, np.ones(N-1))/N
    Q = binom.pmf(count[None, :], N, x[1:-1, None])
    wf = np.linalg.solve(np.eye(N-1)-Q[:, 1:-1], np.ones(N-1))
    print("F: neutral absorption time from 1/2", moran[N//2-1], wf[N//2-1])
    a.set(xlabel="初始比例", ylabel="固定为全红的概率")
    a.legend(loc="upper left")
    for y, label, col in [(wf, "Wright–Fisher", blue), (moran, "Moran", red)]:
        b.plot(x, np.r_[0, y, 0], color=col, label=label)
    b.set(xlabel="初始比例", ylabel="平均吸收时间（代）", ylim=(0, 108))
    b.legend(ncol=2, loc="upper center")
    save(fig, "f-fixation")


def abundance():
    # Independent draws from stationary Gamma laws, not a time series.
    rng = np.random.default_rng(207)
    fig, a, b = panels("相同形状参数的丰度波动", "定常方差与平均丰度")
    means = np.geomspace(.01, 100, 25)
    shape = 4
    sample = rng.gamma(shape, means[:, None]/shape, (len(means), 4000))
    x = np.linspace(0, 4, 500)
    for i, col in [(0, blue), (12, green), (24, red)]:
        a.hist(sample[i]/means[i], bins=np.linspace(0, 4, 42), density=True,
               color=col, histtype="step", lw=1.6, label=f"均值 {means[i]:g}")
    a.plot(x, gamma.pdf(x, shape, scale=1/shape), color=ink, ls="--")
    a.set(xlabel="丰度 / 理论均值", ylabel="概率密度")
    a.legend()
    b.loglog(means, means**2/shape, color=ink, ls="--", label="理论斜率 2")
    b.scatter(sample.mean(1), sample.var(1, ddof=1), color=blue, zorder=3, s=20)
    b.set(xlabel="样本均值", ylabel="样本方差")
    b.legend()
    print("G: estimated Taylor slope", np.polyfit(np.log(sample.mean(1)),
                                                   np.log(sample.var(1, ddof=1)), 1)[0])
    save(fig, "g-abundance")


def dispersion():
    # Same abstract reaction matrix in both diffusion cases.
    J = np.array([[1., -2.], [2., -2.]])
    q = np.linspace(0, 2, 501)
    fig, a, b = panels("趋化与减速聚集的长波失稳", "图灵失稳与有限波段")
    for ax in (a,b):
        ax.axhline(0, color=ink, lw=1)
        ax.set(xlabel="波数 q", ylabel="最大增长率", xlim=(0, 2), ylim=(-.64, .62))
    a.plot(q, q*q*(2.5/(1+q*q)-1), color=blue, label="趋化聚集")
    a.plot(q, .5*q*q-.25*q**4, color=red, label="减速聚集")
    a.legend(loc="upper left", ncol=3, handlelength=1.1, columnspacing=1)
    for dv, col in [(1, blue), (20, red)]:
        mats = J[None, :, :]-q[:, None, None]**2*np.diag([1., dv])
        rates = np.linalg.eigvals(mats).real.max(axis=1)
        b.plot(q, rates, color=col, label=f"扩散系数比 {dv}")
        b.fill_between(q, rates, 0, where=rates>0, color=col, alpha=.2)
        assert (rates.max()>0) == (dv==20)
    b.set(xlim=(0, 1.4), ylim=(-1.55, .65))
    b.legend(loc="upper right")
    save(fig, "h-dispersion")


if __name__ == "__main__":
    spectral_edge()
    leakage()
    buckling()
    persistence()
    motility()
    fixation()
    abundance()
    dispersion()
