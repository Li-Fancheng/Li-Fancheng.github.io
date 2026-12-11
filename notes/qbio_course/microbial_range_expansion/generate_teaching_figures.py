"""Generate the coordinate and mechanism diagrams used in this series."""

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Arc, Circle, Rectangle
import numpy as np

TOPIC = Path(__file__).resolve().parent
sys.path.insert(0, str(TOPIC.parent))
from plot_style import configure_style, save_figure

BLUE, ORANGE, GREEN = "#0072B2", "#B44A17", "#007E66"
INK, GRAY, PALE = "#243747", "#687786", "#E8EDF1"
BLUE_FILL, ORANGE_FILL, GREEN_FILL = "#DCEFF8", "#FBE8DC", "#E0F1E9"


def diagram(ax, title, xlim=(0, 10), ylim=(0, 6)):
    ax.set(xlim=xlim, ylim=ylim)
    ax.set_title(title, loc="left")
    ax.set_axis_off()


def arrow(ax, start, end, text=None, label=None, color=INK, **kwargs):
    ax.annotate("", end, start, arrowprops={"arrowstyle": "->", "color": color, "lw": 1.7,
                                            **kwargs}, zorder=7)
    if text:
        ax.text(*label, text, color=color, ha="center", va="center", zorder=8)


def export(fig, name):
    save_figure(fig, TOPIC / "figures", name)
    plt.close(fig)


def coordinates():
    fig, (top, edge, cross) = plt.subplots(1, 3, figsize=(10.8, 3.1), layout="constrained")
    diagram(top, "(a) Colony in plan view", (-2.85, 2.85), (-2.48, 2.65))
    top.set_aspect("equal")
    top.add_patch(Circle((0, 0), 1.72, facecolor=BLUE_FILL, edgecolor=INK))
    top.plot(0, 0, "o", ms=3, color=INK)
    arrow(top, (0, 0), (2.35, 0), r"$r$", (2.23, -.30), BLUE)
    angle = np.linspace(0, .87, 55)
    top.plot(1.72*np.cos(angle), 1.72*np.sin(angle), color=ORANGE, lw=3.2)
    arrow(top, (1.29, 1.15), (1.11, 1.33), color=ORANGE)
    top.text(1.48, 1.85, r"$s=R\theta$", color=ORANGE, ha="center")
    top.add_patch(Arc((0, 0), 1.2, 1.2, theta1=0, theta2=49.8, color=INK, lw=1))
    top.text(.66, .31, r"$\theta$")
    arrow(top, (0, 0), (-1.21, -1.21), r"$R(t)$", (-.55, -1.04), INK)

    diagram(edge, "(b) Local rim in plan view", (-.35, 5.65), (-.15, 4.7))
    s = np.linspace(0, 5.25, 100)
    rim = 1.7 + 1.1*np.exp(-((s-2.55)/1.15)**2)
    edge.fill_between(s, .69, rim, color=BLUE_FILL)
    edge.plot(s, rim, color=BLUE)
    edge.axhline(1.7, xmin=.06, xmax=.94, color=GRAY, ls="--", lw=1)
    edge.text(2.65, 1.34, "Reference rim", color=GRAY, ha="center")
    edge.annotate("", (2.55, 2.80), (2.55, 1.7),
                  arrowprops={"arrowstyle": "<->", "color": ORANGE, "lw": 1.6})
    edge.text(2.7, 2.29, r"$h(s,t)$", color=ORANGE, va="center")
    arrow(edge, (.06, .66), (5.16, .66), r"$s$", (5.30, .42), ORANGE)
    arrow(edge, (.06, .66), (.06, 2.7), color=BLUE)

    diagram(cross, "(c) Vertical cross section", (-.35, 5.65), (-.15, 4.7))
    cross.add_patch(Rectangle((0, .6), 5.25, .25, color=PALE))
    x = np.linspace(.25, 5.18, 100)
    height = .85 + 2.45*np.clip(1-((x-2.7)/2.45)**2, 0, 1)
    cross.fill_between(x, .85, height, color=GREEN_FILL)
    cross.plot(x, height, color=GREEN)
    cross.annotate("", (2.7, 3.30), (2.7, .85),
                   arrowprops={"arrowstyle": "<->", "color": INK, "lw": 1.65})
    cross.text(2.94, 2.08, r"$H$", color=INK, va="center")
    arrow(cross, (.02, .85), (.02, 3.27), r"$z$", (.03, 3.51), GREEN)
    cross.text(2.7, .28, "Substrate", color=GRAY, ha="center")
    export(fig, "teaching_coordinates")


def fisher_selection():
    fig, (counts, fractions) = plt.subplots(1, 2, figsize=(9.4, 3.15), layout="constrained")
    time = np.linspace(0, 10, 160)
    sigma = .32
    for rate, style in ((.07, "--"), (.22, "-")):
        a = .2*np.exp((rate+sigma)*time)
        b = .8*np.exp(rate*time)
        counts.semilogy(time, a, color=BLUE, ls=style)
        counts.semilogy(time, b, color=ORANGE, ls=style)
        counts.semilogy(time, a+b, color=INK, ls=style)
        fractions.plot(time, a/(a+b), color=BLUE, ls=style)
    fractions.plot(time[::13], (.2/(.2+.8*np.exp(-sigma*time)))[::13],
                   marker="o", ms=4, mfc="white", color=BLUE, ls="none")
    counts.legend(handles=[
        Line2D([], [], color=BLUE, label="A"),
        Line2D([], [], color=ORANGE, label="B"),
        Line2D([], [], color=INK, label=r"$N=A+B$"),
    ], loc="upper left", ncol=3, fontsize=11)
    counts.set(xlabel="Time (scaled)", ylabel="Counts / initial total")
    counts.set_title("(a) Common growth changes all counts", loc="left")
    fractions.text(.55, .8, r"Same $p(t)$ for both $g$", color=INK)
    fractions.text(.55, .67, r"Fixed $\sigma=g_A-g_B$", color=GRAY)
    fractions.set(xlabel="Time (scaled)", ylabel=r"Frequency $p=A/N$", ylim=(.1, .97))
    fractions.set_title("(b) Common growth cancels in the ratio", loc="left")
    export(fig, "teaching_fisher_selection")


def fisher_migration():
    fig, (hops, profile) = plt.subplots(1, 2, figsize=(9.5, 3.25), layout="constrained")
    diagram(hops, "(a) Symmetric hops on a lattice", (-3.4, 3.4), (0, 5.15))
    for position in (-2.65, 0, 2.65):
        hops.add_patch(Rectangle((position-.62, 1.68), 1.24, 1.08,
                                 facecolor=BLUE_FILL, edgecolor=BLUE, lw=1.25))
    for position, label in zip((-2.65, 0, 2.65), (r"$i-1$", r"$i$", r"$i+1$")):
        hops.text(position, 2.22, label, ha="center", va="center")
    for end in (-1.92, 1.92):
        arrow(hops, (np.sign(end)*.68, 2.54), (end, 2.54), color=BLUE)
        arrow(hops, (end, 1.93), (np.sign(end)*.68, 1.93), color=GRAY)
        hops.text((end+np.sign(end)*.68)/2, 2.92, r"$m\Delta t$", color=BLUE, ha="center")
    hops.annotate("", (2.65, 1.16), (0, 1.16),
                  arrowprops={"arrowstyle": "<->", "color": ORANGE})
    hops.text(1.33, .81, r"$a$", color=ORANGE, ha="center")
    hops.text(0, .23, r"$\langle(\Delta x)^2\rangle\simeq 2m a^2\Delta t$", ha="center")
    hops.text(0, 4.03, "Equal hop probability in either direction", ha="center", color=GRAY)

    x = np.linspace(-2.85, 2.85, 130)
    density = .12+.80/(1+np.exp(1.85*x))
    profile.plot(x, density, color=BLUE)
    grid = np.arange(-2, 3)
    samples = .12+.80/(1+np.exp(1.85*grid))
    profile.bar(grid, samples, width=.91, color=BLUE_FILL, zorder=0)
    profile.scatter(grid, samples, color=BLUE, zorder=3)
    profile.axvline(1, ymax=.61, color=GRAY, lw=1, ls=":")
    profile.plot([0,2], samples[[2,4]], color=ORANGE, ls="--", lw=1.4)
    profile.annotate("Local curvature", (1,.34), (.40,.71), color=ORANGE,
                     arrowprops={"arrowstyle": "-", "color": ORANGE})
    profile.set(xlabel=r"Position $x/a$", ylabel="Density", ylim=(0, 1.01))
    profile.set_title("(b) Neighbor imbalance gives curvature", loc="left")
    export(fig, "teaching_fisher_migration")


def fisher():
    fig, (seed, growth) = plt.subplots(1, 2, figsize=(9.4, 3.1), layout="constrained")
    dx, dt = .10, .002
    x = dx*np.arange(-1500, 1501)
    u = np.where(np.abs(x) < 2.2, .75, 0.)
    seed.fill_between(x, u, color=BLUE_FILL)
    seed.plot(x, u, color=BLUE)
    seed.axvline(2.2, color=GRAY, ls="--", lw=1)
    seed.text(4.3, .51, "Empty", color=GRAY)
    seed.set(xlim=(-8, 11), ylim=(0, 1.03), xlabel=r"$x/\ell$", ylabel=r"$u$")
    seed.set_title("(a) Localized inoculation", loc="left")

    diffusive = u.copy()
    times = (15, 22, 29)
    profiles = []
    sample_steps = {round(t/dt) for t in times}
    for step in range(1, round(times[-1]/dt)+1):
        for state, rate in ((u, 1), (diffusive, 0)):
            centre = state[1:-1]
            lap = (state[2:] + state[:-2] - 2*centre)/dx**2
            centre += dt*(lap + rate*centre*(1-centre))
        if step == round(6/dt):
            growth.plot(x, diffusive, color=GRAY, ls="--", label="Diffusion alone")
            growth.plot(x, u, color=GREEN, label="Diffusion + growth")
        if step in sample_steps:
            profiles.append(u.copy())
    growth.set(xlim=(-8, 15), ylim=(0, 1.03), xlabel=r"$x/\ell$", ylabel=r"$u$")
    growth.set_title(r"(b) After the same time", loc="left")
    growth.legend(loc="upper right", fontsize=11)
    export(fig, "teaching_fisher")

    fig, (snapshots, tail) = plt.subplots(1, 2, figsize=(9.6, 3.45), layout="constrained")
    right = x >= 0
    for time, profile, color in zip(times, profiles, (ORANGE, BLUE, GREEN)):
        crossing = np.interp(.5, profile[right][::-1], x[right][::-1])
        snapshots.plot(x[right], profile[right], color=color, label=rf"$g_0t={time}$")
        snapshots.scatter(crossing, .5, color=color, s=18)
        tail.semilogy(x[right]-crossing, profile[right], color=color)
    snapshots.axhline(.5, color=GRAY, ls=":", lw=1)
    snapshots.text(11.5,.86,"Occupied",color=GRAY)
    snapshots.text(62,.18,"Thin tail",color=GRAY,ha="right")
    snapshots.set(xlim=(10,65),ylim=(0,1.03),xlabel=r"Laboratory coordinate $x/\ell$",ylabel=r"$u$")
    snapshots.set_title("(a) Track the density wave",loc="left")
    snapshots.legend(loc="upper center", bbox_to_anchor=(.5, -.26), ncol=3, fontsize=10)
    tail.plot([4.1, 10.6], [.23*np.exp(-2), .23*np.exp(-8.5)], ls="--", color=INK, lw=1.3)
    tail.text(7.36,.037,r"Reference $e^{-\zeta/\ell}$",color=INK,fontsize=11)
    tail.set(xlim=(-1,11.5),ylim=(1e-4,1),xlabel=r"Centered position $(x-X_{1/2})/\ell$",ylabel=r"$u$ (log scale)")
    tail.set_title("(b) Magnify the leading edge",loc="left")
    export(fig, "teaching_fisher_tail")

    fig, (dispersion, initial) = plt.subplots(1, 2, figsize=(9.65, 3.35), layout="constrained")
    lam = np.linspace(.25, 3.25, 300)
    dispersion.plot(lam[lam<=1], (lam+1/lam)[lam<=1], color=BLUE)
    dispersion.plot(lam[lam>=1], (lam+1/lam)[lam>=1], color=GRAY, ls="--")
    dispersion.plot(1, 2, "o", color=ORANGE)
    dispersion.plot(.5, 2.5, "o", color=BLUE)
    dispersion.axvline(1, ymin=0, ymax=.135, ls=":", lw=1, color=GRAY)
    dispersion.annotate(r"$c_*=2\sqrt{D_cg_0}$", (1, 2), (1.49, 3.07), color=ORANGE,
                        arrowprops={"arrowstyle": "-", "color": ORANGE})
    dispersion.set(xlim=(0, 3.25), ylim=(1.7, 4.05), xlabel=r"Tail steepness $\lambda\ell$",
                   ylabel=r"$c/\sqrt{D_cg_0}$")
    dispersion.set_title("(a) Candidate speeds", loc="left")
    x0 = np.linspace(0, 7.5, 120)
    initial.semilogy(x0, np.exp(-.5*x0), color=BLUE, label=r"Shallow $\ell\lambda_0=1/2$")
    initial.semilogy(x0, np.exp(-1.47*x0), color=ORANGE, label=r"Steep $\ell\lambda_0>1$")
    initial.plot(x0[x0<=2], .82*np.ones_like(x0[x0<=2]), ls=":", color=INK, label="Compact")
    initial.plot([2, 2], [.82, .00015], ls=":", color=INK, lw=1.2)
    initial.set(xlabel=r"Position in front of seed $x/\ell$",ylabel="Initial density (log scale)",ylim=(1.5e-4,1.5))
    initial.set_title("(b) The initial tail sets the branch", loc="left")
    initial.legend(loc="lower left",fontsize=10)
    export(fig, "teaching_fisher_speed")


def frontier():
    fig, (colony, strip) = plt.subplots(1, 2, figsize=(9.65, 3.55), layout="constrained")
    radius = np.linspace(1, 3, 121)
    progress = (radius-1)/2
    centre = .48 + .08*np.sin(8*progress) + .13*progress
    width = .40*(1-progress)*(1+.14*np.sin(20*progress))
    lo, hi = centre-width, centre+width
    sample = (15, 56, 97)
    colors = (BLUE, GREEN, INK)
    diagram(colony, "(a) Intersect each active rim with the sector", (-3.4, 3.75), (-3.32, 3.45))
    colony.set_aspect("equal")
    colony.add_patch(Circle((0, 0), 3.1, facecolor=BLUE_FILL, edgecolor=BLUE))
    for index, color in zip(sample, colors):
        colony.add_patch(Circle((0, 0), radius[index], facecolor="none",
                                edgecolor=color, ls="--", lw=.95))
    colony.fill(np.r_[radius*np.cos(lo), (radius*np.cos(hi))[::-1]],
                np.r_[radius*np.sin(lo), (radius*np.sin(hi))[::-1]], color=ORANGE_FILL, zorder=3)
    for trace in (lo, hi):
        colony.plot(radius*np.cos(trace), radius*np.sin(trace), color=ORANGE, zorder=4)
        for index, color in zip(sample, colors):
            colony.scatter(radius[index]*np.cos(trace[index]), radius[index]*np.sin(trace[index]),
                           s=23, edgecolor="white", lw=.5, color=color, zorder=6)
    arrow(colony, (0, 0), (2.8, 0), r"$R(t)$", (1.34, -.29), BLUE)
    colony.add_patch(Arc((0, 0), 1.1, 1.1, theta1=0, theta2=51, color=INK, lw=1))
    colony.text(.62, .35, r"$\theta$")
    colony.text(-3.2, -3.16, "Dashed circles mark earlier rims", color=GRAY, fontsize=10.5,
                bbox={"facecolor": "white", "edgecolor": "none", "pad": .5})
    diagram(strip, "(b) Unwrap the same rims into one dimension", (-.25, 1.48), (-.05, 3.5))
    for level, index, color in zip((.61, 1.55, 2.49), sample, colors):
        scale = radius[index] / radius[sample[-1]]
        end = 1.23*scale
        left, right = lo[index]*scale, hi[index]*scale
        strip.plot([0, end], [level]*2, lw=6.0, color=BLUE_FILL, solid_capstyle="butt")
        strip.plot([left, right], [level]*2, lw=6.0, color=ORANGE_FILL, solid_capstyle="butt")
        strip.scatter([left, right], [level]*2, s=26, edgecolor="white", lw=.5, color=color, zorder=5)
    arrow(strip, (0, .30), (1.24, .30), r"$s=R(t)\theta$", (.95, .06), ORANGE)
    arrow(strip, (-.11, .45), (-.11, 2.75), r"$t$", (-.14, 2.98), BLUE)
    strip.text(.63, 3.01, "The same angular window grows longer", ha="center", color=GRAY)
    export(fig, "teaching_frontier")

    fig, (walks, sections) = plt.subplots(1, 2, figsize=(9.3, 3.7), layout="constrained")
    time = np.arange(13)
    left = np.array([-4,-3,-4,-4,-3,-2,-3,-2,-1,-2,-1,-1,0])
    right = np.array([4,5,4,3,4,3,2,3,2,1,2,1,0])
    walks.fill_betweenx(time, left, right, color=ORANGE_FILL, step="post")
    for path in (left, right):
        walks.step(path, time, color=ORANGE, where="pre")
    walks.plot(0,12,"o",color=ORANGE)
    walks.set(xlim=(-5.5,5.5),ylim=(0,14),xlabel=r"Tangential position $s/a$",ylabel="Time (steps)")
    walks.set_title("(a) Two random walkers meet", loc="left")
    walks.annotate("Annihilation", (0,12), (-4.31,13.3), color=ORANGE,
                   arrowprops={"arrowstyle":"-", "color":ORANGE}, fontsize=11)
    diagram(sections,"(b) Compare three front snapshots",(-6.3,5.9), (0,4.45))
    for k, (step, y) in enumerate(((0, .76),(8, 2.06),(12, 3.36)), start=1):
        sections.plot([-5,5], [y,y], color=BLUE, lw=5, solid_capstyle="butt")
        if step < 12:
            sections.plot([left[step],right[step]], [y,y], color=ORANGE, lw=5, solid_capstyle="butt")
            sections.scatter([left[step], right[step]], [y,y], color=ORANGE,
                             edgecolor="white", lw=.75, s=34, zorder=4)
        sections.text(-5.62,y,str(k),ha="center",va="center",fontweight="bold")
    sections.text(0,.22,"Three sampled times: start, near contact, after contact",ha="center",color=GRAY,fontsize=10.5)
    export(fig, "teaching_frontier_walk")

    fig, (measure, slopes) = plt.subplots(1, 2, figsize=(9.55, 3.45), layout="constrained")
    w = np.linspace(0, 1, 115)
    y = .28+.36*w+.12*np.sin(19*w)+.035*np.sin(59*w)
    measure.axvspan(.18,.81,color=BLUE_FILL)
    measure.plot(w,y,color=ORANGE,label="Extracted interface")
    mask=(w>=.18)&(w<=.81)
    line=np.poly1d(np.polyfit(w[mask], y[mask], 1))
    measure.plot(w[mask],line(w[mask]),ls="--",color=INK,label="Fit inside window")
    wi=np.argmin(abs(w-.425))
    measure.annotate("",(w[wi],y[wi]),(w[wi],line(w[wi])),
                     arrowprops={"arrowstyle":"<->","color":INK})
    measure.text(.456,(line(w[wi])+y[wi])/2,r"$y$",va="center")
    measure.annotate("",(.81,.175),(.18,.175),arrowprops={"arrowstyle":"<->","color":BLUE})
    measure.text(.50,.116,r"$x$",color=BLUE,ha="center")
    measure.set(xlim=(0,1),ylim=(.087,.97),xticks=[],yticks=[],xlabel="Distance along mean direction")
    measure.set_title("(a) Fit and subtract the local trend",loc="left")
    measure.legend(loc="upper left",fontsize=10.5)

    lengths=np.geomspace(1,80,90)
    slopes.loglog(lengths,lengths,color=GRAY,ls="--",label="Diffusive: 1")
    slopes.loglog(lengths,lengths**1.31,color=ORANGE,label="Reference: 1.31")
    slopes.set(xlabel=r"Window length $x$",ylabel=r"$\langle y^2\rangle$")
    slopes.set_title("(b) Fit the log–log slope",loc="left")
    slopes.legend(loc="upper left",fontsize=11)
    export(fig, "teaching_frontier_roughness")


def ecology():
    fig=plt.figure(figsize=(10.1,5.15),layout="constrained")
    grid=fig.add_gridspec(2,2,height_ratios=(1,1.45))
    tangential=fig.add_subplot(grid[0,0])
    radial=fig.add_subplot(grid[0,1])
    cards=fig.add_subplot(grid[1,:])
    for ax,title in ((tangential,"(a) Along an existing front"),
                     (radial,"(b) Across an advancing front")):
        diagram(ax,title,(-.4,6.4),(-.15,3.65))
        ax.add_patch(Rectangle((.35,.38),5.35,1.78,color=BLUE_FILL))
        ax.plot([.35,5.7],[2.16,2.16],color=INK,lw=1.3)
    for x in (1.08,3.17,4.4):
        tangential.plot([x,x+.28],[2.14,.42],color=ORANGE,lw=2)
    arrow(tangential,(.48,2.7),(5.22,2.7),r"$s=R\theta$",(2.8,3.07),ORANGE)
    tangential.text(2.97,1.19,"Who mixes along the rim?",ha="center",color=INK,
                    bbox={"facecolor":"white","edgecolor":"none","alpha":.92})
    radial.add_patch(Rectangle((.35,.38),5.35,.85,color=ORANGE_FILL))
    radial.plot([.35,5.7],[1.23,1.23],ls="--",color=ORANGE,lw=1.5)
    arrow(radial,(.70,.53),(.70,2.96),r"$r$",(.65,3.15),BLUE)
    radial.text(4.13,1.53,"Composition wave",ha="center",color=ORANGE)
    radial.text(4.13,2.54,"Population front",ha="center",color=BLUE)
    diagram(cards,"What each model needs",(0,10),(0,6))
    steps=[
        ("I  Local interaction", r"$\partial_t f=D_s f_{ss}+\sigma(f)f(1-f)+\mathrm{noise}$", ORANGE_FILL, ORANGE),
        ("II  Metabolite transport", r"$\partial_t c=D_Mc_{ss}+P(f)-dc$", GREEN_FILL, GREEN),
        ("III  Coupled population waves",r"$\partial_t n_i=D_i n_{i,rr}+G_i(n_A,n_B)$",BLUE_FILL,BLUE),
    ]
    for j, (label, equation, fill, color) in enumerate(steps):
        y=4.45-1.55*j
        cards.add_patch(Rectangle((.17,y),9.65,1.01,facecolor=fill,edgecolor="none"))
        cards.text(.42,y+.51,label,color=color,va="center",fontweight="bold")
        cards.text(9.57,y+.51,equation,ha="right",va="center")
        if j == 0:
            arrow(cards,(5,y-.035),(5,y-.50),color=GRAY)
        if j == 1:
            cards.text(5,y-.27,r"Switch axis to $r$",color=GRAY,ha="center",va="center",fontsize=10)
    export(fig, "teaching_ecology")


def metabolites():
    fig, axes=plt.subplots(5,1,figsize=(8.5,9.25),sharex=True,layout="constrained")
    x=np.linspace(-15,15,701)
    lb,ln,ld=1,3,14.8
    f=(1-np.tanh(x/lb))/2
    a_conc=np.where(x<=0,1-.5*np.exp(x/ln),.5*np.exp(-x/ln))
    b_conc=1-a_conc
    contrast=b_conc-a_conc
    for ax in axes:
        ax.axvspan(-lb/2,lb/2,color=GREEN_FILL)
        ax.axvline(0,color=GRAY,ls=":",lw=.9)
    a,b,c,d,e=axes
    a.plot(x,f,color=BLUE)
    a.plot(x,1-f,color=ORANGE)
    a.text(-9,.59,r"Type A ($f_A$)",ha="center",color=BLUE)
    a.text(9,.59,r"Type B ($f_B$)",ha="center",color=ORANGE)
    a.annotate("",(ld,.32),(0,.32),arrowprops={"arrowstyle":"<->","color":INK})
    a.text(ld*.49,.39,r"$L_d$",ha="center")
    a.annotate("",(lb/2,1.07),(-lb/2,1.07),arrowprops={"arrowstyle":"|-|","color":GREEN})
    a.text(1.0,1.09,r"$L_b$",ha="left",color=GREEN)
    a.set(ylim=(0,1.23),ylabel="Fraction")
    a.set_title("(a) A and B overlap in a narrow band",loc="left")

    for source,color in ((-4,BLUE),(4,ORANGE)):
        b.plot(x,np.exp(-abs(x-source)/ln),color=color)
        b.axvline(source,ymax=.86,ls=":",color=color,lw=1)
    b.annotate("",(-4,.24),(-4-ln,.24),arrowprops={"arrowstyle":"<->","color":BLUE})
    b.text(-5.5,.075,r"$L_n=\sqrt{D_M/d}$",ha="center",color=BLUE)
    b.set(ylim=(0,1.12),ylabel=r"$J/J(0)$")
    b.set_title("(b) Each source contributes an exponential kernel",loc="left")

    c.plot(x,a_conc,color=BLUE,label=r"$n_A/P$")
    c.plot(x,b_conc,color=ORANGE,label=r"$n_B/P$")
    c.set(ylim=(0,1.13),ylabel="Concentration / P")
    c.legend(ncols=2,loc="center right",fontsize=10)
    c.set_title("(c) Sum the contributions from both domains",loc="left")

    d.plot(x,contrast,color=INK)
    narrow=abs(x)<=lb/2
    d.plot(x[narrow],(x/ln)[narrow],color=GREEN,ls="--",lw=2)
    d.axhline(0,color=GRAY,ls=":",lw=.8)
    d.text(4.1,-.58,r"Near contact: $\Delta w\simeq Ps/L_n$",color=GREEN)
    d.set(ylim=(-1.04,1.08),ylabel=r"$(w_A-w_B)/P$")
    d.set_title("(d) Fitness contrast changes slowly inside the band",loc="left")

    overlap=f*(1-f)
    e.plot(x,overlap,ls=":",color=GREEN,label=r"Overlap $f_A(1-f_A)$")
    e.plot(x,overlap*contrast,color=INK,label=r"Selection $f_A(1-f_A)\Delta w/P$")
    e.axhline(0,color=GRAY,ls=":",lw=.8)
    e.set(xlim=(-ld,ld),ylim=(-.065,.32),xlabel=r"Tangential coordinate $s$ (in units of $L_b$)",
          ylabel="Overlap / response")
    e.set_title("(e) Selection acts where both cell types occur",loc="left")
    e.legend(loc="upper right",fontsize=10)
    export(fig, "teaching_metabolites")


def pressure():
    # Periodic in s, p=0 at the outside, and zero normal flux at the inner edge.
    s=np.linspace(-2.5,2.5,96,endpoint=False)
    r=np.linspace(0,1,72)
    ds,dr=s[1]-s[0],r[1]-r[0]
    ss,rr=np.meshgrid(s,r)
    start=.61
    g=(rr>=start)*(1-.75*np.exp(-(ss/.52)**2))
    rate=np.fft.rfft(g,axis=1)
    solved=np.empty_like(rate)
    for i,k in enumerate(2*np.pi*np.fft.rfftfreq(s.size,ds)):
        lap=np.diag(np.full(r.size,-2/dr**2-k*k))+np.diag(np.full(r.size-1,1/dr**2),1)+np.diag(np.full(r.size-1,1/dr**2),-1)
        lap[0,1]=2/dr**2
        lap[-1,:]=0
        lap[-1,-1]=1
        rhs=-rate[:,i].copy()
        rhs[-1]=0
        solved[:,i]=np.linalg.solve(lap,rhs)
    p=np.fft.irfft(solved,n=s.size,axis=1)
    vr=-np.gradient(p,dr,axis=0,edge_order=2)
    vs=-np.gradient(p,ds,axis=1,edge_order=2)
    fig,axs=plt.subplots(2,2,figsize=(9.5,6.5),layout="constrained")
    a,b,c,d=axs.flat
    for ax,field,color,title in [(a,g,"YlGn","(a) Growth source"),(b,p,"Blues","(b) Shared pressure")]:
        ax.pcolormesh(ss,rr,field,cmap=color,shading="nearest",rasterized=True)
        ax.axhline(start,color=GRAY,ls="--",lw=1)
        ax.axhline(1,color=INK,lw=1.1)
        ax.set(xlim=(-2.5,2.45),ylim=(0,1.17),xlabel=r"$s$",ylabel=r"$r$")
        ax.set_title(title,loc="left")
    a.text(0,.78,"Slow lineage",ha="center",color=INK)
    a.annotate("",(-1.9,.985),(-1.9,start+.015),arrowprops={"arrowstyle":"<->","color":"white"})
    a.text(-2.02,.80,r"$\delta$",ha="right",va="center",color="white")
    b.text(1.78,1.075,r"$p=0$",ha="center")
    c.axvspan(-.48,.48,color=ORANGE_FILL)
    c.axhline(1,color=INK,lw=1.25)
    c.quiver(ss[4::8,5::9],rr[4::8,5::9],vs[4::8,5::9],vr[4::8,5::9],
             color=BLUE,scale_units="xy",angles="xy",scale=2.6,width=.006)
    c.set(xlim=(-2.5,2.45),ylim=(0,1.17),xlabel=r"$s$",ylabel=r"$r$")
    c.set_title("(c) Material moves outward",loc="left")
    time_step = .25
    independent_speed = (1-start)*(1-.75*np.exp(-(s/.52)**2))
    d.plot(s,time_step*independent_speed,ls="--",color=GRAY,label="Independent strips")
    d.plot(s,time_step*vr[-1],color=BLUE,label="Shared pressure")
    d.axvspan(-.48,.48,color=ORANGE_FILL)
    d.set(xlabel=r"$s$",ylabel=r"Advance $\Delta r=v_n\Delta t$",ylim=(0,.128))
    d.set_title("(d) Advance the exposed edge one step",loc="left")
    d.legend(loc="lower right",fontsize=12)
    export(fig,"teaching_pressure")


def depth():
    fig,(agar,water)=plt.subplots(1,2,figsize=(9.6,3.6),layout="constrained")
    diagram(agar,"(a) Colony growing on agar")
    agar.add_patch(Rectangle((.4,.5),9.2,.83,color=PALE))
    x=np.linspace(.67,9.41,170)
    h=1.33+3.35*np.clip(1-((x-5.01)/4.35)**2,0,1)
    agar.fill_between(x,1.33,h,color=BLUE_FILL)
    agar.fill_between(x,1.33,np.minimum(h,2.22),color=GREEN_FILL)
    agar.plot(x,h,color=INK)
    arrow(agar,(1,1.38),(1,4.58),r"$z$",(.68,4.53),GREEN)
    arrow(agar,(5.6,.35),(9.39,.35),r"$r$",(9.57,.34),BLUE)
    arrow(agar,(5.1,.77),(5.1,2.05),color=GREEN)
    arrow(agar,(7.47,1.97),(9.15,1.97),color=ORANGE)
    agar.text(4.9,3.05,"Interior biomass",ha="center")
    agar.text(6.45,1.63,"Growth zone",ha="center",color=GREEN)
    agar.text(3.18,.86,"Agar supply",ha="center",color=GREEN)
    diagram(water,"(b) Film fed from the water")
    for y,height,col in ((.5,.7,PALE),(1.2,2.9,BLUE_FILL),(3.04,1.06,GREEN_FILL),(4.1,1.55,"#EDF6FA")):
        water.add_patch(Rectangle((.9,y),8.45,height,color=col))
    water.axhline(4.1,xmin=.09,xmax=.935,color=INK,lw=1.2)
    arrow(water,(.57,1.2),(.57,4.15),r"$z$",(.31,3.91),GREEN)
    arrow(water,(3.2,4.87),(3.2,3.39),color=GREEN)
    arrow(water,(7.2,2.12),(7.2,4.68),color=ORANGE)
    water.text(4.95,5.25,"Mixed water",ha="center")
    water.text(5.0,3.48,"Active film",ha="center",color=GREEN)
    water.text(4.76,2.52,"Deeper biomass",ha="center")
    water.text(4.9,.82,"Impermeable base",ha="center",color=GRAY)
    export(fig,"teaching_depth")


def shape():
    fig,(edge,feedback)=plt.subplots(1,2,figsize=(9.8,3.7),layout="constrained")
    diagram(edge,"(a) Resolve one normal step")
    s=np.linspace(.35,9.6,160)
    h=1.9+1.9*np.exp(-((s-5.1)/1.62)**2)
    edge.fill_between(s,.72,h,color=BLUE_FILL)
    edge.plot(s,h,color=BLUE)
    edge.plot(s[(s>4.5)&(s<6.2)],h[(s>4.5)&(s<6.2)],color=ORANGE,lw=3.4)
    x0=3.75
    y0=np.interp(x0,s,h)
    slope=np.interp(x0,s,np.gradient(h,s))
    normal=1.82*np.array([-slope,1])/np.hypot(slope,1)
    end=(x0+normal[0],y0+normal[1])
    arrow(edge,(x0,y0),end,r"$v_n$",(end[0]-.28,end[1]+.12),BLUE)
    arrow(edge,(x0,y0),(end[0],y0),r"$u_s$",(x0-.60,y0-.4),ORANGE)
    edge.plot([x0-.38,x0+.8],[y0-.38*slope,y0+.8*slope],ls="--",color=GRAY,lw=1)
    edge.text(4.38,3.24,r"slope $h_s$",color=GRAY)
    edge.text(6.0,4.09,r"high $f(s,t)$",color=ORANGE)
    arrow(edge,(.6,.75),(.6,2.28),r"$h$",(.30,1.86),GREEN)
    arrow(edge,(.8,.69),(9.31,.69),r"$s$",(9.56,.69),INK)

    diagram(feedback,"(b) Composition and shape feed back")
    for x,y,w,h,c,label in [(1.07,3.72,7.85,1.35,ORANGE_FILL,r"Composition $f(s,t)$"),
                             (1.07,1.04,7.85,1.35,BLUE_FILL,r"Front position $h(s,t)$")]:
        feedback.add_patch(Rectangle((x,y),w,h,facecolor=c,edgecolor="none"))
        feedback.text(x+w/2,y+h/2,label,ha="center",va="center")
    arrow(feedback,(2.12,3.69),(2.12,2.46),r"$\alpha f$",(2.80,3.04),ORANGE)
    arrow(feedback,(7.68,2.46),(7.68,3.69),r"$-v_0h_s$",(6.66,3.04),BLUE)
    export(fig,"teaching_shape")


def synthesis():
    fig, ax=plt.subplots(figsize=(9.6,6.35),layout="constrained")
    diagram(ax,"One expanding colony, multiple physical descriptions",(0,10),(0,11.4))
    x=np.linspace(5.65,9.53,180)
    source=6.72
    rows=[
        ("Resource transport",r"$\partial_t c=D_M\nabla^2c+P-C$",GREEN_FILL,GREEN),
        ("Local growth",r"$g_i=\mu_i(c)m_i$",GREEN_FILL,GREEN),
        ("Mechanical displacement",r"$\nabla\cdot\mathbf{v}=g$ and force balance",BLUE_FILL,BLUE),
        ("Front and lineage",r"$h(s,t),\ f(s,t)$",ORANGE_FILL,ORANGE),
        ("Macroscopic organization","Spatial patterns and ancestry",PALE,INK),
    ]
    for i,(label,equation,fill,color) in enumerate(rows):
        y=9.1-1.91*i
        ax.add_patch(Rectangle((.18,y),4.76,1.45,facecolor=fill,edgecolor="none"))
        ax.text(.42,y+.99,label,ha="left",va="center",color=color,fontweight="bold")
        ax.text(.42,y+.43,equation,ha="left",va="center")
        ax.plot([x[0],x[-1]],[y+.2,y+.2],color=GRAY,alpha=.45,lw=.85)
        if i<4:
            arrow(ax,(2.58,y-.025),(2.58,y-.44),color=GRAY)

    ax.axvline(source,ymin=.14,ymax=.97,color=GRAY,lw=1,ls=":")
    ax.text(source,11.03,"Supply raised here",color=GREEN,ha="center")
    for y,sigma,color,fill in ((9.3,.85,GREEN,GREEN_FILL),
                               (7.39,.51,GREEN,GREEN_FILL),
                               (5.48,1.23,BLUE,BLUE_FILL)):
        signal=.94*np.exp(-((x-source)/sigma)**2)
        ax.fill_between(x,y,y+signal,color=fill)
        ax.plot(x,y+signal,color=color)
    ax.text(9.47,9.69,r"$c$",color=GREEN,ha="right")
    ax.text(9.47,7.77,r"$g$",color=GREEN,ha="right")
    ax.text(9.47,5.87,r"$\Delta r$",color=BLUE,ha="right")

    rim=3.80+.72*np.exp(-((x-source)/.94)**2)
    boundary=7.12
    ax.plot(x,rim,color=BLUE,ls="--",lw=1.2)
    for mask,color in ((x<=boundary,BLUE),(x>=boundary,ORANGE)):
        ax.plot(x[mask],rim[mask],color=color,lw=3.0)
    arrow(ax,(7.42,4.53),(7.98,4.53),"Lineage shift",(8.63,4.56),ORANGE)
    ax.fill_between(x,1.68,2.58,color=BLUE_FILL)
    ax.fill([7.68,8.03,8.82,7.25],[1.68,1.68,2.58,2.58],color=ORANGE_FILL)
    ax.plot([7.25,8.82],[2.58,2.58],color=ORANGE,lw=2)
    arrow(ax,(5.65,.95),(9.48,.95),r"$s$",(9.69,.95),INK)
    export(fig,"teaching_synthesis")


if __name__ == "__main__":
    configure_style()
    for draw in (coordinates, fisher_selection, fisher_migration, fisher, frontier,
                 ecology, metabolites, pressure, depth, shape, synthesis):
        draw()
