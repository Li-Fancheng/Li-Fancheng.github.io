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
    fig, (top, cross) = plt.subplots(1, 2, figsize=(9.3, 2.6), layout="constrained")
    diagram(top, "In the substrate plane", (0, 10), (0, 5))
    top.set_aspect("equal")
    top.add_patch(Circle((3, 2.45), 1.93, facecolor=BLUE_FILL, edgecolor=INK))
    top.add_patch(Circle((3, 2.45), .77, facecolor="none", edgecolor=GRAY, ls="--"))
    top.plot(3, 2.45, "o", ms=3, color=INK)
    arrow(top, (3, 2.45), (5.36, 2.45), r"$r$", (3.96, 2.75), BLUE)
    angle = np.linspace(0, .76, 44)
    top.plot(3 + 1.93*np.cos(angle), 2.45 + 1.93*np.sin(angle), color=ORANGE, lw=3.2)
    arrow(top, (4.52, 3.60), (4.38, 3.82), color=ORANGE)
    top.text(6.0, 3.72, r"$s=R\theta$", color=ORANGE, ha="center", va="center")
    top.text(2.62, 2.13, r"$\theta$", color=INK, ha="center", va="center")

    diagram(cross, "Across the thickness", (0, 10), (0, 5))
    cross.set_aspect("equal")
    cross.add_patch(Rectangle((1.15, .83), 7.55, .34, color=PALE))
    x = np.linspace(1.33, 8.12, 120)
    height = 1.17 + 2.85 * np.clip(1-((x-4.35)/3.76)**2, 0, 1)
    cross.fill_between(x, 1.17, height, color=GREEN_FILL)
    cross.plot(x, height, color=GREEN)
    arrow(cross, (.86, 1.16), (.86, 4.22), r"$z$", (.52, 3.75), GREEN)
    arrow(cross, (4.65, .60), (8.13, .60), r"$r$", (8.53, .59), BLUE)
    cross.text(4.35, 2.19, "Biomass", ha="center")
    export(fig, "teaching_coordinates")


def fisher():
    fig, axs = plt.subplots(2, 2, figsize=(9.8, 6.7), layout="constrained")
    seed, growth, comove, dispersion = axs.flat
    dx, dt = .12, .002
    x = dx*np.arange(-430, 431)
    u = np.where(np.abs(x) < 2.2, .75, 0.)
    seed.fill_between(x, u, color=BLUE_FILL)
    seed.plot(x, u, color=BLUE)
    seed.axvline(2.2, color=GRAY, ls="--", lw=1)
    seed.text(4.3, .51, "Empty", color=GRAY)
    seed.set(xlim=(-8, 11), ylim=(0, 1.03), xlabel=r"$r/\ell$", ylabel=r"$u$")
    seed.set_title("(a) Localized inoculation", loc="left")

    diffusive = u.copy()
    times = (6, 12, 18)
    profiles = []
    for step in range(1, round(times[-1]/dt)+1):
        for state, rate in ((u, 1), (diffusive, 0)):
            centre = state[1:-1]
            lap = (state[2:] + state[:-2] - 2*centre)/dx**2
            centre += dt*(lap + rate*centre*(1-centre))
        if step == round(times[0]/dt):
            growth.plot(x, diffusive, color=GRAY, ls="--", label="Diffusion alone")
            growth.plot(x, u, color=GREEN, label="Diffusion + growth")
        if step in {round(t/dt) for t in times}:
            profiles.append(u.copy())
    growth.set(xlim=(-8, 15), ylim=(0, 1.03), xlabel=r"$r/\ell$", ylabel=r"$u$")
    growth.set_title(r"(b) After the same time", loc="left")
    growth.legend(loc="upper right", fontsize=12)
    right = x >= 0
    for time, profile, color in zip(times, profiles, (ORANGE, BLUE, GREEN)):
        crossing = np.interp(.5, profile[right][::-1], x[right][::-1])
        comove.plot(x[right]-crossing, profile[right], color=color, label=rf"$g_0t={time}$")
    comove.axvline(0, ls="--", lw=1, color=GRAY)
    comove.set(xlim=(-6, 8), ylim=(0, 1.03), xlabel=r"$(r-X_{1/2}(t))/\ell$", ylabel=r"$u$")
    comove.set_title("(c) Align the half-density points", loc="left")
    comove.legend(loc="upper right", fontsize=12)
    lam = np.linspace(.24, 3.35, 300)
    dispersion.plot(lam, lam+1/lam, color=BLUE)
    dispersion.plot(1, 2, "o", color=ORANGE)
    dispersion.axvline(1, ymin=0, ymax=.12, ls="--", lw=1, color=GRAY)
    dispersion.annotate(r"$c_*=2\sqrt{D_cg_0}$", (1, 2), (1.42, 2.79), color=ORANGE,
                        arrowprops={"arrowstyle": "-", "color": ORANGE})
    dispersion.set(xlim=(0, 3.35), ylim=(1.65, 4.7), xlabel=r"$\lambda\ell$",
                   ylabel=r"$c/\sqrt{D_cg_0}$")
    dispersion.set_title("(d) Candidate speeds", loc="left")
    export(fig, "teaching_fisher")


def frontier():
    fig, axs = plt.subplots(2, 2, figsize=(9.7, 6.8), layout="constrained")
    colony, strip, measure, slopes = axs.flat
    rr = np.linspace(1., 3., 130)
    frac = (rr-1)/2
    centre = .38 + .10*np.sin(9*frac) + .15*frac
    width = .38*(1-frac) * (1 + .13*np.sin(22*frac))
    lo, hi = centre-width, centre+width
    diagram(colony, "(a) Track two sector boundaries", (-4.14, 4.7), (-3.5, 3.55))
    colony.set_aspect("equal")
    colony.add_patch(Circle((0,0), 3.2, facecolor=BLUE_FILL, edgecolor=BLUE))
    for r in (1, 2., 3.):
        colony.add_patch(Circle((0,0), r, facecolor="none", edgecolor=GRAY, ls="--", lw=.9))
    colony.fill(np.r_[rr*np.cos(lo), (rr*np.cos(hi))[::-1]],
                np.r_[rr*np.sin(lo), (rr*np.sin(hi))[::-1]], color=ORANGE_FILL, zorder=3)
    for theta in (lo, hi):
        colony.plot(rr*np.cos(theta), rr*np.sin(theta), color=ORANGE, zorder=4)
    colony.plot(rr[-1]*np.cos(hi[-1]), rr[-1]*np.sin(hi[-1]), "o", color=ORANGE, zorder=5)
    arrow(colony, (0,0), (2.42,0), r"$R$", (.89,-.32), BLUE)
    colony.add_patch(Arc((0,0), 1.1, 1.1, theta1=0, theta2=58, color=INK))
    colony.text(.68,.44,r"$\theta$")
    colony.set_anchor("C")

    strip.fill_betweenx(rr, lo, hi, color=ORANGE_FILL)
    strip.plot(lo, rr, color=ORANGE)
    strip.plot(hi, rr, color=ORANGE)
    strip.plot(hi[-1], rr[-1], "o", color=ORANGE)
    strip.annotate("Exit from front", (hi[-1],rr[-1]), (.94,3.15), ha="center",
                   arrowprops={"arrowstyle":"-", "color":ORANGE}, color=ORANGE, fontsize=13)
    strip.set(xlim=(-.2,1.3), ylim=(.95,3.37), xticks=[], yticks=[1,2,3],
              xlabel=r"Angle $\theta$ (unwrapped)", ylabel=r"Radius $R$")
    strip.set_title("(b) Unwrap the traces", loc="left")

    w = np.linspace(0, 1, 115)
    drift = .28+.36*w
    y = drift + .12*np.sin(19*w) + .035*np.sin(59*w)
    measure.axvspan(.18,.81,color=BLUE_FILL)
    measure.plot(w,y,color=ORANGE)
    mask=(w>=.18)&(w<=.81)
    measure.plot(w[mask], np.polyval(np.polyfit(w[mask], y[mask], 1), w[mask]), ls="--",color=INK)
    wi=np.argmin(abs(w-.425))
    fit=np.polyval(np.polyfit(w[mask], y[mask], 1),w[wi])
    measure.annotate("",(w[wi],y[wi]),(w[wi],fit),arrowprops={"arrowstyle":"<->","color":INK})
    measure.text(.46,(fit+y[wi])/2,r"$y$",va="center")
    measure.annotate("",(.81,.21),(.18,.21),arrowprops={"arrowstyle":"<->","color":BLUE})
    measure.text(.5,.16,r"$x$",color=BLUE,ha="center")
    measure.set(xlim=(0,1),ylim=(.095,.84),xticks=[],yticks=[],xlabel="Distance along contour")
    measure.set_title("(c) Remove the local trend",loc="left")

    lengths=np.geomspace(1,80,90)
    slopes.loglog(lengths,lengths,color=GRAY,ls="--",label="Diffusive: 1")
    slopes.loglog(lengths,lengths**1.31,color=ORANGE,label="Reference: 1.31")
    slopes.set(xlabel=r"Window length $x$",ylabel=r"$\langle y^2\rangle$")
    slopes.set_title("(d) Read the log–log slope",loc="left")
    slopes.legend(loc="upper left",fontsize=12)
    export(fig,"teaching_frontier")


def metabolites():
    fig, axes=plt.subplots(4,1,figsize=(8.2,8.2),sharex=True,layout="constrained")
    x=np.linspace(-15,15,701)
    lb,ln,ld=1,3,15
    f=(1-np.tanh(x/lb))/2
    n_a=np.where(x<=0,1-.5*np.exp(x/ln),.5*np.exp(-x/ln))
    n_b=1-n_a
    for ax in axes:
        ax.axvspan(-lb/2,lb/2,color=GREEN_FILL)
        ax.axvline(0,color=GRAY,ls=":",lw=1)
    a,b,c,d=axes
    a.fill_between(x,0,np.heaviside(-x,.5),color=BLUE_FILL,step="mid")
    a.fill_between(x,0,np.heaviside(x,.5),color=ORANGE_FILL,step="mid")
    a.plot(x,f,color=BLUE)
    a.plot(x,1-f,color=ORANGE)
    a.text(-8,.48,"A domain",ha="center",color=BLUE)
    a.text(8,.48,"B domain",ha="center",color=ORANGE)
    a.annotate("",(ld,.72),(0,.72),arrowprops={"arrowstyle":"<->","color":INK})
    a.text(ld*.48,.77,r"$L_d$",ha="center")
    a.set(ylim=(0,1.12),ylabel=r"$f_A, f_B$")
    a.set_title("(a) Cell sources and domain size",loc="left")
    b.plot(x,np.exp(-abs(x)/ln),color=GREEN)
    b.annotate("",(ln,.32),(0,.32),arrowprops={"arrowstyle":"<->","color":GREEN})
    b.text(.52*ln,.14,r"$L_n$",ha="center",color=GREEN)
    b.set(ylim=(0,1.1),ylabel=r"$J(s)/J(0)$")
    b.set_title("(b) Molecules sample both sides",loc="left")
    c.plot(x,n_a,color=BLUE,label=r"$n_A/P$")
    c.plot(x,n_b,color=ORANGE,label=r"$n_B/P$")
    c.plot(x,n_b-n_a,color=GRAY,ls="--",label=r"$(n_B-n_A)/P$")
    c.set(ylim=(-1.05,1.17),ylabel="Concentration")
    c.set_title("(c) Concentrations cross within the overlap",loc="left")
    c.legend(ncols=3,loc="lower right",fontsize=11.5)
    d.plot(x,f*(1-f),ls=":",color=GREEN,label=r"$f_A(1-f_A)$")
    d.plot(x,f*(1-f)*(n_b-n_a),color=ORANGE,label=r"$f_A(1-f_A)\Delta w/P$")
    d.text(0,.285,r"$L_b$",color=GREEN,ha="center")
    d.set(xlim=(-ld,ld),ylim=(-.06,.32),xlabel=r"Shared tangential coordinate $s$",ylabel="Overlap / response")
    d.set_title("(d) Selection acts where cells overlap",loc="left")
    d.legend(loc="upper right",fontsize=11.5)
    export(fig,"teaching_metabolites")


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
    d.plot(s,.4*(1-.75*np.exp(-(s/.52)**2)),ls="--",color=GRAY,label="Independent strips")
    d.plot(s,vr[-1],color=BLUE,label="Shared pressure")
    d.axvspan(-.48,.48,color=ORANGE_FILL)
    d.set(xlabel=r"$s$",ylabel=r"$v_n$ (scaled)",ylim=(0,.51))
    d.set_title("(d) Speed at the exposed edge",loc="left")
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
    fig,ax=plt.subplots(figsize=(9.2,5.4),layout="constrained")
    diagram(ax,"From local processes to colony patterns",(0,10),(0,10))
    rows=[
        ("Resource transport",r"$\partial_t c=D_M\nabla^2c+P-C$",GREEN_FILL,GREEN),
        ("Local production",r"$g_i=\mu_i(c)m_i$",GREEN_FILL,GREEN),
        ("Mechanical transport",r"$\nabla\cdot\mathbf{v}=g$  +  force balance",BLUE_FILL,BLUE),
        ("Front and lineage",r"$h(s,t),\ f(s,t)$",ORANGE_FILL,ORANGE),
        ("Spatial organization","Mixing, sectors, separation",PALE,INK),
    ]
    for i,(label,equation,fill,color) in enumerate(rows):
        y=8.58-1.77*i
        ax.add_patch(Rectangle((.58,y),8.83,1.18,facecolor=fill,edgecolor="none"))
        ax.text(.93,y+.58,label,ha="left",va="center",color=color,fontweight="bold")
        ax.text(8.98,y+.58,equation,ha="right",va="center")
        if i<4:
            arrow(ax,(5,y-.035),(5,y-.57),color=GRAY)
    export(fig,"teaching_synthesis")


if __name__ == "__main__":
    configure_style()
    for draw in (coordinates,fisher,frontier,metabolites,pressure,depth,shape,synthesis):
        draw()
