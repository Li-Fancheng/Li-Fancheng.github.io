"""Double-topic diffusion figures and checks. Python, NumPy, SciPy, Matplotlib.
The CSV uses long format: figure, series, horizontal coordinate, value.
"""
import csv
from itertools import product
from math import comb
from scipy.special import roots_hermitenorm, xlogy
from scipy.stats import binom, norm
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

P, N, L = .8, 128, 2048
MU = 2*P-1
DATA = []


def record(figure, series, x, y):
    DATA.extend((figure, series, a, b) for a,b in zip(x,y))


def pair():
    fig,(a,b) = plt.subplots(1,2,figsize=(9.5,4.4), layout="constrained")
    a.set_title("A   两个词元，四个状态")
    a.set(xlim=(-1.75,1.75),ylim=(-1.58,1.58))
    a.axis("off")
    for i,j in product([-1,1],repeat=2):
        s = ("猫" if i==1 else "狗")+" "+("喵" if j==1 else "汪")
        mass = (1+i*j*MU**2)/4
        a.text(i,j,f"{s}\n{mass:.2f}",ha="center",va="center",fontsize=15,
               bbox=dict(boxstyle="round,pad=.44",fc="white",
                         ec=BLUE if i==j else GRAY,lw=1.8))
        if i==j:
            continue
        origin = np.array([i,j])
        for dest in [np.array([-i,j]), np.array([i,-j])]:
            direction = (dest-origin)/2
            offset = np.array([-direction[1],direction[0]])*.081
            for sign,color,weight in [(1,BLUE,2.2),(-1,"#8595A6",1.25)]:
                start, stop = (origin,dest) if sign==1 else (dest,origin)
                shift = (.39*direction+offset)*sign
                a.annotate("", stop-shift+2*sign*offset, start+shift,
                           arrowprops=dict(arrowstyle="-|>",lw=weight,color=color,
                                           mutation_scale=15))
    a.text(0,.15,"每跳只改一格",ha="center",va="center",size=13)
    a.text(0,-.18,r"$\rho=0.36$",ha="center",va="center",size=14,color=GRAY)
    b.set_title("B   两个连续变量，两个高斯分量")
    q = np.linspace(-2.8,2.8,360)
    x,y = np.meshgrid(q,q)
    var = 1-MU**2
    density = sum(np.exp(-((x-c)**2+(y-c)**2)/(2*var))
                  for c in [MU,-MU])/(4*np.pi*var)
    b.grid(False)
    b.contour(x,y,density,levels=density.max()*np.array([.035,.105,.22,.40,.62,.83,.95]),
              cmap="viridis",vmin=0,vmax=density.max()*1.23,linewidths=1.9)
    b.plot([-MU,MU],[-MU,MU],"+",color=RED,ms=14,mew=3)
    b.set(aspect="equal",xlabel=r"$x_1$",ylabel=r"$x_2$",xticks=[-2,-1,0,1,2],
          yticks=[-2,-1,0,1,2])
    save(fig,"pair")


def split():
    fig,axes = plt.subplots(2,3,figsize=(10.9,5.75),sharex=True,sharey="row",
                            layout="constrained")
    j = np.arange(N+1)
    zd = (2*j-N)/np.sqrt(N)
    zg = np.linspace(-5,5,501)
    for col,k in enumerate([.25,1,6.25]):
        a,b = axes[:,col]
        a.set_title(fr"$\kappa={k:g}$",loc="center",pad=8)
        u = np.sqrt(k/N)
        var = 1-u*u
        mass = .5*(binom.pmf(j,N,(1+u)/2)+binom.pmf(j,N,(1-u)/2))
        np.testing.assert_allclose(mass.sum(),1.)
        dg = .5*(norm.pdf(zg,np.sqrt(k),np.sqrt(var))+norm.pdf(zg,-np.sqrt(k),np.sqrt(var)))
        dd = mass*np.sqrt(N)/2
        vg = (2*np.sqrt(k)*np.tanh(np.sqrt(k)*zg/var)-(1+u*u)*zg)/var
        vd = (2*np.sqrt(k)*np.tanh(np.sqrt(N)*np.arctanh(u)*zd)-(1+u*u)*zd)/var
        for ax, discrete, cont, label in [(a,dd,dg,"density"),(b,vd,vg,"drift")]:
            ax.plot(zg,cont,color=RED,label="双高斯")
            ax.plot(zd,discrete,"o",ms=3.4,mec=BLUE,mfc="white",mew=1.05,label="双主题")
            ax.set(xlim=(-5,5),xticks=[-4,-2,0,2,4])
            record("split",f"{label}_D_k{k}",zd,discrete)
            record("split",f"{label}_G_k{k}",zg,cont)
        a.set(ylim=(-.008,.42),yticks=[0,.1,.2,.3,.4])
        b.axhline(0,color=INK,lw=.9)
        b.set(ylim=(-4.4,4.4),yticks=[-4,-2,0,2,4],xlabel=r"$z=\sqrt{N}\,m$")
    axes[0,0].set_ylabel("概率密度")
    axes[1,0].set_ylabel("反向漂移")
    axes[0,2].legend(loc="upper center",ncols=2,handlelength=1.3,columnspacing=.8)
    save(fig,"split")


def entropy(q):
    return -xlogy(q,q)-xlogy(1-q,1-q)


def info():
    fig,(a,b) = plt.subplots(1,2,figsize=(10.35,4.1),layout="constrained")
    a.set_title("A   两次生成选中同一主题")
    b.set_title("B   已知主题，单格还剩多少信息？")
    # Use a short sequence so finite-size corrections can be seen.
    n = 8
    k = np.linspace(0,n*MU**2,161)
    u = np.sqrt(k/n)
    j = np.arange(n+1)
    cd = np.tanh(np.arctanh(u[:,None])*(2*j-n))
    phi_d = .5+.5*(binom.pmf(j,n,(1+u[:,None])/2)*cd**2).sum(axis=1)
    z,w = roots_hermitenorm(360)

    def overlap(x):
        h = x[:,None]+np.sqrt(x[:,None])*z
        return .5+.5*np.tanh(h)**2 @ w/np.sqrt(2*np.pi)

    phi_g = overlap(k/(1-u**2))
    phi_inf = overlap(k)
    a.plot(k,phi_g,color=RED,label="高斯，N = 8")
    a.plot(k,phi_d,color=BLUE,marker="o",markevery=13,mfc="white",ms=5,label="二元，N = 8")
    a.plot(k,phi_inf,color=INK,ls="--",lw=1.7,label="高维极限")
    a.plot([1],overlap(np.array([1.])),marker="o",color=INK)
    for label,y in [("binary",phi_d),("gaussian",phi_g),("limit",phi_inf)]:
        record("clones",label,k,y)
    a.set(xlim=(0,k[-1]),ylim=(.48,1),xlabel="信号强度  κ",
          ylabel="同主题概率",xticks=[0, .5, 1, 1.5, 2, 2.5])
    a.legend(loc="lower right")
    x = np.linspace(0,1,501)
    for xp,yp,color,ls,label,key in [
            (x,entropy((1-MU*x)/2)-entropy((1-x)/2),BLUE,"-","二元翻转","binary"),
            (x[:-1],.5*np.log((1-(MU*x[:-1])**2)/(1-x[:-1]**2)),RED,"-","高斯 OU","gaussian"),
            (x,x*entropy(P),GREEN,"--","吸收掩码","mask")]:
        b.plot(xp,yp,color=color,ls=ls,label=label)
        record("information",key,xp,yp)
    b.axhline(entropy(P),color=GRAY,ls=":",lw=1.4)
    b.text(.25,entropy(P)+.038,r"$h(0.8)$",color=GRAY)
    b.set(xlim=(0,1.015),ylim=(0,1.03),xlabel="保真度  α",ylabel="互信息（nat）")
    b.legend(loc="upper left")
    save(fig,"information")


def masked(k, count=L):
    if k == 0:
        return .5, 1/(2*count)
    j = np.arange(k+1)
    copies = np.array([comb(k,i) for i in j])
    a = P**j*(1-P)**(k-j)
    b = a[::-1]
    same_topic = np.sum(copies*a*a/(a+b))
    present = -np.expm1(count*(np.log1p(-a)+np.log1p(-b)))
    return same_topic, np.dot(copies,present)/(2*count)


def records():
    k = np.arange(33)
    c, row = np.array([masked(i) for i in k]).T
    cov = 2*MU**2*(1-c)
    fig,(a,b) = plt.subplots(1,2,figsize=(10.45,4.1),layout="constrained")
    a.set_title("A   主题和行号何时变得明确？")
    b.set_title("B   还没填的两格有多相关？")
    a.plot(k,c,"o-",color=BLUE,label="同主题（总体）",ms=4.7)
    a.plot(k,row,"s-",color=RED,label="同行号（经验）",ms=4.2)
    a.axvline(5,color=GRAY,ls=":",lw=1.4)
    a.axvline(np.log(L)/entropy(P),color=GRAY,ls="--",lw=1.4)
    a.text(5.6,.49,"5 格",color=GRAY)
    a.text(16,.16,"15.24 格",color=GRAY)
    a.set(xticks=[0,5,10,15,20,25,30],yticks=[0,.25,.5,.75,1],xlim=(-.45,32.45),
          ylim=(-.032,1.05),ylabel="重合概率",xlabel="已揭开位置数  k")
    a.legend(loc="upper left",bbox_to_anchor=(0,-.21),ncols=2,handlelength=1.5,
             columnspacing=1.2,borderaxespad=0)
    b.plot(k,cov,"o-",ms=5,color=GREEN)
    b.plot(5,cov[5],"o",ms=8,color=INK)
    b.annotate(f"5 格后为 {cov[5]:.4f}",(5,cov[5]),(6.8,.18),
               arrowprops={"arrowstyle":"->","color":GRAY,"lw":1.25})
    b.set(xticks=[0,5,10,15,20],xlim=(-.35,20.4),ylim=(-.009,.38),
          xlabel="已揭开位置数  k",ylabel="平均条件协方差")
    for label,y in [("topic",c),("record",row),("covariance",cov)]:
        record("mask",label,k,y)
    save(fig,"records")


def checks():
    # Verify p_t, the denoiser identity and lumped jump rates by enumerating all strings.
    n = 6
    words = np.array(list(product([-1,1], repeat=n)))
    p0 = sum(np.prod((1+c*MU*words)/2,axis=1) for c in [-1,1])/2
    for alpha in [.05,.55,.93]:
        u = MU*alpha
        K = np.prod((1+alpha*words[:,None,:]*words[None,:,:])/2,axis=2)
        pt = p0 @ K
        a = words.sum(axis=1)*np.arctanh(u)
        np.testing.assert_allclose(pt,((1-u**2)/4)**(n/2)*np.cosh(a))
        clean = (K.T @ (p0[:,None]*words))/pt[:,None]
        ratio = (1+alpha**2-2*alpha*words*clean)/(1-alpha**2)
        for idx,x in enumerate(words):
            nb = np.count_nonzero(words!=x,axis=1)==1
            diff = words[nb]-x
            direct = pt[nb]/pt[idx]
            np.testing.assert_allclose(direct,ratio[idx,np.argmax(abs(diff),axis=1)])
            m,c = x.mean(),np.tanh(a[idx])
            for sign in [-1,1]:
                rate = direct[diff.sum(axis=1)*sign>0].sum()/2
                reduced = n*(1-sign*m)*(1+u*u+sign*2*u*c)/(4*(1-u*u))
                np.testing.assert_allclose(rate,reduced)
    # Average explicit posterior overlaps over every four-row, two-column dataset.
    small = np.array(list(product([-1,1], repeat=2)))
    law = np.prod((1+MU*small)/2,axis=1)
    for k in [0,1,2]:
        expected = 0.
        for ids in product(range(4),repeat=4):
            rows = small[list(ids)]
            prob = np.prod(law[list(ids[:2])])*np.prod(law[::-1][list(ids[2:])])
            match = (rows[:,None,:k]==rows[None,:,:k]).all(axis=2)
            post = match/match.sum(axis=1,keepdims=True)
            expected += prob*np.sum(post**2)/4
        np.testing.assert_allclose(expected,masked(k,count=2)[1])
    print("Exact checks passed. k_C =",np.log(L)/entropy(P))
    for k in [0,5,14,15]:
        print(k,*masked(k))


if __name__ == "__main__":
    checks()
    pair()
    split()
    info()
    records()
    with (OUT/"curves.csv").open("w",newline="",encoding="utf-8") as file:
        writer = csv.writer(file)
        writer.writerow(["figure","series","x","value"])
        writer.writerows(DATA)
