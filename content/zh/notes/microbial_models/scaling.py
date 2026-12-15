"""Dimensionless scaling checks. Run python scaling.py (NumPy, SciPy, Matplotlib).
The CSV reports ensemble means and standard errors across independent rings.
In the overlap panel the error column is unused. All random seeds are fixed.
"""
import csv
from pathlib import Path

from scipy.special import log_ndtr
import numpy as np
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

out = Path(__file__).resolve().parent
fonts = {f.name for f in font_manager.fontManager.ttflist}
font = next(f for f in ["Hiragino Sans GB", "Noto Sans CJK SC", "Microsoft YaHei",
                         "Heiti TC", "SimHei", "PingFang SC", "Songti SC"] if f in fonts)
print(font)
ink, red, blue, green, gold = "#243548", "#D44832", "#1264AC", "#00846D", "#DE9117"
mpl.rcParams.update({"font.family": ["DejaVu Sans", font], "font.size": 12,
    "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#9ea9b2",
    "axes.labelcolor": ink, "text.color": ink, "axes.titlelocation": "left",
    "axes.titlepad": 10, "axes.titlesize": 14, "lines.linewidth": 2,
    "xtick.color": ink, "ytick.color": ink, "legend.fontsize": 10.5,
    "legend.frameon": False, "axes.prop_cycle": mpl.cycler(color=[red,blue,green,gold])})


def panels(*titles, height=3.65):
    fig, axes = plt.subplots(1, len(titles), figsize=(10, height), layout="constrained")
    for a, title, letter in zip(axes, titles, "ABC"):
        a.set_title(letter+"   "+title)
        a.grid(color="#e6ebef", lw=.7)
        a.set_axisbelow(True)
    return axes


def save(name):
    plt.savefig(out/(name+".png"), dpi=165, facecolor="white")
    plt.close()
    print(name, flush=True)


records = []


def record(model, L, b, t, mean, se):
    records.extend(zip([model]*len(t), [L]*len(t), [b]*len(t), t, mean, se))


# Voter: async random-site copies, 1 sweep = L attempted updates.
rng = np.random.default_rng(20261)
L, runs = 512, 192
x = rng.integers(2, size=(runs,L), dtype=np.int8)
rows = np.arange(runs)
times = np.unique(np.geomspace(1,1024,80).round().astype(int))
data = []
for t in range(1,1025):
    events = rng.integers(2*L,size=(L,runs))
    for e in events:
        i = e//2
        x[rows,i] = x[rows,(i+2*(e%2)-1)%L]
    if t in times:
        data.append((x!=np.roll(x,1,axis=1)).mean(1))
data = np.array(data)
mean = data.mean(1)
se = data.std(1,ddof=1)/np.sqrt(runs)
record("voter",L,"",times,mean,se)
window = (times>=16)&(times<=512)
def slope(y):
    return np.polyfit(np.log(times[window]),np.log(y[window]),1)[0]
boot = [slope(data[:,rng.integers(runs,size=runs)].mean(1)) for _ in range(1000)]
print("voter slope, interval",slope(mean),np.percentile(boot,[2.5,97.5]))
a,b = panels("边界密度的衰减","乘回预测幂律后是否趋平？")
a.loglog(times,mean,color=blue,label="192 条链的平均")
a.loglog(times,.5/np.sqrt(np.pi*times),"--",color=ink,label="理论渐近式")
a.set(xlabel="时间（轮）",ylabel="边界密度")
a.legend()
b.semilogx(times,mean*np.sqrt(times),color=blue)
b.fill_between(times,(mean-2*se)*np.sqrt(times),(mean+2*se)*np.sqrt(times),color=blue,alpha=.18)
b.axhline(.5/np.sqrt(np.pi),color=ink,ls="--")
b.set(xlabel="时间（轮）",ylabel="边界密度 × 时间平方根")
save("21-voter-check")

# KPZ class: discrete single-step interface, random valley deposition.
# Periodic alternating sublattice updates, each valley grows by 2 with p=1/2.
a,b = panels("不同周长的界面宽度","按一维 KPZ 指数重标度")
curves = []
for L,col in zip([32,64,128,256],[blue,red,green,gold]):
    rng = np.random.default_rng(20262+L)
    runs = 192
    h = np.tile(np.arange(L,dtype=np.int32)%2,(runs,1))
    end = int(1.5*L**1.5)
    times = np.unique(np.rint(np.geomspace(1,end,100)).astype(int))
    data = []
    for t in range(1,end+1):
        for parity in (0,1):
            here,there = h[:,parity::2],h[:,1-parity::2]
            low = (here<there)&(here<np.roll(there,1-2*parity,axis=1))
            here += 2*(low & (rng.random(here.shape)<.5))
        if t in times:
            data.append(h.var(1))
    assert np.all(abs(h-np.roll(h,1,1))==1)
    data = np.array(data)
    W = np.sqrt(data.mean(1))
    se = data.std(1,ddof=1)/(2*W*np.sqrt(runs))
    record("single_step",L,"",times,W,se)
    a.loglog(times,W,color=col,label=f"L = {L}")
    b.loglog(times/L**1.5,W/np.sqrt(L),color=col)
    curves.append((times,W,L))
    print("KPZ saturated",L,np.mean(W[times>=L**1.5])/np.sqrt(L))
a.legend(ncol=2,loc="upper left")
a.set(xlabel="时间（轮）",ylabel="均方根宽度",ylim=(.54,10))
b.set(xlabel="时间 / 周长的 3/2 次方",ylabel="宽度 / 周长的平方根")
save("22-collapse")
for z in [1.5,2.0]:
    grid = np.geomspace(max(t[0]/L**z for t,w,L in curves),
                        min(t[-1]/L**z for t,w,L in curves),60)
    vals = np.array([np.interp(np.log(grid),np.log(t/L**z),w/np.sqrt(L)) for t,w,L in curves])
    print("relative spread", z, (vals.std(0)/vals.mean(0)).mean())

# Finite-size diagnostic: include absorbed runs as zeros, periodic demes.
sizes = np.array([16,32,64,128])
strengths = np.array([0.,.12,.36,.72])
runs = 96
N = 4
times = np.array([32,128,512,2048,4096])
H = np.empty((len(sizes),len(strengths),len(times),runs))
for j,L in enumerate(sizes):
    rng = np.random.default_rng(20263+L)
    f = np.full((len(strengths),runs,L),.5)
    for t in range(1,times[-1]+1):
        p = .76*f+.12*(np.roll(f,1,2)+np.roll(f,-1,2))
        p += strengths[:,None,None]*p*(1-p)*(1-2*p)
        f = rng.binomial(N,p)/N
        if t in times:
            H[j,:,np.searchsorted(times,t)] = (2*f*(1-f)).mean(2)
    print("stone",L,H[j].mean(-1).round(4))
    for i,s in enumerate(strengths):
        y = H[j,i]
        record("stone",L,s,times,y.mean(1),y.std(1,ddof=1)/np.sqrt(runs))
a,b = panels("固定时间，改变周长","周长加倍后混合度的比值")
means = H.mean(-1)
for i,(s,col) in enumerate(zip(strengths,[ink,blue,red,green])):
    a.errorbar(sizes,means[:,i,-1],yerr=H[:,i,-1].std(1,ddof=1)/np.sqrt(runs),
               fmt="o-",color=col,capsize=3,label=f"b = {s:g}")
    b.semilogx(times,means[3,i]/means[2,i],"o-",color=col)
a.set(xlabel="周长（小区数）",ylabel="第 4096 代的混合度",xticks=sizes)
a.legend(ncol=2,fontsize=9,loc="upper left")
a.set_ylim(0,means.max()*1.26)
b.set(xlabel="代数",ylabel="H(128) / H(64)")
b.axhline(1,color=ink,lw=1,ls=":")
save("23-finite")

# Laplace convolution of equal-width normalized Gaussians, sigma = 3.
# Integrate the overlap density across positive and negative displacements.
a,b = panels("几何重叠与交换范围","延长交换距离的两种结果")
ell = np.geomspace(.08,100,400)
sigma = np.sqrt(2)*3
x = np.linspace(-28,22,600)
for d,col in [(0,blue),(8,red)]:
    a.plot(x,np.exp(-.5*((x+d)/sigma)**2)/(sigma*np.sqrt(2*np.pi)),color=col,label=f"峰间距 {d}")
    M = sum(np.exp(.5*(sigma/ell)**2+u/ell+
            log_ndtr(-u/sigma-sigma/ell)) for u in [-d,d])/(2*ell)
    assert np.isfinite(M).all()
    b.semilogx(ell,M,color=col)
    record("overlap","",d,ell,M,[""]*len(ell))
    print("maximum",d,ell[M.argmax()],M.max())
a.set(xlabel="位移",ylabel="重叠积分")
a.legend()
b.set(xlabel="交换长度",ylabel="加权重叠")
save("20-exchange")
with (out/"scaling.csv").open("w",newline="") as handle:
    writer = csv.writer(handle)
    writer.writerow(["model","length","benefit_or_offset","time_or_ell","mean","standard_error"])
    writer.writerows(records)
