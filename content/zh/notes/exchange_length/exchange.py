"""Dimensionless illustrations for the exchange-length note.
Python with NumPy, SciPy, Matplotlib and a Chinese font. Run python exchange.py.
No external data. CSV columns: panel, curve parameter, horizontal, vertical.
"""
from pathlib import Path
import csv
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize_scalar, brentq
from scipy.special import log_ndtr
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

out = Path(__file__).resolve().parent
fonts = {f.name for f in font_manager.fontManager.ttflist}
font = next(f for f in ["Hiragino Sans GB", "Noto Sans CJK SC", "Microsoft YaHei",
                         "Heiti TC", "SimHei", "PingFang SC", "Songti SC"] if f in fonts)
ink, red, blue, green = "#25374a", "#c64628", "#1564ae", "#00826b"
mpl.rcParams.update({"font.family": ["DejaVu Sans",font],"font.size":12,
    "axes.spines.top":False,"axes.spines.right":False,"axes.edgecolor":"#95a4b0",
    "axes.labelcolor":ink,"text.color":ink,"axes.titlelocation":"left",
    "axes.titlepad":10,"axes.titlesize":14,"lines.linewidth":2.1,
    "xtick.color":ink,"ytick.color":ink,"legend.fontsize":10.5,"legend.frameon":False})
rows = []


def panels(title_a,title_b):
    fig,axes = plt.subplots(1,2,figsize=(10,3.9),layout="constrained")
    for ax,title in zip(axes,["A   "+title_a,"B   "+title_b]):
        ax.set_title(title)
        ax.grid(color="#e5ebf0",lw=.7)
        ax.set_axisbelow(True)
    return fig,*axes


def store(key,param,x,y):
    rows.extend((key,param,i,j) for i,j in zip(x,y))


# Unit of length w = sqrt(2) sigma. u = ell/w, delta = d/w.
def overlap(u,delta):
    return sum(np.exp(.5/u**2+y/u+log_ndtr(-y-1/u))
               for y in (delta,-delta))/(2*u)


def optimum(delta):
    if delta<=1:
        return 0.
    return minimize_scalar(lambda u:-overlap(u,delta),bounds=(.0001,2*delta),
                           method="bounded",options={"xatol":1e-11}).x


def direct(u,delta):
    # Independent quadrature after changing variable to |displacement| / u.
    def sym(t):
        return sum(np.exp(-t-.5*(delta+sign*u*t)**2)
                   for sign in (-1,1))/(2*np.sqrt(2*np.pi))
    return quad(sym,0,np.inf,epsabs=1e-13,epsrel=1e-12)[0]


w = np.sqrt(2)*3
delta = 8/w
grid = np.geomspace(.08,100,400)
peak = w*optimum(delta)
check = w*minimize_scalar(lambda u:-direct(u,delta),bounds=(.01,5),
                         method="bounded",options={"xatol":1e-11}).x
assert abs(peak-check)<1e-5
for u in [.03,.2,1,3]:
    assert abs(overlap(u,delta)-direct(u,delta))<1e-10
print("grid, continuous, quadrature:",grid[overlap(grid/w,delta).argmax()],peak,check)
fig,a,b = panels("临界间距两侧的重叠","最优长度从零连续升起")
u = np.geomspace(.01,10,400)
for d,col,label in [(.6,blue,"0.6"),(1,green,"1"),(delta,red,"1.89")]:
    y = overlap(u,d)/(np.exp(-.5*d**2)/np.sqrt(2*np.pi))
    a.semilogx(u,y,color=col,label=f"δ = {label}")
    store("relative_overlap",d,u,y)
a.axhline(1,color=ink,ls=":",lw=1)
a.set(xlabel="交换长度 u", ylabel="相对零长度的重叠",ylim=(0,1.75))
a.legend(loc="lower left")
ds = np.unique(np.r_[np.linspace(0,1,41),np.linspace(1.001,1.5,110),np.linspace(1.5,6,140)])
peaks = np.array([optimum(d) for d in ds])
store("optimal_length","",ds,peaks)
b.plot(ds,peaks,color=blue,label="连续极值")
b.plot(ds,ds,color=ink,ls="--",lw=1.4,label="远场近似 u = δ")
b.axvline(1,color=green,ls=":",lw=1.6)
b.scatter([delta],[peak/w],c=red,zorder=4)
b.annotate("图 20 的例子",xy=(delta,peak/w),xytext=(3.1,.7),
           arrowprops=dict(arrowstyle="->",color=ink))
b.set(xlabel="中心间距 δ",ylabel="最优交换长度",xlim=(0,6),ylim=(-.15,6.2))
b.legend()
fig.savefig(out/"threshold.png",dpi=170)
plt.close(fig)


# Complementary square wave: compare Fourier series and real-space formula.
def m(x):
    return np.tanh(x)/x


def gain(x):
    return m(x)-1/np.cosh(x)**2


def ratio(x,alpha):
    return np.exp(alpha*(1-m(x)))/(2*x)


odds = np.arange(1,4000,2)
for x in [.2,1,3,10]:
    fourier = 1-8/np.pi**2*np.sum(1/(odds**2*(1+(odds*np.pi/(2*x))**2)))
    assert abs(fourier-m(x))<1e-9
xc = minimize_scalar(lambda x:-gain(x),bounds=(.01,8),method="bounded").x
ac = 1/gain(xc)
print("critical feedback:",ac)
fig,a,b = panels("固定色块与孤立峰的区别","反馈能产生两条稳定分支")
r = np.geomspace(.015,30,500)
# The Gaussian has w=1, separation 8/(3 sqrt(2)); scale each by its supremum.
for y,col,label in [(overlap(r,delta)/overlap(peak/w,delta),red,"孤立高斯峰"),
                    (m(.5/r),blue,"交替色块")]:
    a.semilogx(r,y,color=col,label=label)
    store("geometry",label,r,y)
a.set(xlabel="交换长度 / 各自的参考长度",ylabel="相对各自上确界的重叠",ylim=(-.03,1.08))
a.legend(loc="lower center")
alpha = 4
folds = [brentq(lambda z:alpha*gain(z)-1,lo,hi) for lo,hi in [(.01,xc),(xc,15)]]
print("folds:",ratio(np.array(folds),alpha))
for i,(lo,hi) in enumerate(zip([.01,*folds],[*folds,1000])):
    x = np.geomspace(lo,hi,600)
    y = ratio(x,alpha)
    store("feedback",alpha,y,m(x))
    b.semilogx(y,m(x),color=red if i==1 else blue,ls="--" if i==1 else "-",
               label=["稳定","不稳定",None][i])
for x in folds:
    b.scatter([ratio(x,alpha)],[m(x)],color=ink,s=25,zorder=5)
b.axvspan(*ratio(np.array(folds),alpha),alpha=.08,color=blue)
b.set(xlabel="交换长度 / 基准块宽",ylabel="归一化交换量 m",xlim=(.2,12),ylim=(-.03,1.08))
b.legend(loc="upper left")
fig.savefig(out/"feedback.png",dpi=170)
with (out/"curves.csv").open("w",newline="") as f:
    writer=csv.writer(f)
    writer.writerow(["panel","parameter","x","y"])
    writer.writerows(rows)
