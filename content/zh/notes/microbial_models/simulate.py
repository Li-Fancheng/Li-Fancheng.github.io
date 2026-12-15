"""Dimensionless teaching examples for the microbial models note.
Run python simulate.py with NumPy, SciPy, Matplotlib and a Chinese font.
PNG files go next to this script. No experimental data or paper fits.
"""
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.spatial import cKDTree
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import ListedColormap, LinearSegmentedColormap

out = Path(__file__).resolve().parent
fonts = {f.name for f in font_manager.fontManager.ttflist}
font = next(f for f in ["Hiragino Sans GB", "Noto Sans CJK SC", "Microsoft YaHei",
                         "Heiti TC", "SimHei", "PingFang SC", "Songti SC"] if f in fonts)
print(font)
ink, red, blue, green, gold = "#243548", "#D44832", "#1264AC", "#00846D", "#DE9117"
two = ListedColormap([blue, red])
mix = LinearSegmentedColormap.from_list("mix", [blue, "#fcf9ef", red])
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


def heat(a, z, cmap, **kw):
    a.grid(False)
    return a.imshow(z, origin="lower", aspect="auto", interpolation="nearest", cmap=cmap, **kw)


def lap(z):
    return np.roll(z, 1, -1)+np.roll(z, -1, -1)-2*z


def grad(z):
    return (np.roll(z, -1, -1)-np.roll(z, 1, -1))/2


def ode(rhs, y, end):
    t = np.linspace(0, end, 500)
    sol = solve_ivp(rhs, (0, end), y, t_eval=t, rtol=1e-8, atol=1e-10)
    assert sol.success
    return t, sol.y


# 1. Symmetric competition. Opposite initial biases use the same coefficients.
for ax, c in zip(panels("弱竞争   a = 0.5", "强竞争   a = 2"), [.5, 2]):
    for i, x0 in enumerate([.55, .45]):
        t, (x,y) = ode(lambda t,z: z*(1-z-c*z[::-1]), [x0,1-x0], 22)
        ax.plot(t,x, color=[red,blue][i], ls=["-","--"][i], label=["红色初占 55%","红色初占 45%"][i])
    ax.axhline(1/(1+c), color=ink, ls=":", label="内部平衡")
    ax.set(xlabel="时间", ylabel="红色丰度", ylim=(-.03,1.05))
    ax.legend(loc="lower right" if c<1 else "center right")
save("01-lv")

# 2. Resource-dependent growth and a shared resource balance, unit yields.
a,b = panels("Monod 生长曲线", "共享资源的动态收支")
R = np.linspace(0,3,300)
mu = lambda r: np.array([1.35*r/(1.2+r), .82*r/(.16+r)])
for u,col in zip(mu(R), [red, blue]):
    a.plot(R,u,color=col)
a.axhline(.4, color=ink, ls=":", label="损失率")
a.scatter([.4*1.2/.95,.4*.16/.42],[.4,.4], c=[red,blue], zorder=4)
a.set(xlabel="资源浓度", ylabel="比生长速率")
a.legend()
def shared(t,z):
    r = z[2]
    return [*(z[:2]*(mu(r)-.4)), .4*(3-r)-z[:2]@mu(r)]
t, z = ode(shared,[.12,.12,3],38)
for u,name in zip(z,["红色","蓝色","资源"]):
    b.plot(t,u,label=name)
b.set(xlabel="时间", ylabel="丰度或资源浓度")
b.legend()
save("02-resources")

# 3. One-dimensional Fisher front, fixed boundary values.
a,b = panels("密度波向右传播", "半高点逐渐接近理论速度")
x = np.arange(-15,110,.25)
u = (x<=0).astype(float)
pos = []
for j in range(4001):
    if j in (0,1000,2000,3000,4000):
        a.plot(x,u, color=plt.cm.viridis(.13+.18*j/1000),label=f"t = {j//100}")
    pos.append(np.interp(.5,u[::-1],x[::-1]))
    u[1:-1] += .01*(np.diff(u,2)/.25**2+u[1:-1]*(1-u[1:-1]))
a.set(xlabel="位置",ylabel="归一化密度",xlim=(-10,95))
a.legend(ncol=5,loc="upper center",columnspacing=.7,handlelength=1.2)
a.set_ylim(-.05,1.25)
b.plot(np.arange(4001)/100, np.gradient(pos,.01), color=blue)
b.axhline(2,color=ink,ls="--",label="渐近速度 2")
b.set(xlabel="时间",ylabel="瞬时速度",xlim=(1,40),ylim=(.8,2.1))
b.legend(loc="lower right")
save("03-front")

# 4. Keller–Segel: periodic conservative face flux, screened Poisson signal.
rng = np.random.default_rng(4)
init = 1+.033*rng.normal(size=160)
q2 = 4*np.sin(np.pi*np.fft.fftfreq(160))**2
for a,chi in zip(panels("扩散占优   χ = 0.75","趋化占优   χ = 1.5"),[.75,1.5]):
    u = init.copy()
    frames = []
    for j in range(1000):
        if j%5==0:
            frames.append(u.copy())
        c = np.fft.ifft(np.fft.fft(u)/(1+q2)).real
        flux = u-np.roll(u,-1)+chi*.5*(u+np.roll(u,-1))*(np.roll(c,-1)-c)
        u += .04*(np.roll(flux,1)-flux)
    assert np.isclose(u.sum(), init.sum()) and u.min()>0
    img = heat(a,frames,"RdBu_r",extent=(0,160,0,40),vmin=.9,vmax=1.1)
    a.set(xlabel="位置",ylabel="时间")
plt.colorbar(img,ax=plt.gcf().axes,label="密度",extend="both")
save("04-chemotaxis")

# 5. One attempted asynchronous copy per site per sweep on average.
rng = np.random.default_rng(5)
n = 320
v = rng.integers(2,size=n)
history = []
for _ in range(800):
    history.append(v.copy())
    for i,d in zip(rng.integers(n,size=n),rng.choice([-1,1],n)):
        v[i] = v[(i+d)%n]
a,b = panels("一维选民模型的时空图","色块边界逐渐消失")
heat(a,history,two)
a.set(xlabel="格点",ylabel="时间（轮）")
b.loglog(np.arange(1,801),np.sum(np.diff(history,axis=1)!=0,axis=1)+
         (np.array(history)[:,0]!=np.array(history)[:,-1]),color=blue,label="单次轨迹")
b.loglog([3,700],90/np.sqrt([3,700]),ls="--",color=ink,label="斜率 −1/2 参考线")
b.set(xlabel="时间（轮）",ylabel="边界数")
b.legend()
save("05-voter")

# 6. Finite demes, nearest-neighbor migration and binomial drift.
def stone(seed, size, benefit=0, repeats=1):
    rng = np.random.default_rng(seed)
    f = np.full((repeats,160),.5)
    for _ in range(300):
        yield f
        p = f+.12*lap(f)
        p += benefit*p*(1-p)*(1-2*p)
        f = rng.binomial(size,p)/size


for a,n in zip(panels("小群体   N = 6","大群体   N = 60"), [6,60]):
    img = heat(a,np.array(list(stone(6,n)))[:,0],mix,vmin=0,vmax=1)
    a.set(xlabel="小区位置",ylabel="代数")
plt.colorbar(img,ax=plt.gcf().axes,label="红色比例")
save("06-stone")

# 7. Uniform perimeter-site Eden model, followed by a random adjacent parent.
rng = np.random.default_rng(7)
steps = [(0,1),(0,-1),(1,0),(-1,0)]
age = np.full((301,301),np.nan)
colors = age.copy()
edge, seen = [], set()


def occupy(i,j,t,col):
    age[i,j], colors[i,j] = t,col
    for di,dj in steps:
        p = i+di,j+dj
        if np.isnan(age[p]) and p not in seen:
            edge.append(p)
            seen.add(p)


for i,j in np.argwhere(((np.indices(age.shape)-150)**2).sum(0)<=12**2):
    age[i,j] = 0
for i,j in np.argwhere(age==0):
    occupy(i,j,0,rng.integers(2))
for t in range(1,41601):
    k = rng.integers(len(edge))
    i,j = edge[k]
    seen.remove(edge[k])
    edge[k] = edge[-1]
    edge.pop()
    parents = [colors[i+di,j+dj] for di,dj in steps if np.isfinite(age[i+di,j+dj])]
    occupy(i,j,t,parents[rng.integers(len(parents))])
for a,field,cmap in zip(panels("按占据时间着色","按亲本颜色着色",height=4.4),[age,colors],["viridis",two]):
    heat(a,field[18:-18,18:-18],cmap)
    a.set_aspect("equal")
    a.axis("off")
save("07-eden")

# 8. KPZ with a symmetric discretization of squared slopes.
a,b = panels("同一条界面的高度涨落","64 次模拟的均方根宽度")
h = np.zeros((64,512))
rng = np.random.default_rng(8)
width = []
for j in range(1,5001):
    left,right = h-np.roll(h,1,1),np.roll(h,-1,1)-h
    h += .1*(right-left+.22*(left**2+left*right+right**2))+.32*rng.normal(size=h.shape)
    h -= h.mean(1,keepdims=True)
    width.append(np.sqrt(np.mean(h**2)))
    if j in [40,500,5000]:
        a.plot(h[0],lw=1.35,label=f"t = {j/10:g}")
assert np.isfinite(h).all()
a.set(xlabel="横向位置",ylabel="相对平均高度")
a.legend(ncol=3,loc="upper center")
a.margins(y=.24)
b.loglog(np.arange(1,5001)/10,width,color=blue,label="模拟")
b.loglog([2,400],.59*np.array([2,400])**(1/3),color=ink,ls="--",label="斜率 1/3 参考线")
b.set(xlabel="时间",ylabel="界面宽度")
b.legend()
save("08-kpz")

# 9. Sequential random walks; relaunch on leaving the outer circle.
rng = np.random.default_rng(9)
field = np.full((801,801),np.nan)
adj = np.zeros(field.shape,bool)
dxy = np.array(steps)
radius = 0
i = j = 0
for t in range(4001):
    field[400+i,400+j] = t
    adj[400+i+dxy[:,0],400+j+dxy[:,1]] = True
    radius = max(radius,np.hypot(i,j))
    if t==4000:
        break
    launch = radius+6
    kill = 2*launch+10
    assert kill<350
    i,j = 400,400
    while True:
        if i*i+j*j>kill**2:
            angle = rng.uniform(0,2*np.pi)
            i,j = np.rint(launch*np.array([np.cos(angle),np.sin(angle)])).astype(int)
        xx,yy = np.cumsum(dxy[rng.integers(4,size=512)],axis=0).T
        xx += i
        yy += j
        far = xx**2+yy**2>kill**2
        hits = adj[(400+xx)%801,(400+yy)%801]
        stop = np.flatnonzero(hits|far)
        k = stop[0] if stop.size else -1
        i,j = xx[k],yy[k]
        if hits[k] and not far[k]:
            break
for a,n in zip(panels("早期   800 个粒子","后期   4 000 个粒子",height=4.3),[800,4000]):
    r = int(radius)+4
    z = field[400-r:401+r,400-r:401+r]
    heat(a,np.where(z<=n,z,np.nan),"viridis",vmin=0,vmax=4000)
    a.set_aspect("equal")
    a.axis("off")
save("09-dla")

# 10. Vicsek model on a periodic square, matched initial conditions.
for a,noise in zip(panels("弱角噪声","强角噪声",height=4.3),[.42,2.95]):
    rng = np.random.default_rng(10)
    xy = rng.random((280,2))
    th = rng.uniform(-np.pi,np.pi,len(xy))
    for j in range(140):
        links = cKDTree(xy,boxsize=1).sparse_distance_matrix(
            cKDTree(xy,boxsize=1),.13,output_type="coo_matrix")
        links.data.fill(1)
        e = np.exp(1j*th)
        xy = (xy+.024*np.c_[e.real,e.imag])%1
        th = np.angle(links@e)+rng.uniform(-noise,noise,len(e))
    a.grid(False)
    a.quiver(*xy.T,np.cos(th),np.sin(th),color=blue,pivot="mid",scale=19,width=.005)
    a.set(xticks=[],yticks=[],xlim=(0,1),ylim=(0,1),aspect="equal")
    a.set_xlabel(f"极性序参量 P = {abs(np.exp(1j*th).mean()):.2f}")
save("10-vicsek")

# 11. Overdamped compressible active nematic, strong friction; Qxx + i Qxy.
rng = np.random.default_rng(11)
z = .05*(rng.normal(size=(96,96))+1j*rng.normal(size=(96,96)))
dy = lambda z: grad(z.T).T
for j in range(501):
    # gamma = 1, zeta = 1.2, negligible pressure and viscosity.
    u = -1.2*(grad(z.real)+dy(z.imag))
    v = -1.2*(grad(z.imag)-dy(z.real))
    if j==500:
        break
    z += .05*((.6-3*abs(z)**2)*z+lap(z)+lap(z.T).T
              -u*grad(z)-v*dy(z)+1j*(grad(v)-dy(u))*z)
assert np.isfinite(z).all()
a,b = panels("局部取向与有序程度","取向变化驱动的速度场",height=4.45)
for ax,arr,cmap in [(a,2*abs(z),"viridis"),(b,np.hypot(u,v),"magma")]:
    img = heat(ax,arr,cmap,vmin=0)
    ax.set(aspect="equal",xticks=[],yticks=[])
    plt.colorbar(img,ax=ax,shrink=.75)
Y,X = np.mgrid[1:96:3,1:96:3]
th = .5*np.angle(z[Y,X])
a.quiver(X,Y,np.cos(th),np.sin(th),pivot="mid",headlength=0,headaxislength=0,
         headwidth=1,width=.004,scale=39,color=ink)
b.quiver(X,Y,u[Y,X],v[Y,X],pivot="mid",width=.0034,color="white",scale=3)
save("11-nematic")

# 12–13. Periodic competition and front shape in a co-moving frame.
x = np.arange(-120,120)
f0 = .5*(np.tanh((x+25)/4)-np.tanh((x-25)/4))


def front(beta=0, speed=0, chiral=0, selection=0):
    f,h = f0.copy(), np.zeros_like(f0)
    for j in range(800):
        slope = grad(h)
        ux = -beta*slope
        adv = np.where(ux>0, f-np.roll(f,1),np.roll(f,-1)-f)
        h += .1*(speed*f+chiral*grad(f)+.8*lap(h)+.5*slope**2)
        f += .1*(.25*lap(f)+selection*f*(1-f)-ux*adv)
        assert f.min()>-1e-9 and f.max()<1+1e-9
    return h,f


a,b = panels("凸起相对平坦背景的高度","同一时刻的红色比例")
for beta,col,label in [(0,blue,"无反馈"),(1,red,"有反馈")]:
    h,f = front(beta=beta,speed=.18,selection=.015)
    for ax,z in [(a,h),(b,f)]:
        ax.plot(x,z,color=col,label=label)
        ax.set(xlim=(-100,100),xlabel="沿前沿的位置")
a.set_ylabel("相对高度")
b.set_ylabel("红色比例")
a.legend()
b.legend()
save("12-feedback")

a,b = panels("同一色块的两条边界","手性翻转后峰谷互换")
a.fill_between(x,0,f0,color=red)
a.fill_between(x,f0,1,color=blue)
a.set(ylabel="初始组分",ylim=(0,1))
for k in [.85,-.85]:
    h,_ = front(chiral=k)
    b.plot(x,h,label=f"手性系数 {k:+.2f}")
b.axhline(0,color=ink,lw=.8)
b.set_ylabel("相对高度")
b.legend(loc="upper center",ncol=2)
b.set_ylim(-3.6,4.8)
for ax in (a,b):
    for p in [-25,25]:
        ax.axvline(p,ls=":",color=ink,lw=1)
    ax.set(xlabel="沿前沿的位置",xlim=(-90,90))
save("13-chiral")

# 14. Same local population and migration, different restoring terms.
a,b = panels("局部组分的分布","混合度的时间演化")
for strength,col in [(0,blue),(.12,gold),(.55,green)]:
    f = np.array(list(stone(14,16,strength,96)))
    H = (2*f*(1-f)).mean(axis=2)
    name = f"b = {strength:g}"
    p = np.bincount(np.rint(f[-1].ravel()*16).astype(int),minlength=17)/f[-1].size
    a.plot(np.arange(17)/16,p,"o-",ms=4,color=col,label=name)
    b.plot(H.mean(axis=1),color=col,label=name)
    lo,hi = np.quantile(H,[.1,.9],axis=1)
    b.fill_between(np.arange(len(H)),lo,hi,color=col,alpha=.16)
a.set(xlabel="第 299 代的红色比例",ylabel="小区占比")
b.set(xlabel="代数",ylabel="局部混合度",ylim=(0,.53))
b.legend(loc="lower left")
a.legend(loc="upper center",ncol=3,handlelength=1.3,columnspacing=1)
a.set_ylim(-.01,.28)
save("14-drift")

# 15. Kinematic illustration: a traveling Gaussian input and linear memory.
x = np.linspace(-35,15,501)
for ax,tau in zip(panels("响应快   τ = 0.5","响应慢   τ = 10"),[.5,10]):
    g = np.zeros_like(x)
    for t in np.arange(-100,0,.025):
        g += .025*(np.exp(-.5*((x-t)/4)**2)-g)/tau
    ref = np.exp(-.5*(x/4)**2)
    ax.plot(x,ref,label="先行信号")
    ax.plot(x,g,label="滞后响应")
    ax.axvline(x[g.argmax()],ls=":",color=blue,lw=1.2)
    ax.set(xlabel="共动坐标（向右推进）",ylabel="振幅",ylim=(-.02,1.12))
    ax.legend(loc="upper left")
save("15-lag")

# 16. Sample two orientation distributions related by a 90-degree rotation.
rng = np.random.default_rng(16)
Y,X = np.mgrid[0:9,0:13]
theta = rng.normal(0,.27,X.shape)
for a,ang in zip(panels("长轴沿法向排列","长轴沿切向排列"),[theta,theta+np.pi/2]):
    S = abs(np.exp(2j*ang).mean())
    A = (np.cos(ang)**2).mean()-.5
    a.grid(False)
    a.axvline(13,color=red)
    a.quiver(X,Y,np.cos(ang),np.sin(ang),pivot="mid",headlength=0,
             headaxislength=0,headwidth=1,scale=17,width=.01,color=blue)
    a.set(xlim=(-.7,15),ylim=(-.7,8.7),aspect="equal",xticks=[],yticks=[],
          xlabel=f"S = {S:.2f}       法向投影 = {A:+.2f}")
    a.annotate("",xy=(14.95,4),xytext=(13,4),arrowprops=dict(arrowstyle="->",color=red,lw=2))
    for spine in a.spines.values():
        spine.set_visible(False)
save("16-projection")

# 17. Mirror-related boundaries. Compare mixed and chiral contributions.
x = np.linspace(-20,20,401)
a,b = panels("翻转前后的初始速度增量","半和与半差分离两种贡献")
w = .5*(1+np.tanh(x/5))
def velocity(f):
    return 4*.6*f*(1-f)+4*np.gradient(f,x)
v1,v2 = velocity(w),velocity(1-w)
a.plot(x,v1,label="蓝到红")
a.plot(x,v2,label="红到蓝")
b.plot(x,(v1+v2)/2,label="半和 · 互利",color=green)
b.plot(x,(v1-v2)/2,label="半差 · 手性",color=gold)
for ax in (a,b):
    ax.set(xlabel="距边界的有符号距离",ylabel="速度增量",ylim=(-.04,1.1))
    ax.legend()
save("17-mirror")

# 18. Lagged overlap; integral normalization for the two profiles.
a,b = panels("两个错开的归一化剖面","平移后的重叠量")
dx = .05
x = np.arange(-30,30,dx)
A,B = [np.exp(-.5*((x-c)/3)**2)/(3*np.sqrt(2*np.pi)) for c in [0,-8]]
C = np.correlate(B,A,"full")*dx
delta = np.arange(1-len(A),len(A))*dx
assert np.isclose(delta[C.argmax()],-8)
a.plot(x,A,label="a")
a.plot(x,B,label="b")
a.set(xlabel="共动坐标",ylabel="归一化密度",xlim=(-24,16))
a.legend()
b.plot(delta,C,color=green)
b.axvline(0,ls=":",color=ink)
b.scatter([-8,0],[C.max(),C[len(A)-1]],color=ink,zorder=3)
b.annotate("峰值位移 −8",xy=(-8,C.max()),xytext=(1,.084),arrowprops=dict(arrowstyle="->"))
b.set(xlabel="位移",ylabel="重叠积分",xlim=(-24,16),ylim=(-.003,.11))
save("18-overlap")

# 16b. Passive tracers on a line. No replication, selection, or cell mechanics.
# Match the random signs and rotate all axes by 90 degrees in the control.
rng = np.random.default_rng(160)
a,b = panels("相同对齐度，不同法向位移","外侧区域中的组分")
samples = 50000
origin = rng.uniform(-10,0,samples)
normal, tangent = origin.copy(), origin.copy()
hist = []
for j in range(1,81):
    theta = rng.normal(0,.4,samples)
    sign = rng.choice([-1,1],samples)
    normal += sign*np.cos(theta)
    tangent -= sign*np.sin(theta)
    hist.append([(normal>0).sum(),(tangent>0).sum()])
for z,name in [(normal,"法向组"),(tangent,"切向组")]:
    a.hist(z,bins=np.arange(-40,41),density=True,histtype="step",lw=2,label=name)
a.axvline(0,color=ink,ls=":")
a.set(xlabel="法向位置",ylabel="概率密度",xlim=(-30,22))
a.legend()
counts = np.array(hist)
b.plot(np.arange(1,81),counts[:,0]/counts.sum(1),color=red,label="法向组占比")
b.axhline(.5,ls="--",color=ink,label="全局占比")
b.set(xlabel="步数",ylabel="比例",ylim=(.4,.85))
b.legend(loc="upper right",ncol=2)
save("16b-transport")
