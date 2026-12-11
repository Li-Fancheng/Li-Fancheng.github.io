# Fisher–KPP 进阶数学笔记
## 行波存在、速度上下界与初态选择

从[主线的波尾和热核](01_fisher_kpp.md#speed-selection)可以看到临界速度的物理来源。下面依次处理波形存在、初值问题的严格速度界、有限时间迟滞和浅初始尾。沿用主线的 $D_c,g_0,\xi$ 与归一化密度 $u$。

## 1. 行波存在与速度选择证明 {#fisher-appendix}

### 1.1 用相平面把波尾连回饱和区 {#phase-plane}

波尾只检查了 $U$ 接近 0 时的行为。要得到完整的波，还得从 $U=1$ 出发，找一条一路下降到 $U=0$ 的轨道。把下降的斜率记成 $W=-U'$，二阶方程变成相平面上的两个一阶方程，

$$
U'=-W,\qquad W'=\frac{g_0U(1-U)-cW}{D_c}.
$$

在 $(U,W)=(1,0)$ 附近，令 $V=1-U$。线性化得到 $D_cV''+cV'-g_0V=0$，有一个正的特征根 $\kappa=(-c+\sqrt{c^2+4D_cg_0})/(2D_c)$。沿 $V\propto e^{\kappa \xi}$ 的分支离开 $(1,0)$，$\xi\to-\infty$ 时 $V\to0$，而 $\xi$ 增大时 $V\gt 0$、$W=V'\gt 0$，剖面开始下降。

对任意 $c\ge c_*$，取较小的正根 $\lambda=\lambda_-$，就能把这条轨道关在 $0\lt U\lt 1$、$0\lt W\lt \lambda U$ 的区域内。刚从 $(1,0)$ 出来时，它在区域里面。两条斜率边界上的运动方向都朝向区域内部。

- 在 $W=0$ 且 $0\lt U\lt 1$ 时，$W'=g_0U(1-U)/D_c\gt 0$，轨道指向上方。
- 在 $W=\lambda U$ 时，利用 $D_c\lambda^2-c\lambda+g_0=0$，
  $$
  (W-\lambda U)'=\frac{g_0U(1-U)-c\lambda U}{D_c}+\lambda^2U
  =-\frac{g_0}{D_c}U^2\lt 0.
  $$
  轨道也指回区域内部。

区域内 $U'\lt 0$，同时 $U'\ge-\lambda U$，所以 $U$ 不会在有限的 $\xi$ 内掉到 0。它一直下降，因而有极限。又因为 $\int W\,d\xi$ 等于 $U$ 累计降下来的量，而带内 $W'$ 有界，$W$ 最终趋于零。若 $U$ 的极限仍在 $(0,1)$，$W'$ 就会趋于一个正数，与 $W\to0$ 矛盾。这样轨道确实从 $(1,0)$ 连到了 $(0,0)$，也就给出了完整的非负行波。

到这里，$c_*$ 还是**最小可行速度**。要知道一团局部接种的细胞为什么取这个速度，必须把 $t$ 放回推导。

### 1.2 上界，任何固定阈值都不能长期跑过 $c_*$ {#speed-upper-bound}

Fisher–KPP 的增长项满足 $g_0\,u(1-u)\le g_0u$。因此，拿真实初值 $u_0$ 去解线性方程 $v_t=D_c v_{xx}+g_0v$，就有 $u\le v$。这里用的是抛物型方程的**比较原理**。初始时两者一样，假如 $u$ 试图从下方超过 $v$，两曲线初次接触处的差 $u-v$ 取空间最大值，扩散项无法把这个最大值推高，真实增长项又至多等于线性增长项。

对局部接种、前方为空的阶跃，或右侧衰减足够快的初态，都能选一个常数 $A\gt 0$，使 $u_0(x)\le A e^{-\lambda_* x}$。热核处处为正，可以把这个指数包络放进卷积中。记 $G_t(y)=e^{-y^2/(4D_ct)}/\sqrt{4\pi D_ct}$，将指数配方后得到 $\int G_t(y)e^{\lambda_* y}\,dy=e^{D_c\lambda_*^2t}$。于是

$$
\begin{aligned}
u(x,t)&\le e^{g_0t}\int_{\mathbb R}G_t(y)u_0(x-y)\,dy\\
&\le A e^{-\lambda_* x+(g_0+D_c\lambda_*^2)t}
= A e^{-\lambda_*(x-c_*t)}.
\end{aligned}
$$

因此凡是达到 $\theta$ 的位置，都满足 $x\le c_*t+\lambda_*^{-1}\log(A/\theta)$。这个固定距离除以 $t$ 会消失，给出 $\limsup_{t\to\infty}X_\theta(t)/t\le c_*$。高密度饱和只会削弱局部线性增长，正是这里能用线性方程从上方控制整个剖面的原因。

### 1.3 下界，任何稍慢的观察者终会被前沿赶上 {#speed-lower-bound}

![小包在两个移动零端之间平移，增长率覆盖随行和两端漏失](figures/teaching_fisher_packet.svg)

*下界证明的读图起点。* A 同一个低密度小包被放进宽度 $2L$ 的移动窗口，两端始终为零。B 绿色是可以保证的低密度增长，蓝色是维持速度 $c$ 的代价，橙色是有限窗口两端的扩散损失。把 $c$ 放在 $c_*$ 以下，仍能留出增长余量。取更宽的 $L$ 可减小橙色那一段。

固定 $0\lt c\lt c_*$。在以 $c$ 向右移动的区间 $-L\lt \xi\lt L$ 里，考虑一个两端都是零、内部都为正的小包

$$
\psi_c(\xi)=e^{-c\xi/(2D_c)}\cos\!\left(\frac{\pi \xi}{2L}\right).
$$

移动坐标中的线性算子是 $D_c\partial_\xi^2+c\partial_\xi$。把 $\psi_c=e^{-c\xi/(2D_c)}\phi$ 代进去，$\phi'$ 的系数恰好抵消。再用 $\phi''=-(\pi/(2L))^2\phi$，得到

$$
D_c\psi_c''+c\psi_c'=-\left(\frac{c^2}{4D_c}+\frac{D_c\pi^2}{4L^2}\right)\psi_c.
$$

括号里第一项是跟着移动区间走付出的代价，第二项是把两端固定为零造成的扩散损失。对任意足够小的 $\varepsilon\gt 0$，在 $0\le u\le\varepsilon$ 有 $f(u)\ge g_0(1-\varepsilon)u$。由于 $c^2/(4D_c)\lt g_0$，可以先选 $\varepsilon$ 足够小，再选 $L$ 足够大，使

$$
g_0(1-\varepsilon)-\frac{c^2}{4D_c}-\frac{D_c\pi^2}{4L^2}\gt 0.
$$

取一个很小的振幅 $B\gt 0$，让 $B\psi_c\le\varepsilon$。在移动区间内，扩散、移动与增长相加至少为零，所以形状固定的 $B\psi_c$ 是真实解的**下解**。从非零初值出发，扩散使任意正时刻的解在有限区间上严格为正。选一个这样的时刻 $t_0$，再缩小 $B$，就可把小包放在真实剖面下面。之后两端的小包始终为零，内部由比较原理保证 $u$ 始终盖住它。

小包只保证一个很小的密度，所以还要等它长到我们要测的阈值。每当移动区间的中心抵达某个位置，就在那个位置**停下**，用宽度仍为 $2L$ 的静止区间估计接下来的增长。刚才留下的小包至少有 $B e^{-cL/(2D_c)}\phi(\xi)$。在静止区间内让下解取 $b(q)\phi(\xi)$，其中 $q$ 是停下后经过的时间，并取

$$
b'=\gamma b-g_0b^2,\qquad
\gamma=g_0-\frac{D_c\pi^2}{4L^2},\qquad
b(0)=Be^{-cL/(2D_c)}.
$$

把 $b\phi$ 代回原方程，左侧减右侧等于 $-g_0b^2\phi(1-\phi)\le0$，所以下解成立。中心处 $\phi(0)=1$，而 $b$ 趋于 $\gamma/g_0$。把 $L$ 取到满足 $\gamma/g_0\gt \theta$，就存在一个固定等待时间 $T$，让中心密度达到 $\theta$。$T$ 取决于 $c$ 和所选阈值，跟已经走了多远无关。

于是移动小包在时刻 $t-T$ 抵达的地方，时刻 $t$ 已经达到 $\theta$。这给出 $X_\theta(t)\ge c(t-T-t_0)$。除以 $t$ 并令 $t\to\infty$，有 $\liminf X_\theta(t)/t\ge c$。每个 $c\lt c_*$ 都可用，故下界可以逼近 $c_*$。与上界合起来，

$$
\boxed{\lim_{t\to\infty}\frac{X_\theta(t)}{t}=2\sqrt{D_cg_0}
\qquad (0\lt \theta\lt 1).}
$$

这个推导也解释了为什么增长项的具体形状可以放宽。上界用到 $f(u)\le f'(0)u$，移动小包只用到低密度下的 $f(u)\simeq f'(0)u$。对满足 KPP 条件且 $f(u)\gt 0$（$0\lt u\lt 1$）的一般单稳态增长，前沿后方仍会长向饱和。不同增长曲线可以塑造不同的波体，却共享由 $D_c$ 与 $f'(0)$ 得出的速度。[KPP（1937），§§ 2–3](https://irimas.math.cnrs.fr/wp-content/uploads/2025/01/KPP.pdf) · [Aronson 与 Weinberger（1978）](https://doi.org/10.1016/0001-8708(78)90130-5)

## 2. 陡尾初态的有限时间迟滞 {#front-transient}

[主线的波尾图](01_fisher_kpp.md#travelling-wave)把剖面在同一阈值上对齐，只展示形状的收敛。若回到实验坐标，用水平线 $u=1/2$ 量相邻时刻的前沿间距，初期的间距会偏小，后来才接近速度 2 对应的间距。对这类阶跃初态，Bramson 的结果给出了更细的无量纲位置，

$$
\frac{X_\theta(t)}{\ell}=2\tau-\frac32\log\tau+O(1),\qquad \tau=g_0t.
$$

也就是说，长期的速度极限是 2，位置相对匀速直线 $2\tau$ 仍有随时间增长的对数落后。用早期的几张图估速度时，这段弛豫可能已经够大，足以影响和理论的比较。[Hamel、Nolen、Roquejoffre 与 Ryzhik（2013）](https://www.aimsciences.org/article/doi/10.3934/nhm.2013.8.275)

### 用吸收边界读出 $3/2$ 的来源 {#bramson-shift}

从临界参考系 $\xi=x-c_*t$ 开始，在波尾线性化并写成 $u=e^{-\lambda_*\xi}W$。临界关系 $c_*=2D_c\lambda_*$ 和 $D_c\lambda_*^2-c_*\lambda_*+g_0=0$ 分别消掉 $W_\xi$ 和 $W$ 项，得到 $W_t=D_cW_{\xi\xi}$。主线的自由热核给出 $t^{-1/2}$ 的振幅。波体已饱和，长期匹配还要约束线性波尾在靠近波体一侧的边界条件。可用半直线吸收边界做物理估计。令 $y\gt0$ 从这条边界向前量，镜像构造给出热核

$$
G_t(y-y')-G_t(y+y')
=\frac{e^{-(y-y')^2/(4D_ct)}-e^{-(y+y')^2/(4D_ct)}}{\sqrt{4\pi D_ct}}.
$$

在匹配区域 $1\ll y/\ell\ll \sqrt{g_0t}$ 且源距 $y'$ 有限时，两项的首项抵消，比自由热核多出一个量级为 $yy'/(D_ct)$ 的因子。波尾的幅度因此带有 $t^{-3/2}$。临界行波的尾部含有 $y e^{-\lambda_*y}$，与该核提供的 $y$ 因子匹配。若前沿相对 $c_*t$ 落后 $\Delta(t)$，原来的指数包络带来 $e^{\lambda_*\Delta(t)}$。使两侧的匹配振幅保持同一量级需要 $e^{\lambda_*\Delta(t)}t^{-3/2}$ 约为常数，所以 $\Delta(t)\simeq (3/2\lambda_*)\log(g_0t)$。这是系数的匹配解释。严格结果还要估计饱和区与波尾的连接，可参见基于比较原理的证明。[Hamel 等（2013）](https://www.aimsciences.org/article/doi/10.3934/nhm.2013.8.275)

## 3. 缓慢衰减的初态为何选出更快的波 {#shallow-initial-tail}

若初态在前方远处就有形如 $A e^{-\lambda_0x}$ 的长尾，且 $0\lt \lambda_0\lt \lambda_*$，那么上面的临界指数包络盖不住它。线性方程会把这个尾部放大为 $A e^{-\lambda_0 x+(D_c\lambda_0^2+g_0)t}$。在 Fisher–KPP 方程中，这样的初始尾巴会选出 $D_c\lambda_0+g_0/\lambda_0\gt c_*$。远方预先已经有细胞缓慢衰减地排列，局部接种的热核图像于是少算了一份来源。[van Saarloos（2003），§§ 2.4、2.7.6](https://www.damtp.cam.ac.uk/user/gold/pdfs/teaching/vansaarloos.pdf)

再展开一次热核，便能看到这条分支来自哪里。若初始指数尾仅在右侧，沿 $x=ct$ 观察，右半线卷积的指数为

$$
g_0t-\frac{(ct-y)^2}{4D_ct}-\lambda_0y .
$$

对初始位置 $y$ 做配方，最大贡献位于 $y_*=(c-2D_c\lambda_0)t$。取指数刚好不增不减的速度 $c=D_c\lambda_0+g_0/\lambda_0$，则 $y_*/t=g_0/\lambda_0-D_c\lambda_0$。当 $\lambda_0\lt\lambda_*$ 时，该位置在已存在浅尾的右侧，随时间继续往前移，因此更快的传播有初始来源。若 $\lambda_0\gt\lambda_*$，驻点已经落到积分区外，形式上的另一支速度不能由这样的陡尾选出。这个核计算解释了分支的来源，非线性传播结论以单稳态 KPP 模型为前提。[van Saarloos（2003），§ 2.7.6](https://www.damtp.cam.ac.uk/user/gold/pdfs/teaching/vansaarloos.pdf)
