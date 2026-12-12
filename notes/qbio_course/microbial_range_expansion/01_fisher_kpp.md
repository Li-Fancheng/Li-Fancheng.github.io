# Fisher–KPP and Traveling Waves
## 反应扩散、行波与波速选择

**坐标**　$x$ 沿培养基平面的径向 $r$，$\xi=x-ct$ 是随波坐标。模型不解析垂直深度 $z$。

![俯视与剖面中的径向、切向和深度坐标](figures/teaching_coordinates.svg)

Fisher（1937）用一条密度均匀的海岸线作为一维生境，研究有利等位基因能否以恒定速度传播。模型只需描述频率随位置的变化，因此可以独立考察局部选择和短程迁移。[Fisher（1937），原文开篇](https://digital.library.adelaide.edu.au/items/5b0c933a-5355-4733-8cd9-b610bc67b5a3)

## 1. 局部选择与迁移 {#fisher-1937}

### 1.1 局部选择与频率动力学 {#local-selection}

忽略迁移时，令 $A$、$B$ 分别为同一小块区域中两种类型的数量，$N=A+B$，有利类型的频率是 $p=A/N$。两种类型共享背景净增长率 $g$，有利类型每单位时间多出 $\sigma\gt 0$ 的净增长率。

![同一选择差下的 A、B、总数与两组重叠的频率曲线](figures/teaching_fisher_selection.svg)

*机制图 1 · 共同增长率与频率* A 的颜色区分 A、B 和总数。虚线与实线取不同的共同增长率 $g$，选择差 $\sigma$ 相同。B 的两条频率曲线重合，空心点给共同的解析解。

两种类型的数量分别演化为

$$
\dot A=(g+\sigma)A,\qquad \dot B=gB,\qquad \dot N=gN+\sigma A.
$$

对频率应用商法则，

$$
\dot p=\frac{\dot A-p\dot N}{N}
=\frac{(g+\sigma)A-p(gN+\sigma A)}{N}
=\sigma p(1-p).
$$

两种类型共享增长因子 $e^{gt}$，所以 $g$ 不进入频率方程。$p\ll1$ 时，$\dot p\simeq\sigma p$。$p$ 接近 1 时，选择项随剩余的 $1-p$ 趋零。

### 1.2 短程迁移的扩散极限 {#migration-diffusion}

![相邻小格上的左右跳迁和离散密度剖面](figures/teaching_fisher_migration.svg)

*机制图 2 · 离散通量的曲率项* A 从中央小格出发，朝每个方向各以 $m\Delta t$ 的概率走一个格距 $a$。B 中橙虚线连着两个邻格的密度；它在中央格的位置比中央格自身的密度高，意味着中央格从邻居净得到细胞。若三点恰在同一条直线上，两侧的净效果会抵消。

将一维空间划成间距为 $a$ 的格点。假定一次迁移只到左右邻格，向每一侧迁移的速率都是 $m$。若 $A_i$ 是第 $i$ 格有利类型的数量，除以格长便得到密度，那么来自两侧的流入是 $m(A_{i-1}+A_{i+1})$，流出是 $2mA_i$。当密度在距离 $a$ 上变化平缓时，把邻格密度在当前位置展开，

$$
A(x\pm a)=A(x)\pm a\,\partial_x A+\tfrac12 a^2\partial_x^2A+O(a^3).
$$

两侧汇总后，一阶项抵消，最低阶的输运项就是

$$
m(A_{i-1}+A_{i+1}-2A_i)\simeq ma^2\,\partial_x^2A.
$$

因此 $D_c=ma^2$。从个体轨迹看，同一个 $D_c$ 也来自位移方差。短时间 $\Delta t$ 内，往两边各有 $m\Delta t$ 的概率跳一个格，平均位移是零，方差约为 $2ma^2\Delta t=2D_c\Delta t$。这种扩散近似要求典型迁移步长远小于前沿宽度。Fisher 在开篇就指出了这条尺度要求。[Fisher（1937），§ I](https://www.math.wm.edu/~shij/math490-2006/Fisher.pdf)

把选择与迁移放回同一个模型，两种类型采用相同的 $D_c$。有利类型满足 $A_t=D_c A_{xx}+(g+\sigma)A$，总密度满足 $N_t=D_c N_{xx}+gN+\sigma A$。再次对 $p=A/N$ 求导，并用 $A=pN$ 展开空间导数，

$$
\begin{aligned}
\partial_t p
&=\frac{D_c}{N}(A_{xx}-pN_{xx})+\sigma p(1-p)\\
&=D_c\,\partial_x^2p+2D_c(\partial_x\ln N)(\partial_x p)+\sigma p(1-p).
\end{aligned}
$$

若总密度在空间上均匀，密度梯度项为零，得到 $p_t=D_c p_{xx}+\sigma p(1-p)$。总密度不均匀时，各点迁出的细胞数不同，频率方程须保留密度梯度项。[Fisher（1937），§ I](https://www.math.wm.edu/~shij/math490-2006/Fisher.pdf)

## 2. KPP 初值问题 {#kpp-1937}

Kolmogorov、Petrovsky 和 Piskunov（1937）研究一侧饱和、另一侧为零的阶跃初值，计算阈值位置的渐近速度。[KPP（1937），译本 Fig. 1 与 §§ 2–3](https://irimas.math.cnrs.fr/wp-content/uploads/2025/01/KPP.pdf#page=2)

### 2.1 细胞密度的反应扩散方程 {#density-model}

![对照局部接种之后单独扩散与扩散加增长的密度剖面](figures/teaching_fisher.svg)

*接种对照。* A 是局部接种。B 用同一初态演化相同时间，灰虚线只保留扩散，绿线保留扩散与增殖。曲线由无量纲模型算出，$u=n/K$，$\ell=\sqrt{D_c/g_0}$。

在频率模型中，$p=0$ 表示区域内只有原有基因型。在密度模型中，$n=0$ 表示区域内没有细胞。接种对照图 B 比较了同一初态下的纯扩散与扩散加增殖。前者降低密度峰值，后者允许低密度区域继续增殖。对任意一段空间应用细胞数守恒，取区间长度趋零的极限，得到

$$
\partial_t n=-\partial_x J+G(n),\qquad J=-D_c\,\partial_x n.
$$

$G(n)$ 是单位空间内的净增长量。若孤立细胞的净增长率为 $g_0$，最简单的拥挤近似是让每个细胞的净增长率随总密度线性下降，即 $G(n)/n=g_0-\beta n$，其中 $\beta\gt 0$。令 $K=g_0/\beta$，则 $n=K$ 时净增长为零。用 $u=n/K$ 除去密度单位，得到

$$
\boxed{\partial_t u=D_c\,\partial_x^2u+g_0\,u(1-u).}
$$

| 数学项 | 物理含义 | 适用前提 |
| --- | --- | --- |
| $\partial_t n$ | 每单位空间的密度改变量 | 可用连续密度场描述 |
| $D_c\partial_x^2n$ | 因邻域通量不平衡带来的密度变化 | 短程、近似无方向偏好的输运 |
| $g_0 n$ | 稀薄区的净增殖 | 在给定外部条件下可定义低密度净增长率 |
| $-g_0n^2/K$ | 拥挤造成的增殖减量 | 单细胞净增长率随密度近似线性下降 |

$D_c$ 的单位是长度平方除以时间，$g_0$ 的单位是时间的倒数，所以四项的单位均为密度除以时间。$n\ll K$ 时，增长近似指数型。$n\to K$ 时，局部净增殖趋零，而密度梯度仍可维持通量。

频率方程的 $\sigma$ 是两种类型的净增长率之差。这里的 $g_0$ 是单一类型在低密度下的净增长率。两式的饱和分别来自频率上限和拥挤限制。

模型使用有效细胞扩散，省略定向流动、接触推挤和分裂涨落。营养的作用计入给定的局部增长率。

### 2.2 特征长度和时间 {#scales}

低密度时，细胞数完成一次指数增长的时间尺度是 $1/g_0$。在这段时间里，扩散对应的距离量级是 $\sqrt{D_c/g_0}$。令

$$
\ell=\sqrt{D_c/g_0},\qquad \widetilde x=x/\ell,\qquad \tau=g_0t.
$$

由 $\partial_t=g_0\partial_\tau$ 和 $D_c\partial_x^2=g_0\partial_{\widetilde x}^2$，得到无量纲方程

$$
\partial_\tau u=\partial_{\widetilde x}^2u+u(1-u).
$$

若无量纲速度为 $\widehat c$，则有量纲速度为 $c=g_0\ell\,\widehat c=\sqrt{D_cg_0}\,\widehat c$。量纲分析给出 $\sqrt{D_cg_0}$。

## 3. 行波解 {#pulled-front}

### 3.1 共移动坐标中的行波方程 {#travelling-wave}

![同一密度波的三个时刻以及移动坐标中放大的低密度尾部](figures/teaching_fisher_tail.svg)

*机制图 3 · 共移动坐标与波尾* A 的点是每一条剖面的半密度位置。B 把这些点平移到同一个原点，并用对数纵轴看低密度区域。理想匀速极限里 $X_{1/2}(t)=ct+\mathrm{constant}$，图中的横坐标就与 $\xi=x-ct$ 只差一个固定原点。虚线是指数参考，数值曲线保留有限时间的波形差。

设向右传播的行波为 $u(x,t)=U(\xi)$，其中 $\xi=x-ct$，$c\gt0$。链式法则给出 $\partial_t u=-cU'$ 和 $\partial_x^2 u=U''$，于是

$$
D_c U''+cU'+g_0U(1-U)=0,\qquad U(-\infty)=1,\qquad U(+\infty)=0.
$$

两个边界条件分别对应前沿后方的饱和密度和前沿远端的零密度。单调下降的 $U(\xi)$ 对应固定位置上随时间上升的密度。

### 3.2 线性波尾与最小波速 {#leading-edge}

在波的前端，$U\ll1$，二次项 $g_0U^2$ 比线性增长项 $g_0U$ 小一个因子 $U$。对线性方程试一个衰减模式 $U\propto e^{-\lambda \xi}$，其中 $\lambda\gt 0$。微分一次乘 $-\lambda$，微分两次乘 $\lambda^2$，于是

$$
D_c\lambda^2-c\lambda+g_0=0,\qquad
\lambda_\pm=\frac{c\pm\sqrt{c^2-4D_cg_0}}{2D_c}.
$$

当 $c\lt 2\sqrt{D_cg_0}$ 时，两个根有虚部。实解的尾部带有正弦和余弦因子，逼近 $U=0$ 时会反复变号。行波的密度必须始终非负，因此可行的 $c$ 至少是 $2\sqrt{D_cg_0}$。

换个角度，把同一个二次式解成 $c$ 关于衰减率的函数，

$$
c(\lambda)=D_c\lambda+\frac{g_0}{\lambda},\qquad
c'(\lambda)=D_c-\frac{g_0}{\lambda^2}.
$$

小 $\lambda$ 对应衰减较慢的波尾，$g_0/\lambda$ 是局部增长引起的等密度线速度。大 $\lambda$ 对应更陡的密度剖面，扩散贡献 $D_c\lambda$ 较大。取 $c'(\lambda)=0$ 得到

$$
\lambda_*=\sqrt{g_0/D_c}=\ell^{-1},\qquad c_*=2\sqrt{D_cg_0}.
$$

临界速度处两根合并。线性尾部的通解是 $(C_1+C_2\xi)e^{-\lambda_*\xi}$，所以 $\lambda_*$ 描述的是指数衰减率。带上线性因子以后，半对数图上的斜率也要足够远才接近 $-\lambda_*$。[KPP（1937），§ 2](https://irimas.math.cnrs.fr/wp-content/uploads/2025/01/KPP.pdf) · [van Saarloos（2003），§ 2.7](https://www.damtp.cam.ac.uk/user/gold/pdfs/teaching/vansaarloos.pdf)

波尾线性化只给出速度下界。对 Logistic 反应，存在性还须验证每个 $c\ge c_*$ 都能将两个边界状态连成完整行波。[相平面证明](fisher_kpp_advanced.md#phase-plane)

## 4. 局部接种的速度选择 {#speed-selection}

![候选速度曲线的最低点、浅初始尾、陡初始尾及局部接种的对照](figures/teaching_fisher_speed.svg)

*机制图 4 · 候选波速与初态衰减率* A 橙点是候选速度的最低点，蓝点对应 B 中的浅初始尾。B 在半对数轴上把尾部深浅分开。局部接种或比临界指数更陡的初始尾选出橙点，浅尾可选中蓝色分支上更快的速度。A 的灰虚线是同一速度的较大形式根。对于 $c\gt c_*$ 的经典 Logistic 行波，实际远场由较小根支配。

最小速度需要两个条件。反应项为单稳态，满足 $F(0)=F(1)=0$、$0\lt F(u)\le F'(0)u$（$0\lt u\lt1$），并且 $F'(0)=g_0\gt0$。初态 $0\le u_0\le1$ 在一段有限区间内有实际接种，且向右具有紧支撑或足够陡峭的尾部，使 $u_0(x)\le A e^{-\lambda_*x}$。这个条件也允许左侧已饱和的阶跃初态。常数解 $u=0$ 和 $u=1$ 把演化中的密度夹在这个范围内。用一个固定阈值 $0\lt \theta\lt 1$ 追踪前沿，记 $X_\theta(t)$ 为最右边满足 $u(x,t)\ge\theta$ 的位置。若是阶跃初态，$X_\theta$ 就是从左往右穿过这一密度的位置。若从有限范围接种，这个定义锁定的是向右传播的一侧。

这里的紧支撑是指接种区外的初始密度为零。扩散一开始就在前方产生很小的正密度，所以追踪的是固定密度阈值的位置。右侧满足指数界的阶跃初态可以用同一阈值定义。该初值定理允许初态不同，但都必须在推进方向上有足够稀的远场。

在这些条件下，$X_\theta(t)/t\to c_*$。办法是先构造一条任何阈值都跑不过的上界，再对每个 $c\lt c_*$ 构造一个可维持的低密度前沿，并验证它能在经过的位置长到 $\theta$。

### 4.1 线性增长与热核 {#heat-kernel}

先只看低密度方程 $v_t=D_c v_{xx}+g_0v$。令 $v=e^{g_0t}h$，可消去增长项，得到普通热方程 $h_t=D_c h_{xx}$。因此单位质量的点源在时间 $t$ 后留下

$$
v(x,t)=\frac{1}{\sqrt{4\pi D_ct}}
\exp\!\left(g_0t-\frac{x^2}{4D_ct}\right).
$$

在 $x=ct$ 处，指数因子为

$$
\exp\!\left[\left(g_0-\frac{c^2}{4D_c}\right)t\right].
$$

若 $c\gt c_*$，远处密度随时间衰减。若 $0\lt c\lt c_*$，线性解随时间增长。两项平衡时 $g_0=c^2/(4D_c)$，给出 $c_*=2\sqrt{D_cg_0}$。此时热核仍有 $t^{-1/2}$ 的前因子，平衡条件确定的是阈值位置的领先阶速度。纯扩散的宽度按 $\sqrt{D_ct}$ 增长，局部增殖使固定密度的位置推进到 $O(t)$。[van Saarloos（2003），§§ 2.1–2.3](https://www.damtp.cam.ac.uk/user/gold/pdfs/teaching/vansaarloos.pdf)

### 4.2 速度上下界的物理依据 {#fisher-selection-picture}

KPP 条件使线性增长解成为上界。对满足陡尾条件的初态，任何固定密度阈值的渐近速度至多为 $c_*$。下界需用到非线性方程：对任意 $0\lt c\lt c_*$，可构造一个随 $x=ct$ 移动的有限宽低密度分布。窗口足够宽时，内部增长超过扩散损失。窗口经过后留下的正密度继续增长，达到所选阈值。[完整的比较证明](fisher_kpp_advanced.md#fisher-appendix)

图 4B 的浅尾允许在初始接种区外直接发生增长，可以选出更快的波。图 3 的数值剖面仍留有有限时间的形状差异。[有限时间修正](fisher_kpp_advanced.md#front-transient) · [初始浅尾的速度选择](fisher_kpp_advanced.md#shallow-initial-tail)

## 5. 拉动波与推动波 {#pulled-and-pushed}

在同一实验里独立估计稀薄群体的 $g_0$ 与细胞的 $D_c$，再跟踪固定密度的位置，就能检验波速 $2\sqrt{D_cg_0}$。由稀薄波尾决定速度的波称为**拉动波**。若中等密度下的合作生长使波体加速，实测速度就可能超过低密度线性基准，形成**推动波**。Gandhi 等用酵母孔列检验了这一判据。对于以细胞推挤为主的致密菌落，应从[生长源与力平衡](04_bulk_growth.md#giometto-pressure)确定材料速度。[孔列的离散推导](fisher_kpp_assay.md#fisher-wave-assay) · [推动波的实测速率与波尾](fisher_kpp_assay.md#fisher-pushed-data)

若要预测前沿经过后留下的后代分布，需要加入[前沿的有限抽样](02_frontier.md#fluorescent-sectors)。
