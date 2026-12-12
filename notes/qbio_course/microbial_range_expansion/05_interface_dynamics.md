# Front Morphology and Competition
## 粗糙界面、KPZ–Fisher 耦合与 Cole–Hopf 变换

**坐标**　$h(s,t)$ 为俯视平面内的径向推进量，$s$ 沿平均前沿。垂直剖面以 $z$ 为坐标，膜厚记为 $H_{\mathrm{bio}}$。

![俯视与剖面中的径向、切向和深度坐标](figures/teaching_coordinates.svg)

若局部轮廓带有斜率，即使法向速度处处相同，随前沿前移的细胞也会产生不同的切向位移。描述这一过程需要同时跟踪前沿高度 $h$、局部斜率 $h_s$ 和菌株比例 $f$。

![斜面散开时的局部法向、横向速度与组成形态反馈](figures/teaching_shape.svg)

*机制图 · 法向速度的切向分量与组成反馈* A 蓝箭头给局部法向及速度 $v_n$，棕箭头是沿 $s$ 的投影 $u_s$。正斜坡上，向外法线偏向较小的 $s$。橙色是富含变异株的一段边缘。B 表示组成经 $\alpha f$ 改变轮廓，轮廓斜率又通过横向速度 $-v_0h_s$ 改变组成分布。

## 粗糙前沿与谱系游走 {#rough-front}

### 随机前沿的 KPZ 方程 {#roughness-clue}

Hallatschek 等（2007）测得大肠杆菌扇区边界的横向位移方差随扩张距离以高于 1 的幂次增长，并提出了局部法向运动的解释。描述随机生长轮廓的一种方法是 Kardar、Parisi 和 Zhang（1986）的连续模型。在减去平均推进的参考系里，

$$
\partial_t h=D_h h_{ss}+\frac{\lambda_h}{2}(h_s)^2+\eta_h(s,t).
$$

$D_hh_{ss}$ 描述曲率平滑，$\lambda_h h_s^2/2$ 来自法向推进的小斜率投影，$\eta_h$ 表示局部生长涨落。此处 $h$ 是单值轮廓，方程不显式解析应力、内部生长或菌株组成。[Kardar、Parisi 与 Zhang（1986）](https://doi.org/10.1103/PhysRevLett.56.889) · [Hallatschek 等（2007），图 2–3](https://doi.org/10.1073/pnas.0710150104) · [Eraso 与 Kardar（2026），§§ 1–2](https://arxiv.org/abs/2604.01187)

![粗糙边缘的局部法线偏离平均生长方向并使谱系边界横移](figures/hallatschek_2007_fig03.jpg)

*论文图 1. Hallatschek 等画出的粗糙度机制。* 黑线是前沿，局部法线与平均方向的夹角给域边界一个横向位移分量。原图未修改。Copyright 2007 National Academy of Sciences。[Hallatschek、Hersen、Ramanathan 与 Nelson，PNAS 104(50), 19926–19930（2007），Fig. 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC2148399/figure/F3/)

原图的横向长度 $\lambda$ 在此记为 $L_\parallel$。高度起伏 $\Delta h\sim L_\parallel^\chi$ 给出典型斜率 $\Delta h/L_\parallel$。斜率若持续多个时间步，切向速度也会持续指向同一侧。这是对边界游走时间相关性的一种几何解释。[Hallatschek 等（2007），原文 Fig. 2–3](https://pmc.ncbi.nlm.nih.gov/articles/PMC2148399/)

### 前沿形态与组成的耦合 {#coupled-height-frequency}

Swartz、Lee、Kardar 和 Korolev（2023）采用富营养固体表面上的平面薄前沿近似，可省略显式的营养输运。原文的横坐标 $x$ 在这里记为 $s$，沿平均边缘，$h(s,t)$ 是俯视平面内的向外推进量。变异株频率记 $f(s,t)$。两种细胞纯培养时的法向速度分别取 $v_0$ 和 $v_0+\alpha$。

### 法向推进与横向平流 {#normal-projection}

在俯视平面 $(s,r)$ 中将轮廓写成 $r=h(s,t)$。这里 $s$ 是沿参考前沿的投影坐标。轮廓切向量为 $(1,h_s)$，向外单位法线为 $\mathbf n=(-h_s,1)/\sqrt{1+h_s^2}$。对于以速度 $v_n\mathbf n$ 移动的轮廓点，沿 $s$ 的投影速度是 $u_s=-v_n h_s/\sqrt{1+h_s^2}$，径向分量为 $\dot r=v_n/\sqrt{1+h_s^2}$。用链式法则对 $r=h(s(t),t)$ 求导，

$$
\dot r=h_t+h_su_s,\qquad
h_t=\dot r-h_su_s=v_n\sqrt{1+h_s^2}.
$$

$h_t$ 在固定 $s$ 处测量。令 $\mathcal K=\nabla\cdot\mathbf n=-h_{ss}/(1+h_s^2)^{3/2}$ 为有符号曲率，凸出的前沿处 $\mathcal K\gt0$。最简单的曲率平滑取 $v_n=v_0+\alpha f-D_h\mathcal K$，使凸起法向速度减小。令 $|h_s|\ll1$，保留 $h_s^2$、线性曲率和一阶速度差，舍去 $\alpha f h_s^2$ 等混合高阶项。由此得到 $h_t\simeq v_0+\alpha f+v_0h_s^2/2+D_hh_{ss}$。在横向输运中，最低阶为 $u_s\simeq-v_0h_s$。

#### 纯几何输运的极限 {#passive-front-advection}

先忽略局部选择和沿前沿混合。在 Swartz 模型的运动学假设下，标记随局部法向运动，沿轨迹的比例 $f(s(t),t)$ 保持不变。展开物质导数，并取切向速度的最低阶，

$$
0=\frac{\mathrm d}{\mathrm dt}f(s(t),t)=\partial_t f+u_s\partial_s f,
\qquad
\partial_t f\simeq v_0 h_s f_s .
$$

例如，图 A 中的正斜率让标记沿 $s$ 向左移。在一段近似恒定斜率 $q=h_s\gt0$ 的前沿上，初始比例 $f_{\rm init}(s)$ 的解是 $f_{\rm init}(s+v_0 qt)$。初始在 $s=s_0$ 的颜色过渡会到达 $s_0-v_0qt$。如果翻转坡度，位移反号。这个算例中的比例改变来自已有剖面的平移，在 $f_s=0$ 的区域不会产生新的组成差异。

#### 加入扩散与竞争 {#coupled-front-dynamics}

加入沿真实弧长 $\ell$ 的有效混合，以及局部增长率差 $\sigma(f)$ 后，物质导数满足

$$
\partial_t f+u_s\partial_s f
=D_s\partial_\ell^2 f+\sigma(f)f(1-f),
\qquad
\partial_\ell=(1+h_s^2)^{-1/2}\partial_s .
$$

对扩散项保留最低阶 $\partial_\ell^2 f\simeq f_{ss}$，将平流移到右侧，得到这组 KPZ–Fisher 耦合方程

$$
\begin{aligned}
\partial_t h&=v_0+\frac{v_0}{2}h_s^2+D_h h_{ss}+\alpha f,\\
\partial_t f&=D_s f_{ss}+\sigma(f)f(1-f)+v_0 h_s f_s.
\end{aligned}
$$

当 $h_s\gt0$，横向速度 $u_s$ 为负。频率方程右端的形态项来自 $-u_s f_s$，因此系数为正。若 $h_s=0$，该处的几何横移为零。平直初始前沿在 $\alpha=0$ 时保持平直，组成方程退化为一维反应扩散。这组确定性方程适用于可用单值函数表示的薄前沿和小斜率，显式材料应力及粗糙化噪声需要额外建模。[Swartz 等（2023），式 1–2](https://doi.org/10.1103/PhysRevE.108.L032301)

| 数学项 | 实际过程 | 适用前提 |
| --- | --- | --- |
| $D_hh_{ss}$ | 短尺度曲率趋于平滑 | 局部薄前沿可由单值轮廓表示 |
| $v_0 h_s^2/2$、$v_0 h_s f_s$ | 同一次法向推进分别改变推进高度及组成 | 对 $h_s$ 做小斜率展开 |
| $\alpha f$、$\sigma(f)f(1-f)$ | 组成改变外向速度，局部繁殖改变组成 | 纯株速度与局部选择差可分别估计 |

$\alpha$ 是纯培养的推进速度差，$\sigma(0)$ 是变异株稀少时的局部净增长率差。若 $\alpha\lt0$ 且 $\sigma(0)\gt0$，变异株单独扩张较慢，却有局部入侵优势。

### 平直前沿的切向入侵速度 {#flat-invasion-speed}

设变异株从左向右侵入祖先，取 $f\sim e^{-k(s-ut)}$。如果波是拉动的，且有效波尾处的轮廓近似平坦，保留比例方程的一阶项给出

$$
u(k)=D_s k+\frac{\sigma(0)}{k},\qquad
u_F=2\sqrt{D_s\sigma(0)}.
$$

这是 Fisher 波速在切向上的对应式。若有效波尾处的斜率近似恒定为 $q$，平流使向右的入侵速度增加 $-v_0q$。斜率与组成共同变化时，需同时求解 $h$ 和 $f$。

**Swartz 等，Fig. 1。** A 给出五个时刻的变异株比例，$f=1/2$ 标记组成边界。B 以同色曲线给出相应时刻的推进高度。C 将 $f$ 叠加到各时刻的轮廓 $h$，颜色过渡处是组成边界与轮廓的交点。C 中前沿的凸起持续长高，沿 $s$ 平移 $ut$ 只能对齐组成边界。[Swartz 等（2023），原文 Fig. 1](https://www.mit.edu/~kardar/research/seminars/RangeX/papers/Swartz.pdf#page=2)

![局部竞争占优时的 V 形凹口、复合凸起与圆弧状凸起](figures/teaching_shape_regimes.svg)

*机制图 · 比较 Fig. 2 的三个形态。* 蓝色为祖先，橙色为能从稀少时入侵的变异株，点标当前颜色边界。左图的变异株可以局部入侵，较低的纯株法向速度使该段前沿形成凹口。中图的变异株向外更快，中央的弧形顶与两侧的近直斜坡拼在一起，组成边界仍走 Fisher 速度 $u_F=2\sqrt{D_s\sigma(0)}$。右图的弧形延伸到颜色边界，边界的横向速度由两种轮廓的交点决定。这组三种形态是对拉动波区间的示意，Fig. 2 上部给出模型的数值速度，上部弯虚线只画小 $\alpha$ 近似。[Swartz 等（2023），原文 Fig. 2](https://www.mit.edu/~kardar/research/seminars/RangeX/papers/Swartz.pdf#page=3)

**弧形凸起的传播速度。** Swartz 式 3 脚注将变异株的弧形近似成 $h=(v_0+\alpha)t-s^2/[2(v_0+\alpha)t]$。令它与祖先的平直轮廓 $h=v_0t$ 相交，得到

$$
u_{\rm geom}=\frac{|s|}{t}=\sqrt{2\alpha(v_0+\alpha)}
\simeq \sqrt{2\alpha v_0}\qquad (\alpha\ll v_0).
$$

若使用完整圆弧，[等时几何](02_frontier.md#equal-time-optics)给出 $\sqrt{(v_0+\alpha)^2-v_0^2}$。抛物线近似与圆弧结果都以 $\sqrt{2\alpha v_0}$ 为首阶。

#### 斜坡什么时候能跟上组成边界 {#pulled-front-regimes}

观察右侧的组成边界，令其沿 $s$ 方向以 $u$ 前进。假设边界后方被变异株占据，且近边界有一个恒定斜率 $q$ 的斜面。用随边界的变量 $\xi=s-ut$ 写高度 $h=v_0t+\mathcal H(\xi)$。在斜面上 $f\simeq1$、$\mathcal H'=q$、$\mathcal H''=0$。代入高度方程，

$$
-uq=\alpha+\frac{v_0}{2}q^2,\qquad
q=\frac{-u+\sqrt{u^2-2v_0\alpha}}{v_0}.
$$

取在 $\alpha=0$ 时连续回到平面的根。若组成波尾仍位于近乎平直的祖先前沿，拉动波选择 $u=u_F$。对于 $\alpha\lt0$，右侧边缘的 $q\gt0$，左右对称形成凹口。若 $0\lt\alpha\lt u_F^2/(2v_0)$，右侧 $q\lt0$，中央弧顶与两侧近直斜面形成复合凸起。超过 $\alpha_c=u_F^2/(2v_0)$ 时，给定 $u_F$ 的斜面解不再有实根。圆弧与祖先平面相交的位置可传播得更快，这时弧形延伸到组成边界，速度由几何关系确定。这个推导适用于图中拉动波的近似，图 2 的数值结果用各时刻的组成剖面单独测 $u$，并用高度场辨认相应形态。[Swartz 等（2023），式 3、脚注 1、Fig. 2–3](https://www.mit.edu/~kardar/research/seminars/RangeX/papers/Swartz.pdf#page=3)

### 推动波与双稳态竞争 {#pushed-interface}

Swartz 的另一组模型取 $\sigma(f)=\sigma_1(f-f_0)$。先看 $\alpha=0$ 的平坦情形，以 $F(s-u_0t)$ 表示从 1 落到 0 的剖面。若试 $F'=-kF(1-F)$，代进 $D_s F''+u_0F'+\sigma_1 F(1-F)(F-f_0)=0$，可用 $F''=k^2F(1-F)(1-2F)$。在 $0\lt F\lt1$ 的波体中除以 $F(1-F)$ 后得到

$$
(D_s k^2-u_0k-\sigma_1 f_0)+(\sigma_1-2D_s k^2)F=0.
$$

常数项和一次项分别为零，于是

$$
k=\sqrt{\frac{\sigma_1}{2D_s}},\qquad
u_0=\sqrt{\frac{D_s\sigma_1}{2}}\,(1-2f_0).
$$

论文中 $-1/2\lt f_0\lt0$ 的平前沿属于推动区，变异株在稀少时能够增长，波体使传播速度高于线性值。$0\lt f_0\lt1/2$ 时两种纯态均稳定，变异株需达到有限频率才会增长。此时斜坡与组成过渡带的相对位置决定平流对波速的修正。在论文的双稳态数值例子中，足够负的 $\alpha$ 可以使 $u$ 变号。[Swartz 等（2023），式 4–5、Fig. 3](https://www.mit.edu/~kardar/research/seminars/RangeX/papers/Swartz.pdf#page=4)

### Cole–Hopf 变换与耦合方程的可解情形 {#eraso-cole-hopf}

Eraso 和 Kardar 从两个线性增长场出发，取共同扩散率 $\nu$，令 $g_A-g_B=\sigma_0$。在随祖先基线推进的参考系内，可将共同背景的高度增长减去，

$$
\partial_t N_i=\nu N_{i,ss}+g_iN_i,\qquad
N=N_A+N_B,\qquad f=N_A/N,\qquad h=\frac{2\nu}{\lambda_h}\ln(N/N_\star).
$$

$N_\star$ 是常数参考量。把两个线性方程相加，得到 $N_t=\nu N_{ss}+(g_B+\sigma_0 f)N$。令 $Q=\ln(N/N_\star)$。对数的时间导数为 $Q_t=N_t/N$，而 $N_{ss}/N=Q_{ss}+Q_s^2$。把 $g_Bt$ 从 $Q$ 中减去就相当于减掉祖先的匀速高度。乘以 $2\nu/\lambda_h$ 后，$Q_s^2$ 的系数变成 $\lambda_h/2$。

比例方程需要消去共同背景增长。用 $f_t=((N_A)_t-fN_t)/N$，并把 $N_A=fN$ 代入扩散项，

$$
\frac{(fN)_{ss}-fN_{ss}}{N}
=f_{ss}+2Q_s f_s,\qquad
\frac{g_A N_A-f(g_A N_A+g_B N_B)}{N}
=\sigma_0 f(1-f).
$$

由 $Q_s=(\lambda_h/2\nu)h_s$，交叉扩散项变成 $\lambda_h h_s f_s$。将两条变换后的方程写在一起，

$$
\begin{aligned}
h_t&=\nu h_{ss}+\frac{\lambda_h}{2}h_s^2+\frac{2\nu\sigma_0}{\lambda_h}f,\\
f_t&=\nu f_{ss}+\lambda_h h_s f_s+\sigma_0 f(1-f).
\end{aligned}
$$

对数变换将[频率方程的密度梯度项](03_ecology.md#ecological-wave-splitting)写成形态平流。可解情形要求 $D_h=D_s=\nu$、$\alpha=2\nu\sigma_0/\lambda_h$，并省略两类噪声。取各向同性参数 $\lambda_h=v_0$ 后，$2\sqrt{\nu\sigma_0}=\sqrt{2\alpha v_0}$，即线性入侵速度与首阶几何速度相等。[Eraso 与 Kardar（2026），§ 3，式 15–28](https://arxiv.org/html/2604.01187v3#S3)

这个变换也给出一个初值算例。取去掉背景增长后的 $N_B(s,0)=1$、$N_A(s,0)=M\delta(s)$。第一个场保持为 1，第二个场则是带指数增长的热核

$$
N_A(s,t)=\frac{M}{\sqrt{4\pi\nu t}}
\exp\!\left(\sigma_0t-\frac{s^2}{4\nu t}\right).
$$

用 $f=1/2$ 标记右侧组成前沿，条件是 $N_A=N_B=1$。当种子已增长到足以形成这个阈值时，对热核取对数得到

$$
\sigma_0t-\frac{s_{1/2}^2}{4\nu t}
=\frac12\ln\!\left(\frac{4\pi\nu t}{M^2}\right).
$$

右边是 $O(\ln t)$，所以领先阶传播速度为 $2\sqrt{\nu\sigma_0}$。在这个解附近令 $s_{1/2}=2\sqrt{\nu\sigma_0}\,t+\delta s$，左端领先的修正为 $-\sqrt{\sigma_0/\nu}\,\delta s$。因而 $\delta s\simeq-\tfrac12\sqrt{\nu/\sigma_0}\ln(4\pi\nu t/M^2)$。这个系数来自线性热核的振幅，适用于此处可解的耦合模型。[Fisher–KPP 附录](fisher_kpp_advanced.md#front-transient)中的标量行波还受波尾与饱和区匹配的约束。[Eraso 与 Kardar（2026），§ 3.2](https://arxiv.org/html/2604.01187v3#S3.SS2)

原论文 Fig. 6 从预先起伏的轮廓出发。局部增长率较低的深色区域仍能部分留在前沿，因为它最初占据一个高度峰。在 Cole–Hopf 变量中，各峰线性扩散，$h$ 为总场的对数。少数峰主导总场时，$h$ 近似为多条抛物线的上包络。峰的相对贡献随时间变化，交点随之移动，部分区域会缩窄并退出前沿。[Eraso 与 Kardar（2026），原文 Fig. 6 及式 31–34](https://arxiv.org/html/2604.01187v3#S3.F6)

### 材料位移与几何横移的实验判据 {#两种横移怎样在实验里分开}

在平直前沿 $h_s\simeq0$，几何横移趋于零。若细胞位移仍随远处生长变化，可检验材料输运。在供给和堆积密度相近的两处，若轮廓斜率反号，几何项也应反号。[Giometto 等（2018）](https://doi.org/10.1073/pnas.1809587115) · [Swartz 等（2023）](https://doi.org/10.1103/PhysRevE.108.L032301)

## 位移、形态与组成的联合测量 {#linking-observables}

用轮廓序列估计 $h_s$ 和法向推进速度，用单细胞轨迹估计材料位移，并记录组成边界的位置。要检验远处生长能否引起位移，还须同步测量分裂的位置和时间。[联合测量的研究问题](06_epilogue.md#research-position)
