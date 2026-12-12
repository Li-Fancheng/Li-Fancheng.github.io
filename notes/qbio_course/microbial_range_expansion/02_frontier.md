# Genetic Drift and Sector Formation
## 2007–2012 · 有效前沿种群、边界游走与等时几何

**坐标**　$s$ 是沿前沿测量的弧长，$R$ 和 $\theta$ 定位圆形菌落中的历史边界。粗糙度分析沿用论文的窗口长度 $x$。

![俯视与剖面中的径向、切向和深度坐标](figures/teaching_coordinates.svg)

## 中性标记的空间分离 {#fluorescent-sectors}

Fisher 的确定性频率方程在两个中性类型迁移相同、初始比例处处为 $p=1/2$ 时给出恒定的均匀解。Hallatschek 等观察到，初始混合的大肠杆菌菌落在扩张中形成了大尺度的单色扇区。[Fisher–KPP 的均匀解](01_fisher_kpp.md#migration-diffusion) · [Hallatschek 等（2007）](https://doi.org/10.1073/pnas.0710150104)

### 荧光扇区与活跃生长层 {#founder-colours}

实验用青色和黄色荧光蛋白标记两种近中性类型。扩张过程中，部分色区在菌落内部终止，部分延伸到外缘。大扇区可以由有限抽样产生。研究者用边缘细胞的倍增时间与扩张速度估算，径向活跃生长层约为 $30\,\mu\mathrm m$。[Hallatschek 等（2007），图 1、补充图 7](https://doi.org/10.1073/pnas.0710150104)

![从 0 到 84 小时的荧光菌落和早期色斑淘汰的局部放大](figures/hallatschek_2007_fig01.jpg)

*Hallatschek 等（2007），Fig. 1。* 上方 A 是同一菌落的时间序列，最后一帧合并了两种荧光。B、C 放大接种区附近与另一组初始配比的边缘。原图未修改。Copyright 2007 National Academy of Sciences。[Hallatschek、Hersen、Ramanathan 与 Nelson，PNAS 104(50), 19926–19930（2007），Fig. 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC2148399/figure/F1/)

图 1A 的中间时刻主要显示 YFP 信号，末帧将 YFP 和 CFP 分别以绿、红表示。黑线是较早时刻的菌落轮廓。图 1C 的初始比例偏离一半，初始占比较小的类型仍形成了抵达边缘的扇区。两个荧光通道只能区分标记类型，同色细胞可以来自不同创始者。[Hallatschek 等（2007），原文 Fig. 1 A–C](https://pmc.ncbi.nlm.nih.gov/articles/PMC2148399/figure/F1/)

充分混合时，有效抽样群体可以接近整个种群。扩张时，下一段边缘主要由薄的活跃生长层产生，所以有效前沿种群可以很小。只保留这个前沿带，可用于描述谱系传播。计算内部营养消耗或分层仍需解析菌落内部。

### 从二维扇区到一维随机界面 {#front-as-history}

每条扇区界面与当时的活跃前沿相交于一个端点。半径单调增加时，可以用一系列历史轮廓把二维图案转换成端点的时间轨迹。若两个端点相遇，夹在中间的类型便失去这一段活跃前沿。[Hallatschek 等（2007），图 2–3](https://arxiv.org/pdf/0812.2345)

![圆形菌落的三个时刻、相同的扇区端点及展开的弧长](figures/teaching_frontier.svg)

*二维扇区在一维前沿上的投影。* A 用点标出三条历史轮廓上的两个端点。B 把相同的点移到展开后的前沿，用 $s=R(t)\theta$ 描位置。相同角窗在晚期占更长的弧，因此即使角宽相同，切向宽度也会增大。

![两条界面游走、相遇与相遇前后的三次边缘快照](figures/teaching_frontier_walk.svg)

*随机边界的相遇与湮灭。* A 橙色带是同一谱系仍占住的空间，左右两条轨迹随抽样涨落而游走。B 在开始、接近和接触后取三次快照。相遇以后，橙色后代仍可留在菌落内部，新的前沿只剩背景色。这是平直边缘上的示意轨迹。

#### 离散更新与连续随机方程 {#stepping-stone-limit}

设前沿格点间距为 $a$，第 $i$ 个局部群体有 $N$ 个细胞，A 型的频率为 $f_i^k$。采用离散世代的 Wright–Fisher 更新，每个后代以概率 $1-m$ 从本格选父代，以概率 $m/2$ 从左右各一格选父代。一次更新的 A 型概率和更新后数量满足

$$
q_i=(1-m)f_i^k+\frac m2(f_{i-1}^k+f_{i+1}^k),
\qquad N f_i^{k+1}\mid\mathbf f^k\sim\operatorname{Binomial}(N,q_i).
$$

记 $\Delta f_i=f_i^{k+1}-f_i^k$。给定当前频率场，各格独立抽样，所以增量的条件均值与协方差为

$$
\begin{aligned}
\operatorname E[\Delta f_i\mid\mathbf f^k]&=\frac m2(f_{i-1}^k-2f_i^k+f_{i+1}^k),\\
\operatorname{Cov}(\Delta f_i,\Delta f_j\mid\mathbf f^k)
&=\frac{q_i(1-q_i)}{N}\delta_{ij}.
\end{aligned}
$$

取一代时长为 $T$。对跨多个格点的变化，二阶差分约为 $a^2\partial_s^2 f$，而抽样方差中的 $q_i$ 可在领先阶取为 $f_i^k$。均值除以 $T$ 得 $D_s=ma^2/(2T)$。白噪声 $\eta$ 归一化为 $\langle\eta(s,t)\eta(s',t')\rangle=\delta(s-s')\delta(t-t')$。把它在宽 $a$、长 $T$ 的时空单元上取平均，方差为 $1/(aT)$。因此一个时间步的随机增量方差为 $D_g f(1-f)T/a$。令它等于二项抽样的方差，得到 $D_g=a/(NT)$。频率的连续扩散近似为

$$
\partial_t f=D_s\,\partial_s^2 f+\sqrt{D_g f(1-f)}\,\eta(s,t).
$$

噪声系数用更新前的频率计算，对应 Itô 约定。在局部纯态，漂变项为零，近邻迁入仍可改变频率。$D_s$ 的单位是长度平方除以时间，$D_g$ 的单位是长度除以时间。这里的 $D_g$ 数值系数对应上述二项抽样。Korolev 等采用的重叠世代更新使用自己的时间和抽样约定，连续方程结构相同。用 $a=T=1$ 的二项抽样约定即可得到 Menon–Korolev 的 $D_s=m/2$、$D_g=1/N$。[Korolev 等（2010），§§ II–III](https://arxiv.org/html/0904.4625#S3) · [Menon–Korolev 的参数约定](menon_korolev.md#frequency-equation)

取一段平移统计下均匀的直线前沿。先在 $s$ 取一个细胞，再在 $s+\Delta s$ 取另一个，记两次取样颜色不同的概率为

$$
H_{\mathrm{het}}(t,\Delta s)=
\big\langle f_1(1-f_2)+f_2(1-f_1)\big\rangle,qquad
f_1=f(s,t),\quad f_2=f(s+\Delta s,t).
$$

尖括号平均时间相同的样本或沿均匀前沿的参考位置。$\Delta s=0$ 时得到 $H_{\mathrm{het}}(t,0)=\langle2f(1-f)\rangle$，对应在一个小群体里抽两次。向后追溯时，两条祖先路径各以 $D_s$ 游走，间距以 $2D_s$ 扩散。两者相遇可合并，共同祖先的后代在这个中性模型中共享颜色。用频率方程算同一件事，$f_1+f_2-2f_1f_2$ 只有乘积项涉及噪声交叉变差。该交叉变差仅在 $\Delta s=0$ 非零，给出局部点汇

$$
\partial_t H_{\mathrm{het}}
=2D_s\partial_{\Delta s}^2H_{\mathrm{het}}
-D_g H_{\mathrm{het}}(t,0)\,\delta(\Delta s).
$$

典型相遇距离随 $\sqrt{D_s t}$ 增长。平直中性模型在均匀混合初态下给出局部异质性 $H_{\mathrm{het}}(t,0)\sim t^{-1/2}$。这个量和下面从单条色界测的均方偏移分别需要两种取样。[Korolev 等（2010），§ III](https://doi.org/10.1103/RevModPhys.82.1691)

![局部拟合线、窗口长度、残差以及均方偏移的双对数斜率](figures/teaching_frontier_roughness.svg)

*横向偏移与局部异质性的标度。* A 用同一条色界取长度为 $x$ 的窗口，减去窗口内拟合的直线，将残差记成 $y$。逐点平方后在窗内及不同窗口间平均。B 重复改变 $x$，若 $\langle y^2\rangle\sim x^{2\zeta}$，双对数斜率便是 $2\zeta$。C 单独画平直中性模型从均匀初态开始的局部异质性。它在时间轴上趋近 $t^{-1/2}$。B 在空间窗口轴上比较色界的横向方差，1.31 是实验拟合的参考斜率，原始测量见下图。

![提取扇区边界后，在滑动窗口内量出横向均方偏移和标度斜率](figures/hallatschek_2007_fig02.jpg)

*Hallatschek 等（2007），Fig. 2。* A 从荧光图提取域边界，B 画出滑动窗口以及横向偏移的定义，C 比较各条边界和合并后的标度。原图未修改。Copyright 2007 National Academy of Sciences。[Hallatschek、Hersen、Ramanathan 与 Nelson，PNAS 104(50), 19926–19930（2007），Fig. 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC2148399/figure/F2/)

图 A 的红线是从两色之间提取的边界。B 从每个长度为 $x$ 的窗口中减去最佳拟合直线，以残差 $y$ 的均方度量横向偏移。C 横轴为窗口长度，纵轴为 $\langle y^2\rangle$。灰线为单条边界，红叉汇总 12 个菌落的 92 条边界。蓝线的双对数拟合斜率 $2\zeta\simeq1.31$ 高于普通扩散的 1。将 $x$ 当作时间代理依赖前沿持续推进。判定渐近普适类还需要更宽的尺度范围和独立的轮廓统计。[Hallatschek 等（2007），原文 Fig. 2 A–C](https://pmc.ncbi.nlm.nih.gov/articles/PMC2148399/figure/F2/)

若半径以 $R=R_0+vt$ 增加，局部切向位移与角度增量的换算带有因子 $1/R$。以 $D_w$ 表示边界的横向扩散系数，则

$$
\operatorname{Var}[\Delta\theta]
=2D_w\int_0^t\frac{dt'}{R(t')^2}
=\frac{2D_w}{v}\left(\frac{1}{R_0}-\frac{1}{R}\right).
$$

角度方差趋于有限值 $2D_w/(vR_0)$。边界相遇的机会因此随径向扩张减少，晚期可以保留多个扇区。[Hallatschek 与 Nelson（2010）](https://doi.org/10.1111/j.1558-5646.2009.00809.x) · [Korolev 等（2010），§ VIII](https://doi.org/10.1103/RevModPhys.82.1691)

### 由扩张速度预测扇区边界 {#equal-time-optics}

Korolev 等（2012）用芽殖酵母的单培养扩张速度预测混合菌落中成熟扇区的开角。等时构造假定两株保持各自的法向速度，并且已经被一株占据的区域不再被另一株穿过。扇区端点位于两株沿各自可达路径同时抵达的位置。两株同速时，模型给出零平均横移，随机界面仍可游走。[Korolev 等（2012），§§ 4–5](https://doi.org/10.1088/1478-3975/9/2/026008)

![同一组速度在平直前沿给出等时三角形，在径向前沿给出两条对数螺旋](figures/02_equal_time_geometry.svg)

*平直与圆形前沿的等时构造。* 左图斜边是快株能走的距离，另外两边分别是慢株法向推进和边界横移。右图用同一组速度比绘出从接种圈向外记录的两条边界。灰圈表示不同时间的慢株参考半径，外圈的两支箭头标出局部法向 $dr$ 和切向 $r\,d\theta$。着色截到这条参考圆，以突出扇区留下的轨迹。

设慢株 A 与快株 B 的单培养速度分别为 $v_A$ 和 $v_B$。在平直前沿处，经过 $\Delta t$ 后，A 把前沿向正前方推进 $v_A\Delta t$。B 若在同一时刻沿斜向抵达扇区边缘，走的就是 $v_B\Delta t$。把边缘在横向移动的速度记成 $u$，等时三角形给出

$$
(v_B\Delta t)^2=(v_A\Delta t)^2+(u\Delta t)^2.
$$

把等式两边除以 $(\Delta t)^2$，对向外扩张的扇区取正的横移速率，

$$
u=\sqrt{v_B^2-v_A^2}.
$$

定义相对速度差 $\epsilon_v=v_B/v_A-1$，则有 $u/v_A=\sqrt{2\epsilon_v+\epsilon_v^2}$。在圆形前沿上，两个菌株与前沿三者的接点有局部位移 $(dr,r\,d\theta)$。慢株沿径向走 $dr$，快株沿竞争边界走 $\sqrt{dr^2+r^2d\theta^2}$。在同一时间 $dt$ 内抵达接点要求

$$
\frac{dr}{v_A}=\frac{\sqrt{dr^2+r^2d\theta^2}}{v_B}
\quad\Longrightarrow\quad
\frac{d\theta}{dr}=\pm\frac{1}{r}\sqrt{\frac{v_B^2}{v_A^2}-1}
=\pm\frac{u}{v_A r}.
$$

从起始接点 $(R_0,\theta_0)$ 积分，

$$
\theta(r)-\theta_0=\pm\frac{u}{v_A}\log\frac{r}{R_0}.
$$

扇区的两侧分别对应正、负号，各为对数螺旋。

以两侧边界与前沿的交点定义开角 $\Phi$。模型预测 $\Phi(R)-\Phi(R_0)=2(u/v_A)\log(R/R_0)$，可在图的右幅逐个选择半径，从两条边界与参考圆的交点量开角。将开角对 $\log(R/R_0)$ 作图，拟合斜率应为 $2u/v_A$，可用独立测得的两株单培养速度检验。宽度只有几排细胞的早期扇区容易受随机游走影响，快株也可能尚未形成其单培养时的密度剖面。[Korolev 等（2012），§§ 4–5、原文 Fig. 10](https://arxiv.org/pdf/1204.4896#page=17)

### 固定扩张速度的适用条件 {#given-speeds}

固定速度模型适用于两种类型保持各自法向速度的成熟扇区。混合组成引起的增长率变化、共享材料位移和局部斜率均可改变边界速度。
