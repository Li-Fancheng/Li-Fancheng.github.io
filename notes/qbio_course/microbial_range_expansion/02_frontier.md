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

#### 单个局部群体的随机繁殖 {#finite-population-sampling}

先看一小段前沿，把相邻小段迁入的个体忽略一代。用两个中性标记区分细胞，保持局部群体大小为 $N$。设这一代 A 的比例为 $f$。Wright–Fisher 更新用 $N$ 次独立、有放回的抽样产生下一代，每次抽到 A 的概率一样，均为 $f$。写 $N_A'=\sum_{j=1}^N X_j$，其中 $X_j$ 为 0 或 1，$f'=N_A'/N$。于是

$$
N_A'\mid f\sim\operatorname{Binomial}(N,f),\qquad
\mathbb E[f'\mid f]=f,\qquad
\operatorname{Var}(f'\mid f)=\frac{f(1-f)}{N}.
$$

抽样保持的是重复实验的平均比例。单次实验里，某几位亲代可以被选中多次，也有亲代没有后代。比如 $N=10$、$f=0.4$ 时，下一代频率的标准差约为 $0.155$。在相同比例下把群体增至 100，标准差降为约 $0.049$。在 $f=0$ 和 $f=1$ 处，每一次抽样都给同一种颜色。没有迁入和突变时，这两点是吸收态。

![局部十细胞的一次假想亲代抽样及其下一代数量的二项分布](figures/teaching_frontier_sampling.svg)

*单个局部群体的一代更新。* A 上排有 4 个蓝色 A、6 个橙色 B，下排示意一次抽到 2 个 A 的结果。B 给出重复这一更新时 A 型后代数的概率分布。绿色空心标记对应左图的结果，虚线是均值 $Nf=4$。两幅图均为模型示例。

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

取一代时长为 $T$，并比较空间尺度远大于 $a$、时间尺度远大于 $T$ 的变化。相邻两点的泰勒展开中一阶项抵消，二阶差分约为 $a^2f_{ss}$。将期望增量除以 $T$ 得到扩散系数 $D_s=ma^2/(2T)$。当相邻格点的频率相近，方差中的 $q_i$ 可在领先阶取为 $f_i^k$。

为匹配方差，取时空白噪声 $\eta$，使其协方差为 $\delta(s-s')\delta(t-t')$。把噪声在宽 $a$、长 $T$ 的单元上取平均，得到方差 $1/(aT)$，因为双重积分只在时空坐标相等处有贡献。若振幅是 $\sqrt{D_g f(1-f)}$，再乘以时间步长 $T$，就得到一个时间步的随机增量，方差为 $D_g f(1-f)T/a$。将它等同于二项抽样的 $f(1-f)/N$，得到 $D_g=a/(NT)$。因此，连续扩散近似为

$$
\partial_t f=D_s\,\partial_s^2 f+\sqrt{D_g f(1-f)}\,\eta(s,t).
$$

噪声系数用更新前的频率计算，对应 Itô 约定。在局部纯态，漂变项为零，近邻迁入仍可改变频率。$D_s$ 的单位是长度平方除以时间，$D_g$ 的单位是长度除以时间。这里的 $D_g$ 数值系数对应上述二项抽样。Korolev 等采用的重叠世代更新使用自己的时间和抽样约定，连续方程结构相同。用 $a=T=1$ 的二项抽样约定即可得到 Menon–Korolev 的 $D_s=m/2$、$D_g=1/N$。[Korolev 等（2010），§§ II–III](https://arxiv.org/html/0904.4625#S3) · [Menon–Korolev 的参数约定](menon_korolev.md#frequency-equation)

#### 两条祖先路径与局部异质性 {#lineage-coalescence}

取一段平移统计下均匀的直线前沿。先在 $s$ 取一个细胞，再在 $s+\Delta s$ 取另一个，记两次取样颜色不同的概率为

$$
H_{\mathrm{het}}(t,\Delta s)=
\big\langle f_1(1-f_2)+f_2(1-f_1)\big\rangle,qquad
f_1=f(s,t),\quad f_2=f(s+\Delta s,t).
$$

尖括号对同一时刻的重复样本取平均，也可在统计平移不变的前沿上对参考位置取平均。$\Delta s=0$ 时，$H_{\mathrm{het}}(t,0)=\langle2f(1-f)\rangle$。例如在某次实验里，如果两种颜色分别占据两个大纯域，各占一半，在全前沿独立抽样会得到一半概率的不同颜色。在一个小片段内抽两次，除非落在域界附近，否则两次颜色相同。$H_{\mathrm{het}}(t,0)$ 衡量后者。

从两个样本向后追溯，每一步回到亲代所在的格点。亲代来自左右邻居的概率各为 $m/2$，所以每条祖先路径有扩散系数 $D_s$，两条独立路径的相对坐标扩散系数为 $2D_s$。若两条路径选中的亲代位于同一小群体，再选中同一个细胞的概率是 $1/N$。一旦选中同一亲代，继续往回只能追踪同一条祖先路径，此时发生合并。到达同一个格点只是提供一次合并的机会。没有突变时，已合并路径的后代必有同一标记。

频率方程也给出同一结果。写 $H_{\mathrm{het}}=\langle f_1+f_2-2f_1f_2\rangle$。两点各自的扩散项给出 $D_s(\partial_{s_1}^2+\partial_{s_2}^2)H_{\mathrm{het}}$。在平移不变时，两次微分都等于对间距 $\Delta s$ 的二阶微分。单个噪声增量的期望为零，但在 Itô 乘积公式中，$\mathrm df_1\,\mathrm df_2$ 仍在两点重合时留下 $D_g f(1-f)\delta(\Delta s)\,\mathrm dt$。乘积前的 $-2$ 把它变成 $-D_gH_{\mathrm{het}}(t,0)\delta(\Delta s)\,\mathrm dt$。因此

$$
\partial_t H_{\mathrm{het}}
=2D_s\partial_{\Delta s}^2H_{\mathrm{het}}
-D_g H_{\mathrm{het}}(t,0)\,\delta(\Delta s).
$$

#### 局部异质性衰减与畴粗化 {#heterozygosity-decay}

将上式在 $\Delta s=0$ 两侧积分，再利用 $H_{\mathrm{het}}$ 对间距的偶对称性，令 $y=|\Delta s|$，得到半轴上的边界条件

$$
4D_s\,\partial_y H_{\mathrm{het}}(t,0^+)=D_g H_{\mathrm{het}}(t,0).
$$

这个关系把合并率和祖先路径扩散到相遇点的速率联系起来。远离相遇点，$H_{\mathrm{het}}$ 仍服从扩散方程。取无限直线和均匀混合初态 $H_{\mathrm{het}}(0,y)=H_0$。若对时间取 Laplace 变换，用 $q$ 表示变换变量，满足远处边界条件的解为 $H_0/q+B\exp[-y\sqrt{q/(2D_s)}]$。在原点代入边界条件，

$$
\widetilde H_{\mathrm{het}}(q,0)
=\frac{H_0}{q\left(1+D_g/\sqrt{8D_s q}\right)}.
$$

长时间对应小 $q$。此时 $\widetilde H_{\mathrm{het}}(q,0)\simeq H_0\sqrt{8D_s}\,q^{-1/2}/D_g$。用 $q^{-1/2}$ 对应 $1/\sqrt{\pi t}$，得到 $H_{\mathrm{het}}(t,0)\simeq H_0\sqrt{8D_s}/(D_g\sqrt{\pi t})$，交叉时间为 $8D_s/D_g^2$ 的量级。原点附近的异质性随合并而降低，受影响的间距范围随 $\sqrt{D_st}$ 增大。有限前沿上还会在更长时间进入全局固定。[Korolev 等（2010），§ IV 与附录 B](https://arxiv.org/html/0904.4625#S4)

在同一个平直中性模型里，形成窄界面之后，也可直接跟踪正向时间中的两条域界。宽度为 $\ell$ 的域要消失，两个端点的相对位移需要达到 $\ell$。普通扩散给出典型相遇时间 $\ell^2/D_w$ 的量级，因而尚存的典型域宽随 $\sqrt{D_wt}$ 增长，单位长度的域界数随 $t^{-1/2}$ 下降。这里的相遇指两个域界湮灭，向后追溯时则是两个样本共享亲代。双色时序可以显示域界相遇。直接确认两个样本是否共享祖先，需要单细胞追踪或分辨率足够的谱系标记。[Korolev 等（2010），§ IV 与附录 F](https://arxiv.org/html/0904.4625#A6)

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
