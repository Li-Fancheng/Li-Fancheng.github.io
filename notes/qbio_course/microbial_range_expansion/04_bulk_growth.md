# Growth Mechanics and Biomass Transport
## 细胞接触、连续压力与生物膜深度模型

**坐标**　材料速度 $\mathbf v$ 可有沿径向 $r$ 和切向 $s$ 的分量。生物膜的深度坐标为 $z$，轮廓的法向速度记为 $v_n$。

![俯视与剖面中的径向、切向和深度坐标](figures/teaching_coordinates.svg)

等时模型用两株的单培养速度预测混合扇区。致密菌落中，一株生长会使邻株发生位移，因此单株速度未必能用于混合边界。本篇在细胞尺度上考虑接触和基底拖曳，在连续尺度上用生长源与压力求速度；生物膜模型则沿垂直深度求物质输运。

![同一生长场下的压力、材料速度及边缘短时位移](figures/teaching_pressure.svg)

*压力模型的数值示意。* A 在厚度为 $\delta$ 的活跃层内设置中央低增长区。B 为 $\nabla^2p=-\gamma g$ 的解，外缘取 $p=0$。C 由压力梯度得到材料速度 $\mathbf v=-\nabla p/\gamma$。D 比较边缘短时位移 $\Delta r\simeq v_n\Delta t$，虚线来自各列独立生长，实线来自共同压力场。条带内侧无径向通量，横向周期，$\gamma=1$。浅橙标出慢生长区。

## 细胞接触与集体位移 {#mechanics-interior}

### 细胞分裂、接触力与基底拖曳 {#farrell-growth-pushing}

Farrell 等（2013）模拟固体表面不运动的杆菌。细胞通过伸长和分裂增大占据体积，并在接触时产生排斥力。作者改变营养限制，考察生长层和外缘形态。[Farrell 等（2013），模型与 Fig. 1](https://doi.org/10.1103/PhysRevLett.111.168101)

![球柱形细胞伸长产生排斥，分裂增加占据空间并推动邻居向外移动](figures/teaching_contact.svg)

*机制图。* A 橙杆在两侧接触处挤动邻居，绿色区域表示靠近边缘的较充足营养。B 橙杆分裂后，蓝色邻居已向外越过原位置。图示强调接触与基底拖曳的力平衡，论文 Fig. 1 则比较不同营养限制下的模拟形态。

模型用直径固定的球柱体表示细胞。达到指定长度后，母细胞分裂为两根短杆。重叠深度 $\delta_{ij}$ 决定 Hertz 排斥力，$F_{ij}\propto\delta_{ij}^{3/2}$。在过阻尼近似下，接触合力与基底拖曳平衡。底物通过扩散补给，局部浓度 $c$ 以 Monod 因子 $c/(K_c+c)$ 限制伸长。[Farrell 等（2013），模型与 Fig. 1](https://arxiv.org/pdf/1303.6101#page=2)

### 机械推挤与慢生长菌株的前沿存续 {#giometto-pressure}

#### 一维生长流 {#one-dimensional-growth}

考虑一条横截面固定、已经填满细胞的狭槽，左端 $x=0$ 封闭，右端 $x=L$ 可以随生物量移动。模型在某一时刻只让 $0\le x\lt b$ 的橙色区域生长，单位时间的相对长度增长率为 $g_0$。其余蓝色区域停止分裂。固定堆积密度意味着长度为 $\mathrm dx$ 的区段每单位时间增加 $g(x)\mathrm dx$ 的等效长度。这些长度必须由两端的材料流量差释放出去，因而 $v(x+\mathrm dx)-v(x)=g(x)\mathrm dx$。由此

$$
\frac{\mathrm dv}{\mathrm dx}=g(x),\qquad
v(x)=\int_0^x g(x')\,\mathrm dx',
\qquad v(0)=0.
$$

对这一段局部生长，积分可直接算出

$$
v(x)=
\begin{cases}
g_0x,&0\le x\lt b,\\
g_0b,&b\le x\le L .
\end{cases}
$$

两段在 $x=b$ 处速度连续。蓝色区域内 $g=0$，该区域两端以同样的速度移动，长度不变。右端仍以 $g_0b$ 推进，这个速度由整个生长段的长度生产量给出。如果标记了蓝区内的细胞，短时间内就会看到它们和右端一起移动，尽管这里没有发生分裂。

![一维狭槽里生长段与不分裂段的布局，以及随位置增加后进入平台的材料速度](figures/teaching_growth_strip.svg)

*一维生长流的理想化算例。* A 橙色表示局部生长，蓝色表示停止分裂，左端的固定边界不允许材料流过。B 按正文的分段解计算速度。观察蓝区内的任一点，速度非零且速度梯度为零。图用 $b=0.45L$ 作示意。

若同时采用摩擦闭合 $v=-(1/\gamma)\,\mathrm dp/\mathrm dx$，指定右端压力 $p(L)=p_{\rm ext}$，则 $p(x)-p_{\rm ext}=\gamma\int_x^L v(x')\,\mathrm dx'$。蓝区内有恒定的压降来平衡摩擦。因此，一维速度可以先用守恒直接求出，压力随后确定。二维中同一个体积源可以引起径向和切向两种流量，仅知道速度的散度无法决定局部流向，需要力学与边界条件补足。

#### 酵母菌落中的生长与位移 {#mechanical-transport-measurement}

Giometto、Nelson 和 Murray 用温度改变两株酵母的相对倍增率，再比较其单独铺展与相遇后的结果。夹在快株之间的慢株能以细丝留在前沿，活跃层的宽窄也会改变竞争速度。Kayser 等追踪单细胞，在慢克隆附近测到相关位移。[Giometto 等（2018）](https://doi.org/10.1073/pnas.1809587115) · [Kayser 等（2019）](https://doi.org/10.1038/s41559-018-0734-9)

![较慢及停止分裂的酵母被相邻快株带向前沿](figures/giometto_2018_fig01.jpg)

*温度切换前后的菌株位移。* A 是两株生长速度不同的菌落，A2 放大了快株之间的慢株细丝。B、C 显示一次温度切换后，同一片菌落的外缘如何移动。原图未修改。[Giometto、Nelson 与 Murray，PNAS 115(45), 11448–11453（2018），Fig. 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC6233111/figure/fig01/) · [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/)

图 1A2 的蓝色慢株夹在两侧黄色快株之间，仍接触外缘。B、C 相隔 8.2 小时，紫红色温敏株在这段时间内停止增殖，青色株继续生长。C1 中的紫红细丝及其邻区仍向外位移。这是邻近生长产生机械输运的证据。[Giometto 等（2018），原文 Fig. 1 B–C](https://pmc.ncbi.nlm.nih.gov/articles/PMC6233111/figure/fig01/)

#### 从生物量守恒到压力方程 {#pressure-balance}

令 $\rho$ 为二维模型中单位面积内的生物量，$\mathbf v$ 为生物量平均速度，$g$ 为单位现有生物量的净生产速率。对固定区域，质量变化等于区域内的生产减去流出区域的净通量。取局部极限得

$$
\partial_t\rho+\nabla\cdot(\rho\mathbf v)=\rho g,
\qquad
(\partial_t+\mathbf v\cdot\nabla)\rho
=\rho\big(g-\nabla\cdot\mathbf v\big).
$$

致密近似取 $\rho$ 恒定，所以 $\nabla\cdot\mathbf v=g$。等价地，随材料运动的面积元满足 $\dot A_\Omega/A_\Omega=g$。即便某处 $g=0$，局部速度仍可以非零，只要求进出该处的净体积通量平衡。

力学闭合近似为各向同性压应力 $-p\mathbf I$。应力的散度是压力梯度力 $-\nabla p$，基底拖曳力密度为 $-\gamma\mathbf v$。在过阻尼极限下两者相加为零。取均匀的 $\gamma$，代入体积守恒，

$$
\mathbf v=-\frac{1}{\gamma}\nabla p,
\qquad \nabla^2p=-\gamma g.
$$

求解时，暴露边缘的压力取外部压力 $p_{\rm ext}$，对应外部法向应力给定，并忽略额外的曲率压差。固壁或对称内边界若无材料通过，则 $\mathbf v\cdot\mathbf n=0$，对应 $\partial_{\mathbf n}p=0$。给定生长场和当时的占据区域，解压力边值问题后，才能得到暴露边缘的法向压降。若边界随生物量移动，它的法向速度就是 $v_n=\mathbf v\cdot\mathbf n=-\partial_{\mathbf n}p/\gamma$，短时间内沿外法向移动 $v_n\Delta t$。模型将给定的 $g$ 作为输入，平均掉单细胞接触和谱系随机性。[Giometto 等（2018），连续模型与方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC6233111/)

#### 条带上的前沿速度 {#pressure-strip}

章首 A–D 的算例取内侧无通量、沿前沿周期、外缘为零压。令 $y$ 从条带内侧起算，外缘为 $y=L$。若各列独立，守恒退化为 $\partial_y v_y=g$，积分得到 $v_n(s)=\int_0^L g(s,y)\,dy$，即 D 中虚线使用的速度。

若各列共享压力场，对切向坐标 $s$ 做傅里叶分解，波数 $k$ 的压力满足 $p_k''-k^2p_k=-\gamma g_k$、$p_k'(0)=p_k(L)=0$。乘以 $\cosh(ky)$ 后沿 $y$ 积分，两次分部积分只留下外缘的导数项，因而

$$
v_{n,k}
=-\frac{p_k'(L)}{\gamma}
=\int_0^L\frac{\cosh(ky)}{\cosh(kL)}\,g_k(y)\,dy.
$$

$k=0$ 时权重为 1，平均推进速度守恒。$k\ne0$ 时权重在内侧小于 1，越靠内的短波生长差异越不容易传到前沿。因此 A 中央的低增长带，对应 D 中幅度较小的位移凹陷。B 的压力场决定 C 中的速度矢量，D 只取外缘处的法向分量。

![宽和窄的活跃层下，扇区开角随半径变化的实验数据和模型曲线](figures/giometto_2018_fig04.jpg)

*开角数据与两类推进模型。* 点为扇区开角的实验数据，虚线为恒速预测，实线为连续压力模型。上排是较宽的活跃层，下排是较窄的活跃层。原图未修改。[Giometto、Nelson 与 Murray，PNAS 115(45), 11448–11453（2018），Fig. 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC6233111/figure/fig04/) · [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/)

图 2A、C 横轴的 $r$ 是从接种中心量到两株在外缘相遇的点，纵轴的 $\phi$ 是两侧相遇点夹出的完整开角。红、蓝标记起初较宽和较窄的两组扇区。B、D 的小插图将半径改成对数横轴，恒速模型给出 $\phi(r)=\phi(r_0)+2(u/v_A)\ln(r/r_0)$。窄生长层的后期较接近这条直线。早期小扇区或活跃层宽时，虚线给的开角通常增长得太快。连续模型的拟合活跃层宽度在上下两组分别约为 290 和 110 微米。它们是拟合参数，图的证据在于同一压力机制能否随活跃层尺度改变，重现开角的转折和慢株的延续。[Giometto 等（2018），原文 Fig. 4 A–D](https://pmc.ncbi.nlm.nih.gov/articles/PMC6233111/figure/fig04/)

## 生物膜的深度输运与三维形态 {#biofilm-depth}

### Wanner–Gujer 生物膜模型 {#wanner-gujer}

Wanner 和 Gujer 研究反应器中底物渗入膜内的深度与各层的转化量。他们沿深度 $z$ 分辨资源与物种组成，在同一深度上平均水平方向的细节。[Wanner 与 Gujer（1986）](https://doi.org/10.1002/bit.260280304)

![并排比较琼脂供给的菌落与水体供给的生物膜剖面](figures/teaching_depth.svg)

*琼脂菌落与水体生物膜的供给边界。* A 琼脂向上供给，薄活跃区接到外缘，材料可沿 $r$ 铺展也可抬高。B 研究平板水体反应器时，绿色箭头从液体指入活跃膜，橙箭头示意生物量从深处向表面移。$z$ 从各自基底起算。Pérez 原图把表面取为 $z=0$，往里为负，相当于平移原点。真实培养基还可能有从空气侧进入的其他溶质。

设 $\phi_i$ 为第 $i$ 种生物量的体积分数，$v_z$ 为沿深度的共同速度，$g_i^{(V)}$ 为单位总体积的该类净体积源。在填满的生物膜内，$\sum_i\phi_i=1$。各组分满足质量守恒，

$$
\partial_t\phi_i+\partial_z(v_z\phi_i)=g_i^{(V)},
\qquad
\partial_z v_z=g,\qquad g=\sum_i g_i^{(V)}.
$$

乘积 $v_z\phi_i$ 是第 $i$ 类生物量沿深度的通量。对各类求和以后，膜内某处新增的体积可以经已经停止分裂的层传到表面。

以一个溶解底物 $c(z,t)$ 为例，若微生物以总速率 $Q(c,\boldsymbol\phi)$ 消耗它，最小闭合为

$$
\partial_t c=D_M\partial_z^2c-Q,\qquad
\left.\partial_zc\right|_{0}=0,\qquad
\left.D_M\partial_zc\right|_{H_{\mathrm{bio}}}
=k_L\big[c_{\rm bulk}-c(H_{\mathrm{bio}},t)\big].
$$

右式以**向膜内**的通量为正。$z$ 从基底向水体增大，通常表面浓度较高，所以左边用 $+D_M\partial_zc$。$k_L$ 是界面传质系数。一个简化的体积源可写成 $g_i^{(V)}=Y_i Q_i/\rho_i$，用产率 $Y_i$ 和组分密度 $\rho_i$ 把消耗速率换成单位总体积的生物量生成。底物调整很快时，左边的时间导数可近似为零。增长在膜内发生，位移可以穿过已经不再增长的一层，最后表现在自由表面。若基底处 $v_z(0)=0$，且先忽略外缘附着和脱落，厚度增长率便是 $\int_0^{H_{\mathrm{bio}}} g\,dz$。这一项和 Giometto 的 $\nabla\cdot\mathbf v=g$ 来自同一份体积收支。一维厚度方向可直接积分求速度；二维培养皿里，想知道材料朝哪个方向移动，还需要压力及边界条件提供闭合。[Wanner 与 Gujer（1986）](https://doi.org/10.1002/bit.260280304) · [Pérez 与 Picioreanu（2025），方法与图 8](https://doi.org/10.1038/s41522-025-00719-5)

### 交叉供养、机械位移与谱系 {#biofilm-convergence}

Borer 等将交叉供养实验和个体模拟并排。模型从资源浓度算出细胞的增长、分裂及排斥位移，并给后代保留祖先编号，因此能追问一条谱系是在原地增殖，还是先被邻居推到后来有利的位置。[Borer 等（2020），模型与实验比较](https://doi.org/10.1038/s42003-020-01409-y)

![模拟中不同供养条件的生长率、代谢物时间变化和空间内的谱系成核](figures/borer_2020_fig02.png)

*弱互利条件下的谱系扩张模拟。* A–C 给出不同营养关系下模拟的生长和浓度，D 把弱互利条件的种群分布、局部增长率和少数扩张成功的谱系放在一起。原图未修改。[Borer、Ciccarese、Johnson 与 Or，Communications Biology 3, 685（2020），Fig. 2](https://www.nature.com/articles/s42003-020-01409-y/figures/2) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

图 3D 中，部分消费者起初因亚硝酸盐不足而增长较慢。模拟追踪显示，生产者扩张造成的材料位移先将部分消费者移至底物供给较充分的位置，随后这些细胞增殖并形成单谱系扇区。图中成核位置来自对模拟谱系的回溯。[Borer 等（2020），原文 Fig. 2D](https://www.nature.com/articles/s42003-020-01409-y/figures/2)

### 三维菌落的边缘几何与扩张速率 {#rim-geometry}

Pokhrel、Steinbach 等用白光干涉测量菌落三维形貌。在薄边缘的斜坡近似中，活跃层厚度 $H_a$ 对应的水平宽度为 $H_a/\tan\vartheta$，其中 $\vartheta$ 为边缘接触角。以倍增时间 $\tau_d$ 为增长时间尺度，径向速度的量级为 $H_a/(\tau_d\tan\vartheta)$。原文进一步用环带几何计算系数与曲率修正。[Pokhrel 与 Steinbach 等（2024）](https://doi.org/10.1038/s41567-024-02572-3)

Pokhrel 的白光干涉剖面显示，小菌落整体近似球冠，中央长高受限后，边缘仍可用薄环近似。沿另一条工程路线，Pérez 与 Picioreanu 在深度模型中改变中间代谢物的扩散率，计算次级降解者能否在更深处获得资源。前一组问题从几何约束下的生长算外缘推进，后一组问题从深度的供给和反应算分层。[Pokhrel 等（2024），原文 Fig. 2–5](https://pmc.ncbi.nlm.nih.gov/articles/PMC11756906/figure/F4/) · [Pérez 与 Picioreanu（2025），图 2–3](https://doi.org/10.1038/s41522-025-00719-5)

![改变中间底物扩散率，膜内两类生物量、浓度和反应速率沿深度重新分层](figures/perez_2025_fig03.png)

*中间代谢物扩散与生物膜分层。* A–C 沿膜厚分别显示生物量、底物浓度和净反应速率，D 将不同深度的生物量相加，比较最终保留在系统中的份额。原图未修改。[Pérez 与 Picioreanu，npj Biofilms and Microbiomes 11, 102（2025），Fig. 3](https://www.nature.com/articles/s41522-025-00719-5/figures/3) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

图 4 取水与膜的界面为 $z=0$，负值对应膜内。A 中间代谢物的扩散率提高后，红色次级降解者的高丰度区向膜内延伸。B 和 C 分别给出浓度和净反应速率，中间物在近表层净生产，在较深段净消耗。D 的虚线汇总两类生物量沿全膜厚度的比例。这些剖面来自数值参数对照。[Pérez 与 Picioreanu（2025），原文 Fig. 3](https://www.nature.com/articles/s41522-025-00719-5/figures/3)

[前沿形态与谱系动力学](05_interface_dynamics.md#rough-front)从轮廓出发，计算局部法向运动的切向分量。
