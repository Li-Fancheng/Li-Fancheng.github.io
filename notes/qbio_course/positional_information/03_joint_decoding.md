# 带噪声的分子读数能把位置说得多准？
## 2007–2013 · 从 Bicoid 感知极限到四种 gap 蛋白的联合编码

在相同发育阶段的胚胎中，Bicoid 在相邻核之间只差约一成，同一位置的跨胚胎读数波动也是相近的量级。要理解胚胎怎样在这样的条件下给边界定位，需要做两次不同的测量。Gregor 问的是感知层：核里的调控反应能多准确地采样 Bicoid 浓度？Dubuis 问的是编码层：完成一轮调控后，四种 gap 蛋白的联合快照能多准确地表示几何位置？前一个问题以分子到达和时间为约束，后一个问题以实测表达分布为约束。 [Gregor 等，2007](https://pmc.ncbi.nlm.nih.gov/articles/PMC2253670/) · [Dubuis 等，2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3799327/)

## 区分相邻两个核需要多精确的浓度读数？ {#local-estimation}

### Gregor 2007 · 分子浓度的精度极限 {#molecular-readout}

<div id="reading-noise"></div>

相隔 $\Delta x$ 的两个核，其平均浓度差约为 $|\bar c'(x)|\,\Delta x$。如果浓度波动与这点差别相当，两处的读数分布就会重叠。在梯度局部单调、波动足够小的地方，线性化 $c(x)=\bar c(x)+\delta c$ 得到

$$
\boxed{\sigma_x \simeq \frac{\sigma_c}{|\partial_x\bar c|}},
\qquad
\sigma_x \simeq \lambda\frac{\sigma_c}{\bar c}
\quad\text{（指数梯度）}.
$$

$\sigma_c$ 和 $\sigma_x$ 分别是浓度和推断位置的标准差。对同样大小的浓度噪声，均值曲线越陡，可能对应的位置范围越窄。以 $\lambda=0.2L$ 为示例，若相对浓度误差为 10%，位置标准差约为 $0.02L$。这是一个局部误差估计，浓度平台或同一读数对应多个远处位置时，要看完整的后验分布。

![相邻位置的读数分布重叠，陡峭和缓慢变化的平均曲线将相同的浓度噪声转换为不同大小的位置误差。](figures/07_reading_noise.svg)

*浓度噪声如何变成位置不确定性。* A、B 固定相邻位置的平均读数差 $\Delta\mu$，改变噪声标准差 $\sigma_g$。辨别量 $d'=\Delta\mu/\sigma_g$ 越小，两处分布重叠越多。C、D 固定浓度噪声，比较不同的局部斜率，将纵向一个标准差投到空间轴后得到一个位置标准差。

<div id="poisson-counting"></div>
<div id="binding-readout"></div>
<div id="conditional-expression"></div>
<div id="averaging-and-extrinsic-noise"></div>

浓度测量本身也受分子涨落限制。若转录调控位点从扩散到达的分子中采样，有效感知尺度为 $a$、扩散系数为 $D$、浓度为 $c$，时间 $T$ 内获得的有效样本数与 $DacT$ 同阶。Berg–Purcell 极限给出数量级关系

$$
\frac{\sigma_c}{c}\sim (DacT)^{-1/2}.
$$

延长积分时间可以减小快速的采样噪声。分子的重复到访会使观测相关，胚胎之间持续存在的浓度偏差也会保留下来。若信号在平均窗口内明显漂移，延长窗口还会让读数偏离当前状态。[附录 C](#appendix-c) 给出时间相关如何改变平均效果。

Gregor 等把相邻核之间的 Bicoid 浓度差、扩散采样的精度极限、Hunchback 对 Bicoid 的读出噪声，以及胚胎间 Bicoid 浓度的可重复性放在一起比较。在所考察的条件下，四项都在约 10% 的量级。这些量的含义各自不同。它们的比较让我们能用同一尺度衡量分子波动与相邻核需要区分的信号差别。 [Gregor 等，2007](https://pmc.ncbi.nlm.nih.gov/articles/PMC2253670/)

### 为什么核里有几百个分子，读取仍然很难？ {#sampling-scale}

Gregor 等估计，在核周期 14 的胚胎中段，一枚核含有约 690 个 Bicoid 分子，浓度约为每立方微米 4.8 个。一个直觉是，一次就数几百个分子，应该能分辨约一成的浓度差。真正困难的是，只有经过一个大小为 $a$ 的调控位点附近的分子，才会给这个位点贡献读数。取 $D\sim1\,\mu\mathrm m^2/\mathrm s$、$a\sim3\,\mathrm{nm}$，单靶点有效采样率的尺度 $Dac$ 只有约每秒 0.014 次。10% 的相对误差需要约 100 个独立观测，给出的时间约为 $7\times10^3$ 秒，接近两小时。如果只有三分钟，按同一估算，单个靶点只有约三个独立样本。 [Gregor 等，2007，浓度测量与精度极限](https://pmc.ncbi.nlm.nih.gov/articles/PMC2253670/)

这个差距说明，核内总分子数与单个调控位点实际得到的独立样本数是两回事。单靶点极限提供一个物理参照，接下来要问真实读数是怎么汇集的。多个结合位点、多份转录输出，或邻近核之间的空间整合都可能提供更多观测。但同一分子反复到访会产生时间相关，邻近位置也可能受共同涨落影响。只有不重复的部分才会明显提高有效样本数。Gregor 等讨论了空间平均的可能性，实际访问体积和汇集机制仍需要实验约束。 [Gregor 等，2007](https://pmc.ncbi.nlm.nih.gov/articles/PMC2253670/)

![分子读取模型。Bcd 在同一个 DNA 位点结合和离开，低浓度下的空闲时段通常比高浓度下更长。](figures/09_molecular_readout.svg)

*靶点接触到的是随时间跳变的占据状态。* 这是单结合位点的两态模型。空闲态以速率 $k_{\rm on}c$ 进入结合态，结合态以 $k_{\rm off}$ 释放。两方向平均通量相等时，结合概率为 $P_{\rm bound}=c/(c+K_D)$，其中 $K_D=k_{\rm off}/k_{\rm on}$。在 B 的两条随机模型轨迹中，比较高、低 Bcd 浓度下的空闲时间。两条轨迹在纵向错开，纵轴读的是单个位点的占据状态。

![Gregor 等用活体荧光成像测量核中的 Bicoid 梯度。](figures/gregor_2007_fig02.jpg)

*把荧光读数变成浓度估计。* 活胚外的已知 GFP 浓度作为定标。原图 B 红色是背侧核，蓝色是腹侧核，黑色是不表达 GFP 的野生型背景。插图放大了中部区域扣除平均背景后的浓度。前端峰值约为 $55\pm3\,\mathrm{nM}$，接近 Hb 启动阈值的 $x/L\simeq0.48$ 处约为 $8\pm1\,\mathrm{nM}$。后者约等于每立方微米 4.8 个分子，乘以估计的核体积才得到约 690 个分子。 [Gregor 等，2007，图 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC2253670/)

### 四种精度放到同一尺度上 {#read-bicoid-precision}

![Gregor 等报告的三种实验量级与单靶点扩散模型比较。相邻核间 Bcd 浓度差和 Hb 等效输入噪声约 10%，跨胚胎差异为约 10%–20%。单靶点模型在约 117 分钟达到 10%。](figures/21_bicoid_precision_comparison.svg)

在 A 中对照三个用 Bcd 浓度百分比表示的量。第一行是相邻核相差多少，由梯度斜率估算。第二行是 Hb 输出有多散，先测量再沿平均响应曲线换算到输入端。第三行是相同位置的 Bcd 在不同活胚中波动多少，紫线是论文对前半段报告的量级范围。B 把第四个量单独画出，给出单靶点的物理估计 $\sigma_c/c\simeq\sqrt{70\,\mathrm{s}/T}$。沿 10% 水平线读时间约为 117 分钟，和 3 分钟的读数作比较。 [Gregor 等，2007，式 1–3、图 4–5](https://pmc.ncbi.nlm.nih.gov/articles/PMC2253670/)

回到原论文图 3C，每个点是一个核中的 Bcd 与 Hb 配对读数，来自核周期 14 早期 9 枚固定胚胎，共 13,366 个核。先找半最大 Hb 输出附近的狭窄 Bcd 分箱，观察同一分箱中 Hb 的纵向散布。图 4A 给出平均响应，B 给出分箱输出标准差，C 用局部斜率 $\lvert d[\mathrm{Hb}]/dc\rvert$ 把这个标准差换成等效的 Bcd 输入误差。扣除可估计的成像噪声后，阈值附近约为 10%。转成同一种单位以后，才能与相邻核的浓度差和采样极限比较。 [Gregor 等，2007，原论文图 3–4](https://www.princeton.edu/~wbialek/our_papers/gregor%2Bal_cell07b.pdf#page=4)

## Dubuis 2013 · 四种蛋白组成一个概率编码 {#multigene-fisher}

<div id="expression-space"></div>
<div id="gap-genes-to-stripes"></div>
<div id="complementary-slopes"></div>

经过 gap 基因的调控，同一核里已经有四种可联合观察的蛋白：Hb、Kr、Kni 和 Gt。单种蛋白常只在少数区域变化明显，联合读数的斜率则可能互补。Dubuis 等直接从统计上问，这些读数合起来对位置有多大的辨识力。

在第一篇的母源信号图上，一根竖线原先只标出一个 Bcd 读数。同一个核进入 gap 层后，这条竖线会同时截到四条表达曲线。四种蛋白的表达域彼此错开，各自对多个母源输入、交叉调控和过去一段时间的累积作出响应。一个有利的结果是，当 Hb 到了平台，Kr 或 Kni 可能仍在快速变化。一个代价是，这些蛋白可以一起响应同一扰动，所以有四个读数和有四次独立测量是两件事。问题从“单个靶点能收集多少分子”变成了“两个位置的整组读数分布有多重叠”。

### 从胚胎图像到条件分布 {#expression-data-pipeline}

1. **成像。** 对分期相近的胚胎做多通道免疫荧光成像，在同一枚胚胎中测四种 gap 蛋白。
2. **提取核读数。** 沿所分析的胚胎边缘定位核，从各通道提取对应核的荧光读数，保留同一个核的四个分量。协方差依赖于这些读数的正确配对。
3. **空间配准。** 给每枚胚胎标定前后端和全长，把核位置换成 $x/L$，在统一的位置网格上比较各胚胎的表达。Dubuis 等使用前后轴中间 80% 和核周期 14 的窄时间窗。
4. **统计建模。** 对同一对齐位置的多个胚胎，取四维读数的均值 $\boldsymbol\mu(x)$，由去均值后各分量的乘积估计协方差 $C(x)$。再以位置为条件，用局部高斯分布近似 $p(\mathbf g\mid x)$，比较直接估计的互信息与局部误差给出的近似。

如果发育阶段对不齐，均值随时间移动就会多出一项表观噪声。例如比较的胚胎若同时含有边界移动前后的样本，相同 $x/L$ 的表达分布就会被拉宽。因而信息量要连同分期、位置范围和对齐规则一起报告。 [Dubuis 等，2013，图 1、3 与方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC3799327/) · [Tkačik 等，2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4286692/)

| 波动或误差 | 物理含义与测量方式 |
| --- | --- |
| 分子计数噪声（molecular counting noise） | 感知体积和时间有限，随机到达的分子数会波动。独立计数的相对标准差随有效样本数的平方根倒数下降。 |
| 转录噪声（transcriptional noise） | 即使上游输入固定，启动子切换、起始和转录爆发仍会使输出波动。活体转录时间序列可以约束这些量。 |
| 胚胎间变异（embryo-to-embryo variability） | 母源供给、发育节奏等因素在胚胎之间不同。比较同阶段、同位置上的多个胚胎，可以估计总体变异。 |
| 测量噪声（measurement noise） | 来自成像、染色、背景扣除和定位等过程。空白通道、重复测量或分批对照有助于估计这部分误差。 |
| 空间相关噪声（spatially correlated noise） | 不同位置的偏差一起涨落。这是对波动结构的描述，既可由共同输入产生，也可来自输运或配准误差。要用同一枚胚胎的多个位置来测。 |

同一位置的四基因协方差 $C(x)$ 描述跨基因的共同波动。要问沿着胚胎的一对位置会不会同时偏移，还要估计两位置之间的协方差。[第六篇](06_spatial_coding.md#spatial-correlation)会换成这个统计量。一次横断面测量通常只能估计几种噪声叠加后的结果。

### 噪声方向怎样影响局部定位？ {#correlation-geometry}

<div id="fisher-bound"></div>
<div id="dubuis-joint-precision"></div>

在小噪声、后验集中于单个位置、局部可近似固定协方差的条件下，信号方向由 $\mathbf v=\partial_x\boldsymbol\mu$ 给定，最优局部位置误差近似满足

$$
\boxed{\sigma_x^{-2}\simeq
 \mathbf v^{\mathsf T} C^{-1}\mathbf v}.
$$

这个表达式可以从一次读数的似然直接得到。以 $z=x/L$ 记归一化位置，写 $\mathbf r=\mathbf g-\boldsymbol\mu(z_0)$，并在 $z_0$ 附近用 $\boldsymbol\mu(z_0+\delta z)\simeq\boldsymbol\mu(z_0)+\mathbf v\,\delta z$。若这一小段里噪声是协方差为 $C$ 的高斯分布，负对数似然除去常数是 $\tfrac12(\mathbf r-\mathbf v\delta z)^{\mathsf T}C^{-1}(\mathbf r-\mathbf v\delta z)$。对 $\delta z$ 展开并完成平方，

$$
\widehat{\delta z}=\frac{\mathbf v^{\mathsf T}C^{-1}\mathbf r}{\mathbf v^{\mathsf T}C^{-1}\mathbf v},
\qquad
J_z=\mathbf v^{\mathsf T}C^{-1}\mathbf v .
$$

似然随候选位置偏离峰顶下降的曲率就是 $J_z$。在这套局部线性模型里，重复读数给出的估计位置标准差是 $1/\sqrt{J_z}$。噪声沿表达曲线的切向散开时，读数涨落容易和位置改变混淆。若噪声主要垂直于切向，位置可以分得更准。[附录 A](#appendix-a)给出 $C$ 随位置变化时的附加项。

### 算例 · 增加第二种读数到底有多少帮助？ {#two-gene-example}

令两个相对表达读数各有标准差 $0.10$，第一个基因每跨过一个单位的 $z$ 平均表达改变 2 个单位，故单读第一个基因时 $\sigma_z=0.10/2=0.05$。现在加入具有相同标准差的第二个读数。若两者的相关系数是 $0.8$，协方差矩阵与沿两条对角线的噪声方差分别为

$$
C=0.01\begin{pmatrix}1&0.8\\0.8&1\end{pmatrix},
\qquad
\lambda_{+}=0.018,\quad \lambda_{-}=0.002 .
$$

若两个斜率都是 2，信号沿同向变化，斜率向量模长的平方为 8，所以 $J_z=8/0.018$，位置误差为 $0.0474L$。若第二个斜率换成 $-2$，信号改走差分方向，$J_z=8/0.002=4000$，位置误差降到 $0.0158L$。保持每个基因各自的波动大小不变，仅改变斜率方向，误差就相差三倍。

| 读数 | 位置误差（胚胎全长 %） |
| --- | ---: |
| 只读基因 1 | 5.00 |
| 两读数独立，斜率为 $(2,2)$ | 3.54 |
| 正相关，斜率为 $(2,2)$ | 4.74 |
| 正相关，斜率为 $(2,-2)$ | 1.58 |
| 正相关，斜率为 $(2,1.6)$ | 5.00 |

最后一行可以这样检查。读完基因 1 后，从基因 2 的读数减去 $0.8$ 倍的基因 1 读数，余量与基因 1 的噪声独立，但余量的斜率为 $1.6-0.8\times2=0$。这里第二个读数没有增加局部位置线索。最优读出随时可以忽略新变量，所以加入一项冗余读数会保留原有精度。

![A 为 Hb、Kr 的二维模型表达曲线，位置用颜色标出；B、C 在相同协方差下比较信号的两个方向；D 汇总五种读数组合的局部位置误差。](figures/17_joint_expression_geometry.svg)

### 怎样读这张图 {#read-expression-geometry}

先在 A 沿颜色从前向后走。每个色点都是一个位置的平均表达，横轴读 Hb，纵轴读 Kr；加上 Kni 和 Gt 会把这条二维示意曲线扩展到四维。空心椭圆表示该位置附近的模型协方差。B、C 把局部放大，横纵轴为相对表达变化。箭头连接相隔 $0.035L$ 的两个位置各自的平均读数，椭圆半轴为对应主方向的一个标准差。比较两块阴影的重叠，再去 D 找到同样的斜率与相关系数下算出的位置误差。图中使用教学参数。

### 互信息怎样量化整个区间的可辨认性？ {#entropy}

<div id="mutual-information"></div>
<div id="continuous-information"></div>

位置的局部精度只回答附近两处是否容易混淆。互信息把整个分析区间考虑进来。给定位置先验 $p(x)$，联合分布为 $p(x,\mathbf g)=p(x)p(\mathbf g\mid x)$，边缘分布 $p(\mathbf g)$ 由所有位置的读数混合而成。定义

$$
I(X;\mathbf G)
=\int dx\,d\mathbf g\ p(x,\mathbf g)
 \log_2\frac{p(\mathbf g\mid x)}{p(\mathbf g)} .
$$

这个量用 bits 表示读到 $\mathbf G$ 后平均减少的位置不确定性。信息量随发育时刻、读数集合和位置先验而变。[附录 B](#appendix-b) 推导它与位置误差的近似关系。

想象一个左右对称的表达峰。离峰顶距离相同的两个位置，即使各自有很陡的斜率，也会给出相同的平均浓度。若它们的噪声分布也一样，Fisher 信息仍能告诉我们各自附近的两个位置容易区分，单次浓度读数却无法决定来自峰的哪一侧。对称先验下，左右两侧在后验里仍一样可能。互信息计算的是在整个空间中平均减少了多少不确定性，因此会把这类远距离混淆考虑进去。下一篇的解码图会把这种歧义直接画出来。

<div id="bits-and-error"></div>
<div id="dubuis-binary-expression"></div>
<div id="discrete-and-continuous"></div>

Dubuis 等考察核周期 14 开始后 38–48 分钟、胚胎前后轴中间 80% 的区域。四种蛋白的连续读数联合提供约 **4.1 bits**（直接估计 $4.1\pm0.23$ bits，按局部误差近似估计 $4.14\pm0.05$ bits），多数分析位置上的局部误差约为胚胎全长的 **1%**。把同一组读数各自阈值化，即使调整阈值尽可能保留信息，联合信息也降至 $2.92\pm0.03$ bits。连续浓度中间值因此是位置编码的一部分。4.1 bits 衡量的是给定分析范围、时期和位置先验后的统计信息。要判断核身份能否逐个区分，需要再检查核间距和错误分布。要判断下游能读出多少，则需要用独立的条纹数据做检验。 [Dubuis 等，2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3799327/)

![Dubuis 等比较单基因及多基因联合读取推得的前后轴局部位置误差。](figures/dubuis_2013_fig04.png)

*多个基因怎样互补。* A 先把固定位置上的 Hb 浓度波动投影到空间轴。比较陡坡和平台，同样的浓度涨落在平台对应更宽的位置区间。B 沿 AP 轴给出单读 Hb 的误差。C 从浅到深依次是 Hb、Hb+Kr、Hb+Kr+Gt、四基因（再加 Kni）。沿粉红曲线找一个误差峰，再看同一位置上灰线和黑线。黑线在所分析的中央 80% 大部分区段接近 $0.01L$，样本取自核周期 14 的 38–48 分钟。互信息还要处理整个区间里的远距离混淆。 [Dubuis 等，2013，图 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC3799327/#fig04)

### 如果每个基因只报告开或关 {#read-binary-encoding}

![Dubuis 等比较四种 gap 基因二值化后的空间表达与联合位置信息。](figures/dubuis_2013_fig05.png)

跟踪同一位置上的四个开关值，比较哪几段空间被映成同一个组合。阈值经过优化后，二值编码的联合信息仍只有 $2.92\pm0.03$ bits，相比同一发育时期与分析区间的连续读数，损失约 1.2 bits。报告完整表达量会保留域内的斜率以及中间浓度。 [Dubuis、Tkačik、Wieschaus、Gregor 与 Bialek，PNAS 110，16301–16308（2013），图 5](https://tglab.princeton.edu/wp-content/uploads/2013/09/dubuis+al_13b.pdf#page=6)

**已经解决。** 浓度采样的估算给出了单靶点精度的物理参照。四种 gap 蛋白在所考察区间里联合提供约 4.1 bits 的位置信息。

**仍待解决。** 即使这些读数在统计上足够精确，[真实的 pair-rule 条纹能否由它们预测](04_optimal_decoding.md)？突变胚胎为这个问题提供了独立检验。

## 补充推导 {#technical-appendices}

<details>
<summary>展开 Fisher 信息、互信息和时间平均的推导</summary>

### 附录 A · 从局部线性模型得到 Fisher 信息 {#appendix-a}

<div id="local-error-derivation"></div>
<div id="a2-固定协方差时的最优局部线性读出"></div>

在参考位置 $x_0$ 附近设 $\mathbf G=\boldsymbol\mu(x_0)+\mathbf v\,\delta x+\boldsymbol\eta$，$\boldsymbol\eta$ 均值为零、协方差为 $C$。线性估计 $\widehat{\delta x}=\mathbf w^{\mathsf T}[\mathbf G-\boldsymbol\mu(x_0)]$ 要局部无偏，就要求 $\mathbf w^{\mathsf T}\mathbf v=1$。在此约束下最小化方差 $\mathbf w^{\mathsf T}C\mathbf w$，给出

$$
\mathbf w_*=\frac{C^{-1}\mathbf v}{\mathbf v^{\mathsf T}C^{-1}\mathbf v},
\qquad
\operatorname{Var}(\widehat{\delta x})=
\frac{1}{\mathbf v^{\mathsf T}C^{-1}\mathbf v}.
$$

若噪声相互独立，精度（方差的倒数）便是各蛋白斜率平方除以噪声方差之和。单一读数时，这退化为 $\sigma_c/|\bar c'|$ 给出的位置标准差。

<div id="general-fisher"></div>
<div id="a3-高斯协方差变化时的附加项"></div>

一般地，$J(x)=\mathbb E_{\mathbf G\mid x}[(\partial_x\ln p(\mathbf G\mid x))^2]$。在常规正则条件下，Cramér–Rao 界给出局部无偏估计的方差下界 $1/J(x)$。对高斯读数，似然对数由 $\ln\det C$ 和残差的二次型组成。同时对 $\boldsymbol\mu(x)$ 与 $C(x)$ 求导，再对高斯涨落求均方，得到

$$
J(x)=\boldsymbol\mu'^{\mathsf T}C^{-1}\boldsymbol\mu'
      +\tfrac12\operatorname{tr}\!\left(C^{-1}C' C^{-1}C'\right).
$$

第二项表示噪声形状本身随位置变化时也携带信息。Fisher 信息描述的是局部可区分程度，解码仍需处理远距离歧义。

<div id="a1-poisson-计数的精确-fisher-information"></div>

若分子计数 $N$ 服从 Poisson 分布，均值为 $m(x)$，其对数似然对位置的导数为 $(N/m-1)m'$。利用 $\operatorname{Var}(N)=m$ 可直接算得 $J=(m')^2/m$。当 $m=m_0e^{-x/\lambda}$，便有 $J=m/\lambda^2$。零计数在这个模型中仍会出现，这时对 $\ln N$ 的直接反演失效，有限区间的后验仍然有定义。

<div id="a4-共同波动与位置混淆"></div>

若两种蛋白具有相同方差 $\sigma^2$，相关系数为 $\rho$，对于信号方向 $(v,v)$ 和 $(v,-v)$，均值项分别为 $2v^2/[\sigma^2(1+\rho)]$ 和 $2v^2/[\sigma^2(1-\rho)]$。正相关沿同向改变放大了噪声，却减小了反向改变中的噪声。

### 附录 B · 把位置误差和 bits 接起来 {#appendix-b}

<div id="b1-小噪声公式中的几何平均"></div>
<div id="b2-一般先验与不同的优化问题"></div>

设位置先验在宽度 $W$ 上均匀，后验远离边界、近似为单峰高斯，而且宽度在局部平滑变化。此时高斯后验的微分熵为 $\log_2(\sqrt{2\pi e}\,\sigma_x)$，对观测的平均可近似换成对真实位置的平均。令 $\sigma_{x,\mathrm{geo}}$ 为这些标准差的几何平均，得到

$$
I(X;\mathbf G)\simeq
\left\langle\log_2\frac{W}{\sqrt{2\pi e}\,\sigma_x(x)}\right\rangle_x
=\log_2\frac{W}{\sqrt{2\pi e}\,\sigma_{x,\mathrm{geo}}}.
$$

以 $W=0.8L$、$\sigma_{x,\mathrm{geo}}=0.01L$ 为例，估计约为 4.28 bits。宽度、后验形状和先验都会影响这个换算。几何平均也可能掩盖少量局部误差很大的区域。

<div id="b3-核位置离散化不会改变推断问题的定义"></div>
<div id="b4-从实验样本估计信息时需要控制什么"></div>

若目标是辨认 $N$ 个等概率的离散位置，先验熵为 $\log_2 N$，满信息意味着后验能无误地指出身份。连续位置和有噪声的离散读数都可用同一个似然框架处理。实验估计时要固定分析范围和发育时段，并评估有限样本、分箱或高斯近似对信息估计的影响。 [Tkačik 等，2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4286692/)

### 附录 C · 有限时间内的噪声平均 {#appendix-c}

若 $g(t)$ 在所考察窗口内平稳，涨落自协方差为 $C_g(s)$，长度 $T$ 的时间平均是 $\bar g_T=T^{-1}\int_0^Tg(t)\,dt$。将方差写成两个时刻的协方差积分，按时间差 $s$ 合并各项，可得

$$
\operatorname{Var}(\bar g_T)
=\frac{2}{T^2}\int_0^T (T-s)C_g(s)\,ds .
$$

若 $C_g(s)=\sigma_g^2 e^{-|s|/\tau_c}$，当 $T\gg\tau_c$ 时，方差近似为 $2\sigma_g^2\tau_c/T$。若 $T\ll\tau_c$，在窗口内几乎只测到同一次涨落，方差接近 $\sigma_g^2$。协方差中若有一个恒定分量，它对平均方差的贡献始终等于该分量。

### 附录 D · 信息量和新增读数 {#information-theory-appendix}

<div id="e1-从联合分布推出互信息"></div>
<div id="e2-kl-divergence-与平均后验更新"></div>
<div id="e4-离散熵与微分熵的单位问题"></div>

将贝叶斯公式代入互信息的定义，可以把 $I(X;\mathbf G)$ 写成后验 $p(x\mid\mathbf g)$ 相对先验 $p(x)$ 的 KL 散度，再对 $\mathbf g$ 取平均。对离散位置，它等于 $H(X)-H(X\mid\mathbf G)$。对连续位置，两个微分熵分别依赖坐标单位，互信息取二者的差，使用相同单位时换元项抵消。

<div id="noisy-channel-example"></div>
<div id="information-budget"></div>

例如选四个等概率的位置，读数只报告前、后半区，且以 10% 的概率把半区读反。若报告前半区，四个位置的后验概率为 $(0.45,0.45,0.05,0.05)$。条件熵约为 $1.469$ bits，互信息约为 $0.531$ bits。二值读数自身的熵为 1 bit，只有一部分变化和位置有关。

<div id="e3-fisher-信息为什么只描述局部"></div>
<div id="conditional-information"></div>
<div id="e5-条件互信息增加读数与下游处理"></div>
<div id="channel-capacity"></div>

对已有读数 $\mathbf G$ 和新增读数 $Z$，有 $I(X;\mathbf G,Z)=I(X;\mathbf G)+I(X;Z\mid\mathbf G)$。新增读数若在给定 $\mathbf G$ 后与位置条件独立，就没有额外贡献。与固定位置先验下的互信息不同，信道容量还要对允许的先验取最大值。局部 Fisher 信息则只比较相邻分布，对远处位置的混淆仍需查看后验。

</details>
