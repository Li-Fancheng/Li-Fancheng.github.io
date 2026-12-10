# 位置还编码在表达历史和邻域里吗？
## 从移动的 pair-rule 条纹到历史依赖、空间关联与编码网络优化

同一个野生型解码器能够用各时刻的 gap 蛋白快照预测若干条纹的移动。但胚胎形成一个条纹需要时间，各核也共享一个空间环境。如果只给解码器一个核的当前读数，我们会漏掉哪些线索？漏掉的线索又有哪些能被胚胎实际使用？

## 5. 当下的表达状态是否已经足够？（2017 至今） {#temporal-coding}

### 动态输入能改变分节图案 {#dynamic-pair-rule}

Clark 在 pair-rule 网络模型中比较了固定的输入空间图案与随时间移动的 gap 输入。动态输入改变了各核依次接触不同调控因子的顺序，使模型重现了后续 pair-rule 基因的时空表达关系和分节图案。Lim 等随后用活体成像跟踪内源 *eve* 与 *ftz* 的转录，发现两组条纹均系统性向前移动，移动的速度和幅度有所不同。前者给出一种有动态输入的机制，后者直接观察到条纹自身的动态。 [Clark，2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5633203/) · [Lim 等，2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6099890/)

### 怎样区分状态编码与轨迹编码？ {#state-versus-trajectory}

<div id="readout-time"></div>
<div id="limits-and-predictions"></div>

定义 $Y(T)$ 为同一发育阶段 $T$ 的下游表达状态，$\mathbf g$ 为给定的上游输入集合。两类假设分别着眼于输入快照和完整历史。

$$
\begin{aligned}
\text{状态读出（state coding）}\qquad
Y(T)&=f_T(\mathbf g(T)),\\
\text{轨迹读出（trajectory coding）}\qquad
Y(T)&=\mathcal F_T[\mathbf g(0:T)] .
\end{aligned}
$$

固定的瞬时规则也可以随输入产生移动的条纹。只要 $\mathbf g(T)$ 在变，$f_T$ 给出的条纹就可能跟着移动。反过来，当前的蛋白浓度已经积累了先前转录的影响，因此说“快照足够”时，要明确观察的是哪一组变量以及哪一级调控。这里关心的是，**给定当前输入和发育阶段，输入历史还能否为下游输出提供独立的解释力**。

<div id="testable-predictions"></div>

一个可区分两类读出的检验是比较同一位置和阶段、当前上游浓度相近、此前输入历史不同的核。如果在控制其他当前输入后，下游的转录概率或条纹位置仍随历史系统变化，当前测量的输入状态就不足以预测输出。进而可以检验是否有蛋白、转录状态等较慢的变量保存了这段历史。

Huang 等通过短暂或较长时间抑制 Bicoid 的转录活性，发现不同靶基因和前部结构对 Bicoid 活性的时段和持续时间有不同需求。这为**母源输入如何被时间性地解释**提供了扰动证据。进一步判断 gap 蛋白快照之外的历史是否被 pair-rule 层利用，需要在这一级比较当前输入相近的不同历史。 [Huang 等，2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5515579/)

把 Clark 与 Petkova 放在一起读。Clark 比较同一个动力学模型在固定与动态输入下的结果。Petkova 将同一个快照解码器用于随时间变化的输入，看它能否预测真实条纹。两项结果可以同时成立。时间可能对生成正确的输入至关重要，给定时刻的输入仍可能足以预测不少输出特征。 [Clark，2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5633203/) · [Petkova 等，2019，图 6](https://tglab.princeton.edu/wp-content/uploads/2013/03/Petkovaal_2019.pdf#page=9)

## 6. 读出单位从一个核扩展到邻域（2024–2026） {#collective-encoding}

### 单核绝对位置与集体空间顺序 {#spatial-correlation}

两个相邻核的位置估计若一起向前偏移，单核的绝对位置都有误差，二者的间距和顺序却可能保持正确。若两个位置误差的方差同为 $\sigma^2$、相关系数为 $\rho$，相对位置的误差方差就是 $2\sigma^2(1-\rho)$。这说明**集体共同移动**和**邻核互相错序**对应不同的噪声模式。

McGough 等将单核信息与唯一指认每个位置所需的信息比较，并用理论模型和空间数据分析显示，足够长程的相关误差可以弥补集体图案中的信息缺口。这里的结论指向一整组位置估计的联合可靠性。 [McGough 等，2024](https://journals.aps.org/prxlife/abstract/10.1103/PRXLife.2.013016)

Erez、Friedman 与 Nitzan 给解码器同时提供本核与相邻位置的表达，检验邻域读数是否还能提高定位和下游图案预测。在所分析的果蝇数据中，邻域解码优于逐核独立解码。这说明邻域读数包含单核读数之外的预测线索。进一步的问题是，实际发育中哪些物理过程能让下游反应得到这部分线索，以及它们能利用多大范围的邻域。 [Erez 等，2026](https://link.springer.com/article/10.1038/s44320-026-00211-y)

### 编码网络本身能从信息目标推出来吗？ {#network-optimization}

<div id="optimal-encoding"></div>
<div id="why-networks"></div>
<div id="objective-and-constraints"></div>
<div id="sokolowski-2025"></div>
<div id="network-components"></div>
<div id="mean-versus-worst"></div>

Petkova 从已有的 gap 图案出发优化读取。Sokolowski 等则提出编码端的问题。若母源输入、发育时序和总分子资源受限，选择使 $I(X;\mathbf G)$ 较大的 gap 调控参数，会出现怎样的网络？他们找到了在平均表达、噪声、发育动力学和部分调控关系上接近野生型的解。在模型中，三种 gap 基因可以达到较高的总信息，但某些区段仍有明显的定位薄弱点，第四种基因可改善这些局部误差。信息最大化提供了可与数据比较的候选功能原则。已有网络的演化史和唯一性仍需各自的证据。 [Sokolowski 等，2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC11725783/)

![Sokolowski 等比较在给定资源下改变基因数、母源输入和调控方式得到的最优网络。](figures/sokolowski_2025_fig04.jpg)

*总信息相近时，误差的空间分布仍可能不同。* 原图 A 比较相同总资源下不同基因数的优化结果，插图给出局部位置误差随空间变化的程度。 [Sokolowski 等，2025，图 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC11725783/#fig04)

## 用四个量读定位实验 {#concepts}

| 概念 | 对应的问题 | 在这个专题中的用法 |
| --- | --- | --- |
| 信息量（information） | 读到信号后，平均减少了多少位置不确定性？ | 用整个分析区间的互信息比较单基因、联合读数及新增邻域读数。 |
| 精度（precision） | 在同一位置和条件下重复读出，随机误差有多大？ | 看局部后验宽度、位置估计的散布或同一条纹的跨胚胎变异。 |
| 鲁棒性（robustness） | 改变母源剂量、发育时间或网络参数后，哪些图案特征能够维持？ | 比较干预前后的边界位置、空间顺序或条纹数量。 |
| 解码（decoding） | 下游如何把分子读数变成特定的表达选择？ | 用固定规则预测独立数据，再用时间或空间扰动识别读取机制。 |

阈值模型解释了边界可以怎样形成。动态模型追问供下游读取的图案怎样随时间建立。统计推断进一步把均值之外的涨落变成可检验的预测。时空研究沿着同一个问题往前走。**这个核的当前读数在什么条件下已经足够？什么时候还需要知道它的过去、邻域或二者的关系？** 回答时要先指定定位任务，再说明可以观察哪些变量，以及用什么干预检验它们实际参与读出。

## 核心文献阅读路线 {#references}

| 顺序 | 文献 | 阅读时追问 |
| --- | --- | --- |
| 1 | [Tkačik 与 Gregor，2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC7875500/) | 先建立图景。怎样把 Wolpert 的位置信息概念变成可测量的统计量？ |
| 2 | [Wolpert，1969](https://pubmed.ncbi.nlm.nih.gov/4390734/) | 位置指定与命运解释怎样分成两个问题？ |
| 3 | [Driever 与 Nüsslein-Volhard，1988](https://pubmed.ncbi.nlm.nih.gov/3383245/) | 改变 Bicoid 剂量后，哪些结果支持浓度依赖的位置指定？ |
| 4 | [Jaeger 等，2004](https://pubmed.ncbi.nlm.nih.gov/15254541/) | 固定阈值解释不了哪一类移动？交叉抑制怎样补上这一环？ |
| 5 | [Gregor 等，2007](https://pmc.ncbi.nlm.nih.gov/articles/PMC2253670/) | 为什么相邻核的浓度差要与分子采样噪声放在一起比较？ |
| 6 | [Dubuis 等，2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3799327/) | 怎样由均值、协方差和位置先验分别估计局部误差与全局互信息？ |
| 7 | [Petkova 等，2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6526179/) | 哪些量来自野生型训练，哪些条纹是独立预测？ |
| 8 | [Clark，2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5633203/) | 固定与移动的 gap 图案输入，为什么会产生不同的分节结果？ |
| 9 | [Sokolowski 等，2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC11725783/) | 约束分子资源后，最大化位置互信息能预测哪些网络特征？ |

快速路线是综述 → Gregor → Dubuis → Petkova → Clark。前三篇原始研究依次提出测量极限、联合表达的定位能力与下游读出的预测检验。把 Clark 接在后面，可以具体比较动态输入与瞬时读出各自解释的现象。

## 补充推导 {#network-appendices}

<details>
<summary>展开信息目标、反应噪声与时序误差</summary>

### 一个可解的编码优化例子 {#linear-optimum}

<div id="noise-weighted-range"></div>

单个单调读数 $\bar g(x)$ 的取值范围固定，噪声方差恒定、足够小，位置先验均匀。代入[局部误差与互信息的关系](02_joint_decoding.md#appendix-b)，最大化互信息相当于最大化 $\langle\ln|\bar g'|\rangle_x$。固定动态范围即固定 $\langle|\bar g'|\rangle_x$，由 Jensen 不等式可知，常斜率达到最大值。若局部噪声由浓度决定，即 $\sigma_g=\sigma_g(\bar g)$，可改用噪声加权的响应坐标 $u(g)=\int^g dg'/\sigma_g(g')$。在同样的近似下，最优曲线在 $u$ 中是直线。真实网络的多输入、分子预算、状态相关噪声和有限发育时间都要进入模型。

### 附录 D · 反应如何决定表达协方差 {#appendix-d}

<div id="stochastic-network"></div>
<div id="linear-noise"></div>
<div id="d1-从分子反应得到噪声强度"></div>
<div id="d2-均值与协方差的线性噪声演化"></div>

对于发生率为 $a_r(\mathbf y)$、状态增量为 $\boldsymbol\nu_r$ 的反应 $r$，漂移为 $\mathbf F=\sum_r\boldsymbol\nu_r a_r$，瞬时噪声协方差率为 $Q=\sum_r a_r\boldsymbol\nu_r\boldsymbol\nu_r^{\mathsf T}$。将涨落在确定性轨迹附近线性化，记漂移的雅可比矩阵为 $A=\partial\mathbf F/\partial\mathbf y$，便有

$$
\dot C=AC+CA^{\mathsf T}+Q.
$$

前两项描述调控和扩散怎样改变既有涨落，$Q$ 描述持续注入的反应噪声。一个分子由核 $i$ 附近迁到核 $j$ 附近时，在两处分别产生 $-1$ 和 $+1$ 的增量，因此单次迁移也对核间噪声协方差有贡献。线性噪声近似用于均值轨迹附近的小涨落。

<div id="d3-多输入调控函数的一种参数化"></div>

如果要搜索一类有效调控网络，可以把产生率写为 $r_i=r_{i,\max}/(1+e^{-u_i})$，令 $u_i=b_i+\sum_j H_{ij}\ln(1+g_j/K_{ij})$。这里正、负 $H_{ij}$ 分别表示激活和抑制，母源输入可用类似项纳入。参数范围和噪声模型共同定义了优化允许比较的网络族。

<div id="time-noise-covariance"></div>

若分期存在小的独立误差 $\delta t$，其方差为 $\sigma_t^2$，则 $\delta\mathbf g\simeq(\partial_t\boldsymbol\mu)\delta t$ 会额外贡献 $C_{\mathrm{time}}\simeq \sigma_t^2(\partial_t\boldsymbol\mu)(\partial_t\boldsymbol\mu)^{\mathsf T}$。当时间变化方向与空间曲线切向接近，阶段误差就尤其容易被解码成位置误差。

</details>
