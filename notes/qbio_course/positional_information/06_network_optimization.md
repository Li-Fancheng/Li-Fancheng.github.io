# 位置的信息还藏在邻域里吗？
## 2024–2026 · 空间关联、邻域解码与编码网络优化

前一篇把一个核的快照扩成它的时间记录。本篇改变的是空间范围。除了本核读数，邻近的核也提供表达信号。与这个读出问题并行，另一个方向从编码端出发，问发育时间和分子资源怎样塑造一套可靠的位置编码。

## 单核准确到 1%，为什么还会弄错空间顺序？ {#collective-encoding}

### 单核绝对位置与集体空间顺序 {#spatial-correlation}

两个相邻核的位置估计若一起向前偏移，单核的绝对位置都有误差，二者的间距和顺序却可能保持正确。若两个位置误差的方差同为 $\sigma^2$、相关系数为 $\rho$，相对位置的误差方差就是 $2\sigma^2(1-\rho)$。这说明**集体共同移动**和**邻核互相错序**对应不同的噪声模式。

若前后轴有约 90 排核，给各排赋予唯一的离散身份，需要的信息约为 $\log_2 90\simeq6.5$ bits。典型的单核定位误差和一排核的间距接近，在独立误差模型中，相邻位置会有相当的概率被读反。McGough 等让这些误差在空间上相关，发现即使单个位置的误差大小保持相同，整组位置的顺序仍能显著改善。他们测量多个 pair-rule 基因的条纹偏差，发现邻近条纹的位置误差相关，而相关性随间距衰减。论文把这组观测与理论模型所要求的相关长度进行比较。该证据指向整组位置的联合可靠性。 [McGough 等，2024](https://journals.aps.org/prxlife/abstract/10.1103/PRXLife.2.013016)

## 给解码器加入邻域，能多知道多少？ {#neighborhood-decoding}

把本核的表达记为 $\mathbf G_0$、邻近位置的表达记为 $\mathbf G_{\rm n}$，邻域提供的增量就是条件互信息 $I(X;\mathbf G_{\rm n}\mid\mathbf G_0)$。比较时要保持**同一个定位目标**。例如本核位于表达峰顶时，信号对位置的变化很弱。若能比较前、后邻核的读数，就可能借助局部斜率区分峰的两侧。若相邻读数只重复了本核已有的线索，增加读数带来的收益则很小。

Erez、Friedman 与 Nitzan 给解码器同时提供本核与相邻位置的表达。在所分析的果蝇数据中，邻域解码提高了位置和下游图案的预测表现，在突变背景中也能降低预测的变异。这样就把 McGough 等关于集体误差结构的问题，推进到了对单个位置读出的预测比较。接下来可以让本核的读数保持近似相同，再观察邻域差异会不会带来可重复的下游表达变化。哪个空间范围足够、哪些物理过程传递了线索，仍需机制检验。 [Erez 等，2026](https://link.springer.com/article/10.1038/s44320-026-00211-y)

## 编码网络本身能从信息目标推出来吗？ {#network-optimization}

<div id="optimal-encoding"></div>
<div id="why-networks"></div>
<div id="objective-and-constraints"></div>
<div id="sokolowski-2025"></div>
<div id="network-components"></div>
<div id="mean-versus-worst"></div>

Petkova 从已有的 gap 图案出发优化读取。Sokolowski 等则提出编码端的问题。若母源输入、发育时序和总分子资源受限，选择使 $I(X;\mathbf G)$ 较大的 gap 调控参数，会出现怎样的网络？他们找到了在平均表达、噪声、发育动力学和部分调控关系上接近野生型的解。在模型中，三种 gap 基因可以达到较高的总信息，但某些区段仍有明显的定位薄弱点，第四种基因可改善这些局部误差。信息最大化提供了可与数据比较的候选功能原则。已有网络的演化史和唯一性仍需各自的证据。 [Sokolowski 等，2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC11725783/)

这里值得分开看两组比较。第一组固定已测的母源输入、分子用量等约束，优化调控参数，随后对照独立测得的表达图案和变异。一个接近野生型的解达到约 4.2 bits。第二组改变网络允许使用的基因数，再用相同的总分子预算重新优化。即使三基因与四基因网络的总信息相近，三基因解在个别区段的局部误差仍可能达到胚胎长度的 5%–10% 或更高。若下游有条纹落在这些区段，只看总 bits 就会漏掉最影响这条条纹的误差。 [Sokolowski 等，2025，图 2 与图 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC11725783/)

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

单个单调读数 $\bar g(x)$ 的取值范围固定，噪声方差恒定、足够小，位置先验均匀。代入[局部误差与互信息的关系](03_joint_decoding.md#appendix-b)，最大化互信息相当于最大化 $\langle\ln|\bar g'|\rangle_x$。固定动态范围即固定 $\langle|\bar g'|\rangle_x$，由 Jensen 不等式可知，常斜率达到最大值。若局部噪声由浓度决定，即 $\sigma_g=\sigma_g(\bar g)$，可改用噪声加权的响应坐标 $u(g)=\int^g dg'/\sigma_g(g')$。在同样的近似下，最优曲线在 $u$ 中是直线。真实网络的多输入、分子预算、状态相关噪声和有限发育时间都要进入模型。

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
