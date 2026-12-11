# 为什么果蝇用这套 gap 基因网络编码位置？
## 编码端的最优性 · 信息最大化与分节任务

四种 gap 蛋白协同编码位置的精度接近胚胎全长的 1%。这个数字有一个容易被忽略的前提：实验测到的四种蛋白具有各不相同、相互重叠的表达域，表达涨落也有特定的协方差。在前后轴的一些地方，一个基因几乎不变，另一个正好在陡变。**这样的表达分工是发育任务所要求的吗？** 要判断最优性，先要问哪些可行的网络有资格参与比较。

## 编码网络本身能从信息目标推出来吗？ {#network-optimization}

<div id="optimal-encoding"></div>
<div id="why-networks"></div>
<div id="objective-and-constraints"></div>
<div id="sokolowski-2025"></div>
<div id="network-components"></div>
<div id="mean-versus-worst"></div>

Petkova 给定实际表达后比较怎样读取。Sokolowski 等改变的是生成表达的调控参数 $\theta$。在模型里，母源场有实测约束，核分裂和读出时间限定了表达能积累多久，测得的 RNA 与蛋白用量限定了可利用的分子资源，产生、去除和交换带来的随机涨落也进入模型。对每个候选网络，可在读出时刻 $T$ 计算 $p_\theta(\mathbf G(T)\mid X)$，再问哪套参数能使统计编码最精确。

$$
\theta^*=\underset{\theta\in\Theta}{\arg\max}\ I_\theta(X;\mathbf G(T)).
$$

$\Theta$ 是满足模型与资源约束的可行参数集合。最大化互信息会同时奖励区分位置的均值差异与较小的混淆概率。分子资源有限使这些量产生制约。在一个区段给某种蛋白分配更多分子，可能使它的读数更可靠，但也减少了可用于其他区段或其他基因的资源。选定读出时刻还意味着网络要在此之前形成可用表达。 [Sokolowski 等，2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC11725783/)

顺着目标函数走一遍。先规定网络能够使用的母源场、基因数、资源和发育时间。然后为候选参数计算每个位置的平均表达与涨落，再把得到的条件分布换算成位置互信息。优化器反复修改可调参数，并以这个分数比较候选网络。最后用实验检验优化时未直接拟合的表达图案和波动。拿掉一种基因的对照重新走完这条流程，相当于问三基因架构在同一预算下还能获得什么性能。 [Sokolowski 等，2025，图 1、2、4](https://pmc.ncbi.nlm.nih.gov/articles/PMC11725783/)

### 用表达数据和备选网络检验最优性 {#optimization-tests}

第一组比较固定已测约束，优化调控参数，随后对照实测的表达图案、噪声和已知调控关系。一个接近野生型的解达到约 4.2 bits。它给出了从功能目标推回网络结构的具体例子；了解真实网络的演化还需要区分多个高信息解，以及历史上哪些变异实际可达。 [Sokolowski 等，2025，图 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC11725783/#fig02)

![Sokolowski 等比较优化模型与实测的四个 gap 基因表达剖面、波动及核间位置编码。](figures/sokolowski_2025_fig02.jpg)

*同一套优化结果要和多类测量比较。* 从 A 的横轴沿优化步数向右走，对照编号 ①–⑤。靠前的解中，多数曲线接近水平；继续迭代后出现重叠的表达域。⑤ 对应 B 左边的具体解，右边才是实测表达。接着看 C，横轴是实测值，纵轴是优化网络的输出。表达均值和波动分别拿来检验，看它们是否沿对角线排列。E 在上方逐位置给出估计误差，在下方用解码图展示读数容易混淆的位置。 [Sokolowski 等，2025，图 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC11725783/#fig02) · [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/)

第二组比较改变网络允许使用的基因数，再用相同的总分子预算重新优化。即使三基因与四基因网络的总信息相近，三基因解在个别区段的局部误差仍可能达到胚胎长度的 5%–10% 或更高。若下游有条纹刚好落在这些区段，总 bits 会漏掉对该条纹很重要的精度缺口。 [Sokolowski 等，2025，图 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC11725783/#fig04)

![Sokolowski 等比较在给定资源下改变基因数、母源输入和调控方式得到的最优网络。](figures/sokolowski_2025_fig04.jpg)

### 怎样读这张图 {#read-network-comparison}

在 A 的主图比较相同分子预算下各基因数的互信息。横轴是图案变化率，纵轴是 bits。接着看插图，横轴换成基因数，白方块记录位置误差的中位数，色条给出沿轴位置误差的 10% 至 90% 分位范围。由三基因增加到四基因主要压低误差分布的高端，中位数变化较小。若要判断某条边界会受多大影响，还需像图 2E 那样沿 AP 轴逐点查看误差，再对照目标边界所在的位置。这项比较解释了为什么总 bits 接近的网络，在具体的分节任务上仍可能有明显的性能差距。 [Sokolowski 等，2025，图 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC11725783/#fig04)

## 综合 · 发育真正要优化什么？ {#synthesis}

如果胚胎的任务是建立正确的条纹或副体节边界，可以给错误的图案定义一个损失 $\mathcal L(Y,\hat Y)$。这里 $Y$ 是目标分节结果，$\hat Y$ 是用允许的调控读出从实际分子状态生成的图案。若漏掉一条条纹的代价很大、整排条纹共同略微偏移的代价较小，误差的权重就和最大化绝对位置的互信息不同。对应的优化目标会是

$$
\underset{\theta\in\Theta}{\min}\ \mathbb E_\theta[\mathcal L(Y,\hat Y)] .
$$

一个离散例子可以看出差别。设八个位置等概率，前后各四个位置，任务只是识别所在的半区。一个编码能准确指出位置在各自半区中的序号，给出 2 bits，却因为无法区分是哪个半区，对这项二分类任务仍只有 50% 的正确率。另一个编码只报告前后半区，只有 1 bit，却能作出完全正确的选择。对果蝇来说，条纹边界的空间误差、条纹次序和整体偏移也可能分别有不同的发育代价。

![两个示意网络具有相同的小噪声信息近似，却在前后轴上呈现不同的误差分布。](figures/06_average_and_defects.svg)

*优化目标决定哪些位置误差最重要。* 在这个示意里，两个误差分布有相同的几何平均，但局部最大的误差不同。若某个分节决策恰好发生在误差峰附近，两套编码对该任务的价值会相差很大。

### 用四个量读定位实验 {#concepts}

| 概念 | 对应的问题 | 在这个专题中的用法 |
| --- | --- | --- |
| 信息量（information） | 读到信号后，平均减少了多少位置不确定性？ | 用整个分析区间的互信息比较单基因、联合读数及新增邻域读数。 |
| 精密度（precision） | 在同一位置和条件下重复读出，随机误差有多大？ | 看局部后验宽度、位置估计的散布或同一条纹的跨胚胎变异。 |
| 准确度（accuracy） | 读出的坐标与真实位置有多接近？ | 将突变体的预测坐标与独立实测峰位比较。 |
| 鲁棒性（robustness） | 改变母源剂量、发育时间或网络参数后，哪些图案特征能够维持？ | 比较干预前后的边界位置、空间顺序或条纹数量。 |

可以用同一组可实测的发育输出比较一系列机制：先看单核当前状态已经能预测哪些条纹，再考察给定当前状态后，过去输入或邻域读数是否能提高对独立扰动的预测。若只有一个局部边界变得更准确，要看被改进的精度是否是发育任务真正依赖的。位置在这里是一项受时间、分子资源和相关涨落制约的发育资源。

**已经解决。** 在给定分子预算与发育时间的模型里，信息最大化可以产生多方面接近实测的 gap 网络，也能解释为什么需要检查全轴上最不精确的区段。

**仍待解决。** 让图案可靠形成所需的最小物理信息处理机制是什么？要回答它，需要知道在哪些发育决策中绝对位置最重要，哪些依赖相对顺序，以及这些决策实际能读取哪些分子变量。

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

### 反应如何决定表达协方差 {#appendix-d}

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
