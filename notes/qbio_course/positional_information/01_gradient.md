# 果蝇胚胎怎样建立空间坐标？
## 从 Bicoid 浓度梯度、固定阈值到 gap 基因表达域的移动

<div id="main-lecture"></div>
<div id="biological-start"></div>

早期果蝇胚胎沿前后轴形成整齐的分节预图案。最初参与这件事的是共享细胞质、尚未各自被细胞膜包围的核。各处的核拥有同一套基因，却会在不同位置启动不同的转录程序。**母源信号怎样打破空间对称性？这种粗略的分子坐标怎样变得可靠，又怎样被读成离散、排列有序的表达条纹？**

用 $x$ 表示从前端起算的距离，用 $L$ 表示胚胎长度。实验中常用 $x/L$ 对齐不同长度的胚胎。这里能直接比较的输出是基因表达区域与分节条纹。它们为后续分节和命运分化提供定位线索。

## 1. 一条浓度曲线怎样指定边界？（1969–1992） {#gradient}

<div id="french-flag"></div>

Wolpert 把问题分成两步。**编码**使局部信号 $c$ 随位置 $x$ 变化，**解码**让相同的调控规则 $f$ 将不同信号转换成不同响应 $Y$。French flag model 用两个阈值将连续曲线分成三种状态。每个核只需接触本地信号、作出本地响应，整个胚胎就能出现有序分区。 [Wolpert，1969](https://pubmed.ncbi.nlm.nih.gov/4390734/)

$$
x \xrightarrow{\text{encoding}} c(x)
   \xrightarrow{f\;(\text{decoding})} Y .
$$

![French flag 模型中，两个阈值把连续浓度梯度划分成三个区域，读数波动使边界附近的状态选择变得不确定。](figures/00_french_flag.svg)

*French flag 模型示意。* A、B 分别给出连续梯度和它指定的三个状态。C 加入读数波动，同一位置重复测量可能落在阈值两侧。

### Bicoid 提供了可以扰动的母源信号 {#source-diffusion-degradation}

<div id="bicoid-system"></div>
<div id="experimental-bicoid"></div>

母源 *bcd* mRNA 在胚胎前端富集，产生的 Bicoid 蛋白（Bcd）在前端浓度较高，沿前后轴递减。1980 年的遗传筛选确立了 gap、pair-rule 和 segment-polarity 等分节表型层级。1988 年，Driever 和 Nüsslein-Volhard 测得 Bicoid 梯度，并利用母源剂量改变表明，Bicoid 浓度与前部结构的指定存在因果联系。Bicoid 是前端输入，完整的前后轴图案还依赖其他母源输入和合子基因调控。 [Nüsslein-Volhard 与 Wieschaus，1980](https://www.nature.com/articles/287795a0) · [Driever 与 Nüsslein-Volhard，梯度测量，1988](https://pubmed.ncbi.nlm.nih.gov/3383244/) · [剂量实验，1988](https://pubmed.ncbi.nlm.nih.gov/3383245/)

![Bicoid 的前后轴浓度梯度及早期 hunchback 前部转录区域。](figures/lucas_2018_fig01.png)

*从连续输入到表达区域。* 左图示意前高后低的 Bicoid，右图用活跃转录的核展示早期 *hunchback*（*hb*）的空间响应。 [Lucas 等，2018，图 1](https://journals.plos.org/plosgenetics/article?id=10.1371/journal.pgen.1007676)

可以用一个扩散—降解模型估计梯度的尺度。在前端持续供给、远端近似无限的区域，设扩散系数为 $D$、一阶降解率为 $k$，则源外满足

$$
\partial_t c = D\,\partial_x^2 c-kc .
$$

稳态满足 $D c''=kc$。在远端有界且趋于零的条件下，保留衰减解 $c(x)=c_0e^{-x/\lambda}$，其中 $\lambda=\sqrt{D/k}$。增大扩散系数使梯度延伸得更远，增大降解率使梯度缩短。指数形状只约束 $D/k$。要区分梯度形成机制，还需独立的动态观测，例如蛋白质年龄随位置的分布。 [Durrieu 等，2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6121778/)

### 阈值读出给出边界及其剂量响应 {#threshold-variability}

<div id="precision-robustness-scaling"></div>

若目标在 $c>K$ 时开启，且阈值的交点落在胚胎内，令 $c(x^*)=K$ 就得到

$$
x^*=\lambda\ln\frac{c_0}{K}.
$$

保持 $K$ 与 $\lambda$ 固定，把梯度振幅变为 $a c_0$，边界向后移动 $\lambda\ln a$（$a>1$）。这个预测把改变基因剂量的实验与测量边界位置联系起来。它也区分了两类问题。边界在同一条件下重复出现时可能很集中，系统性改变剂量仍可能把整个表达区推移。若关心不同胚胎中的比例位置 $x^*/L$，还要检验梯度或读出是否随 $L$ 调整。

### 组合调控怎样限定一条条纹？ {#molecular-combination}

从前端开始的一段开启区只需要一个边界。一条窄条纹需要两侧都关掉。以 *even-skipped*（*eve*）第 2 条纹为例，经典实验表明，Bicoid 和 Hunchback 提供激活条件，Giant 与 Krüppel 参与限制前、后边界。增强子把局部的激活和抑制输入转成转录输出，使一组连续表达曲线产生局限的表达带。母源输入、重叠的 gap 表达域、pair-rule 条纹至此连成可研究的调控层次。 [Small、Blair 与 Levine，1992](https://pmc.ncbi.nlm.nih.gov/articles/PMC556915/)

## 2. 已经形成的边界为什么还会移动？（2004–2009） {#dynamic-patterning}

### 从静态映射到交叉调控 {#domain-shifts}

如果梯度与阈值都固定，阈值模型给出的交点也固定。Jaeger 等对分期胚胎的定量测量发现，一些 gap 表达域在建立后还会向前移动。他们拟合的网络模型用**非对称交叉抑制**重现了这些移动。比如在某一位置，Kr 较早升高，随后逐渐积累的 Kni 抑制 Kr，局部状态由 Kr 较高转到 Kni 较高。不同位置陆续转变时，整条边界便发生移动。这个模型结果说明网络内部的调控足以解释所考察的移动。仅凭边界移动还可以提出随时间变化的输入或阈值，需要结合调控证据检验各自的作用。 [Jaeger 等，2004](https://pubmed.ncbi.nlm.nih.gov/15254541/) · [Manu 等，2009，图 6](https://pmc.ncbi.nlm.nih.gov/articles/PMC2646127/#pcbi-1000303-g006)

一种常用的动力学表示是

$$
\partial_t g_i = f_i\left(\sum_j W_{ij}g_j + \sum_k V_{ik}m_k(x,t)\right) - \gamma_i g_i + D_i\,\partial_x^2 g_i .
$$

$\mathbf m$ 是母源输入，$\mathbf g$ 是 gap 蛋白浓度，$f_i$ 表示调控后的产生率，$\gamma_i$ 表示去除速率，最后一项表示可能的核间扩散。$W_{ij}$ 与 $W_{ji}$ 可以不同，即使两个基因互相抑制。在固定的 $x$ 上，给定初态和输入便得到一条表达轨迹 $\mathbf g(x,t)$。因此即使母源输入变化缓慢，局部表达组合也能继续改变。

### 发育图案可以一边移动，一边变得更可重复 {#dynamical-canalization}

Manu 等在由数据拟合的动力系统中找到了两种收敛方式。部分前部核的表达轨迹靠近稳定固定点。所分析的后部区域中，轨迹先靠近一条一维流形，随后在其附近继续演化。想象许多起点略有不同的胚胎，表达状态之间的横向差异可以缩小，平均状态仍沿这条路径前进。这是 **dynamical canalization（动力学渠化）** 的具体例子。它解释了在该模型中，跨胚胎变异的下降怎样与表达域的移动并存。 [Manu 等，2009](https://pmc.ncbi.nlm.nih.gov/articles/PMC2646127/)

阈值模型给出了从浓度到边界的第一步，gap 网络动力学则解释了供下游读取的表达组合怎样逐步形成。接下来可以用同一发育时刻的胚胎互相比对，问一个更严格的问题。**只测一个核的表达，它离胚胎前端有多远？这个推断的误差能否解释下游条纹的精度？** [进入下一篇](02_joint_decoding.md)
