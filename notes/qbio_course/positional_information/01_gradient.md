# 浓度梯度怎样给胚胎定坐标？
## 1969–1992 · 从 French flag 模型到 Bicoid 和 eve 条纹

<div id="main-lecture"></div>
<div id="biological-start"></div>

早期果蝇胚胎沿前后轴形成整齐的分节预图案。最初参与这件事的是共享细胞质、尚未各自被细胞膜包围的核。各处的核拥有同一套基因，却会在不同位置启动不同的转录程序。**母源信号怎样打破空间对称性？这种粗略的分子坐标怎样变得可靠，又怎样被读成离散、排列有序的表达条纹？**

用 $x$ 表示从前端起算的距离，用 $L$ 表示胚胎长度。实验中常用 $x/L$ 对齐不同长度的胚胎。这里能直接比较的输出是基因表达区域与分节条纹。它们为后续分节和命运分化提供定位线索。

## 同一套基因怎样给出三个区域？ {#gradient}

<div id="french-flag"></div>

Wolpert 把问题分成两步。**编码**使局部信号 $c$ 随位置 $x$ 变化，**解码**让相同的调控规则 $f$ 将不同信号转换成不同响应 $Y$。French flag model 用两个阈值将连续曲线分成三种状态。每个核只需接触本地信号、作出本地响应，整个胚胎就能出现有序分区。 [Wolpert，1969](https://pubmed.ncbi.nlm.nih.gov/4390734/)

$$
x \xrightarrow{\text{encoding}} c(x)
   \xrightarrow{f\;(\text{decoding})} Y .
$$

![French flag 模型中，两个阈值把连续浓度梯度划分成三个区域，读数波动使边界附近的状态选择变得不确定。](figures/00_french_flag.svg)

*French flag 模型示意。* A、B 分别给出连续梯度和它指定的三个状态。C 加入读数波动，同一位置重复测量可能落在阈值两侧。

## Bicoid 提供了可以扰动的母源信号 {#source-diffusion-degradation}

<div id="bicoid-system"></div>
<div id="experimental-bicoid"></div>

母源 *bcd* mRNA 在胚胎前端富集，产生的 Bicoid 蛋白（Bcd）在前端浓度较高，沿前后轴递减。1980 年的遗传筛选确立了 gap、pair-rule 和 segment-polarity 等分节表型层级。1988 年，Driever 和 Nüsslein-Volhard 测得 Bicoid 梯度，并利用母源剂量改变表明，Bicoid 浓度与前部结构的指定存在因果联系。Bicoid 是前端输入，完整的前后轴图案还依赖其他母源输入和合子基因调控。 [Nüsslein-Volhard 与 Wieschaus，1980](https://www.nature.com/articles/287795a0) · [Driever 与 Nüsslein-Volhard，梯度测量，1988](https://pubmed.ncbi.nlm.nih.gov/3383244/) · [剂量实验，1988](https://pubmed.ncbi.nlm.nih.gov/3383245/)

![Bicoid 的前后轴浓度梯度及早期 hunchback 前部转录区域。](figures/lucas_2018_fig01.png)

*从连续输入到表达区域。* 左图示意前高后低的 Bicoid，右图用活跃转录的核展示早期 *hunchback*（*hb*）的空间响应。 [Lucas 等，2018，图 1](https://journals.plos.org/plosgenetics/article?id=10.1371/journal.pgen.1007676)

可以用一个扩散—降解模型估计梯度的尺度。在前端持续供给、远端近似无限的区域，设扩散系数为 $D$、一阶降解率为 $k$，则源外满足

$$
\partial_t c = D\,\partial_x^2 c-kc .
$$

稳态满足 $D c''=kc$。远端趋于零时，保留衰减解 $c(x)=c_0e^{-x/\lambda}$，其中 $\lambda=\sqrt{D/k}$。若以前端通量 $J_0=-D c'(0)$ 指定供给速度，就得到 $c_0=J_0/\sqrt{Dk}$。因此在这个模型里，改变源通量只改变振幅，改变扩散或降解则可以改变特征长度。

同一条指数曲线可以来自许多组 $D$ 和 $k$。Durrieu 等增加了一个独立的读数。他们用荧光成熟速度不同的一对标记估计 Bicoid 的相对年龄，发现沿前后轴向后，Bicoid 的平均年龄逐渐增大。把年龄和浓度两条曲线放在一起，在所比较的模型中，局部合成、扩散与降解的解释最符合数据。 [Durrieu 等，2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6121778/)

## 阈值读出给出边界及其剂量响应 {#threshold-variability}

<div id="precision-robustness-scaling"></div>

若目标在 $c>K$ 时开启，且阈值的交点落在胚胎内，令 $c(x^*)=K$ 就得到

$$
x^*=\lambda\ln\frac{c_0}{K}.
$$

保持 $K$ 与 $\lambda$ 固定，把梯度振幅变为 $a c_0$，边界向后移动 $\lambda\ln a$（$a>1$）。当 $a=2$，位移约为 $0.69\lambda$。在模型里，同一梯度上的两个固定阈值会一起向后移动，二者间距保持为 $\lambda\ln(K_{\rm high}/K_{\rm low})$。如果实际的两个边界对同一剂量改变表现出不同位移，就能进一步追问它们是否还受不同母源输入、交叉调控或不同读取时段的影响。

边界在同一条件下重复出现时可能很集中，系统性改变剂量仍可能把整个表达区推移。若关心不同胚胎中的比例位置 $x^*/L$，还要检验梯度或读出怎样随 $L$ 调整。

## 组合调控怎样限定一条条纹？ {#molecular-combination}

从前端开始的一段开启区只需要一个边界。一条窄条纹需要两侧都关掉。以 *even-skipped*（*eve*）第 2 条纹为例，经典实验表明，Bicoid 和 Hunchback 提供激活条件，Giant 与 Krüppel 参与限制前、后边界。增强子把局部的激活和抑制输入转成转录输出，使一组连续表达曲线产生局限的表达带。母源输入、重叠的 gap 表达域、pair-rule 条纹至此连成可研究的调控层次。 [Small、Blair 与 Levine，1992](https://pmc.ncbi.nlm.nih.gov/articles/PMC556915/)

可以把条纹想成三个允许区间的交集。激活输入足够高，前侧的 Giant 抑制足够低，后侧的 Krüppel 抑制也足够低，三个条件同时满足的地方才表达。改变前侧抑制水平，首先值得观察的是条纹的前缘。这个例子让阈值图像走向组合读出，也为下一篇留下一个问题。如果这些抑制输入本身会移动，条纹的空间规则应该在什么时候应用？

[下一篇 · 已经建立的 gap 表达域为什么还会移动？](02_gap_dynamics.md)
