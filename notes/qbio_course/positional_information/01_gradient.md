# 浓度梯度怎样给胚胎定坐标？
## 1969–1992 · 从 French flag 模型到 Bicoid 和 eve 条纹

<div id="main-lecture"></div>
<div id="biological-start"></div>

## 先改变母源剂量，再看胚胎的前部图案 {#bicoid-dose}

<div id="bicoid-system"></div>
<div id="experimental-bicoid"></div>

在早期合胞体胚盘，核拥有同一套基因，却在不同位置开启不同的转录程序。母体留下的 *bcd* mRNA 集中在前端，而 Bicoid 蛋白的染色信号从前到后逐渐下降。如果前部结构的位置由局部 Bicoid 浓度指定，提高母源剂量后，原来只在前部达到的浓度应该能延伸到更靠后的位置，相关组织原基也应向后移。 [Driever 与 Nüsslein-Volhard，梯度测量，1988](https://pubmed.ncbi.nlm.nih.gov/3383244/)

Driever 与 Nüsslein-Volhard 比较了母体带一个到四个正常 *bcd* 拷贝的胚胎。他们测 Bicoid 的抗体染色，同时定位 *eve* 第一条纹和头褶。剂量上升时，等染色强度的位置和这些前部标志都向后移，不过各自移动的幅度有所差异。图里改变的不只是梯度振幅，还能看到下游改变了在哪里形成图案。1980 年的遗传筛选把这类下游表型区分为 gap、pair-rule 与 segment-polarity 等层级，使母源信号与分节输出可以分别追踪。 [Driever 与 Nüsslein-Volhard，剂量实验，1988](https://pubmed.ncbi.nlm.nih.gov/3383245/) · [Nüsslein-Volhard 与 Wieschaus，1980](https://www.nature.com/articles/287795a0)

![Driever 与 Nüsslein-Volhard 测得的 Bicoid 剂量响应。等染色强度的位置、第一条 Eve 条纹与头褶位置均随母源拷贝数改变。](figures/driever_1988_fig06.png)

*母源剂量改变了前部图案的位置。* 原图横轴从前端的 100% 向后递减，和本文从前端开始计数的 $x/L$ 相反。A、B 是等 Bicoid 染色强度的位置，C、D 是第一条 Eve 条纹与头褶的位置。 [Driever 与 Nüsslein-Volhard，1988，图 6](https://www.bio.mpg.de/190027/43_Driever_Nu_sslein-Volhard_1988b_Cell_54.pdf#page=8)

于是问题可以具体为两步。分子怎样从前端来源形成梯度？各位置的核又怎样根据同一条调控规则，把局部浓度转换成不同的表达状态？

## 同一套基因怎样给出三个区域？ {#gradient}

<div id="french-flag"></div>

Wolpert 把问题分成两步。**编码**使局部信号 $c$ 随位置 $x$ 变化，**解码**让相同的调控规则 $f$ 将不同信号转换成不同响应 $Y$。French flag model 用两个阈值将连续曲线分成三种状态。每个核只需接触本地信号、作出本地响应，整个胚胎就能出现有序分区。 [Wolpert，1969](https://pubmed.ncbi.nlm.nih.gov/4390734/)

$$
x \xrightarrow{\text{encoding}} c(x)
   \xrightarrow{f\;(\text{decoding})} Y .
$$

![French flag 模型中，两个阈值把连续浓度梯度划分成三个区域，读数波动使边界附近的状态选择变得不确定。](figures/00_french_flag.svg)

*French flag 模型示意。* A、B 分别给出连续梯度和它指定的三个状态。C 加入读数波动，同一位置重复测量可能落在阈值两侧。

## 同一条浓度曲线能由哪些过程形成？ {#source-diffusion-degradation}

可以用一个扩散—降解模型估计梯度的尺度。在前端持续供给、远端近似无限的区域，设扩散系数为 $D$、一阶降解率为 $k$，则源外满足

$$
\partial_t c = D\,\partial_x^2 c-kc .
$$

稳态满足 $D c''=kc$。远端趋于零时，保留衰减解 $c(x)=c_0e^{-x/\lambda}$，其中 $\lambda=\sqrt{D/k}$。若以前端通量 $J_0=-D c'(0)$ 指定供给速度，就得到 $c_0=J_0/\sqrt{Dk}$。因此在这个模型里，改变源通量只改变振幅，改变扩散或降解则可以改变特征长度。

同一条指数曲线可以来自许多组 $D$ 和 $k$，也可能由不同的形成机制产生。要区分机制，需要比较它们对独立观测的预言。

| 候选过程 | 怎样改变浓度分布 | 可以用什么观测区分 |
| --- | --- | --- |
| 前端合成、扩散和降解 | 蛋白主要从前端进入系统，向后扩散并被移除。 | 后部蛋白到达该处平均需要更久，年龄随位置增加。 |
| 分布式局部合成 | 若母源 mRNA 延伸到更靠后的区域，那里也会合成新蛋白。 | 后部能否观察到刚生成的蛋白，以及年龄梯度是否较平。 |
| 运输与核滞留 | 载运、核内捕获或核质交换可改变蛋白驻留与累积的位置。 | 比较核与细胞质之间的分布，以及模型预言的年龄剖面。 |

Durrieu 等用荧光成熟速度不同的一对标记估计 Bicoid 的相对年龄，发现越靠后的区域，Bicoid 的平均年龄越大。把年龄和浓度两条曲线放在一起，在所比较的分布式合成、核穿梭等模型中，前端合成、扩散与降解最符合数据。比较所用的模型和发育时段限定了这一结论。 [Durrieu 等，2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6121778/)

## 阈值读出给出边界及其剂量响应 {#threshold-variability}

<div id="precision-robustness-scaling"></div>

若目标在 $c>K$ 时开启，且阈值的交点落在胚胎内，令 $c(x^*)=K$ 就得到

$$
x^*=\lambda\ln\frac{c_0}{K}.
$$

保持 $K$ 与 $\lambda$ 固定，把梯度振幅变为 $a c_0$，边界向后移动 $\lambda\ln a$（$a>1$）。当 $a=2$，位移约为 $0.69\lambda$。例如取 $\lambda=0.2L$，这是约 $0.14L$ 的模型预测。原始实验中不同标志的移动幅度有所区别，因此方向是否一致和位移能否由同一个尺度定量解释，是两个可以分别检验的问题。在模型里，同一梯度上的两个固定阈值会一起向后移动，二者间距保持为 $\lambda\ln(K_{\rm high}/K_{\rm low})$。如果实际的两个边界对同一剂量改变表现出不同位移，就能进一步追问它们是否还受不同母源输入、交叉调控或不同读取时段的影响。

边界在同一条件下重复出现时可能很集中，系统性改变剂量仍可能把整个表达区推移。若关心不同胚胎中的比例位置 $x^*/L$，还要检验梯度或读出怎样随 $L$ 调整。

## 组合调控怎样限定一条条纹？ {#molecular-combination}

从前端开始的一段开启区只需要一个边界。一条窄条纹需要两侧都关掉。以 *even-skipped*（*eve*）第 2 条纹为例，经典实验表明，Bicoid 和 Hunchback 提供激活条件，Giant 与 Krüppel 参与限制前、后边界。增强子把局部的激活和抑制输入转成转录输出，使一组连续表达曲线产生局限的表达带。母源输入、重叠的 gap 表达域、pair-rule 条纹至此连成可研究的调控层次。 [Small、Blair 与 Levine，1992](https://pmc.ncbi.nlm.nih.gov/articles/PMC556915/)

简单的单调激活只给一个开启边界。要得到左右两侧都关闭的狭窄条纹，需要三个条件同时成立。Bcd/Hb 激活足够高，前侧 Giant 的抑制降下去，后侧 Krüppel 的抑制还没有升上来。Small 等检查了条纹 2 增强子中不同结合位点的作用。破坏激活位点会使表达减弱，干扰 Giant 的作用会改变前缘。后缘受 Krüppel 抑制和逐渐减弱的激活共同限制。不同方向的响应使组合调控可以接受逐边界检验。 [Small、Blair 与 Levine，1992](https://pmc.ncbi.nlm.nih.gov/articles/PMC556915/)

![Bcd 和 Hb 提供激活，Giant 和 Krüppel 从前后两侧抑制，三种输入组合后产生 Eve 窄条纹。](figures/11_eve_stripe_logic.svg)

*条纹 2 增强子的组合逻辑。* 上图画出示意的激活和两侧抑制，下图是由这组示意输入计算的平滑输出。

**已经解决。** 母源剂量实验表明浓度可作为位置线索，阈值与组合调控分别解释了连续输入怎样产生边界和有限宽度的条纹。

**仍待解决。** 若母源梯度和阈值都固定，[为什么下游 gap 表达域还会继续移动](02_gap_dynamics.md)？
