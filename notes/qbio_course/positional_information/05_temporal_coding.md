# 正在移动的条纹需要读出表达历史吗？
## 2017 至今 · 快照、动态输入与发育记忆

同一个野生型解码器能够用各个时刻的 gap 蛋白快照预测若干条纹的移动。另一条研究路线用动态调控网络解释条纹怎样产生。两者的交点是一个可实验区分的问题。**当当前输入相同，先前在何时接触过哪些输入，还会改变下游的表达吗？**

## 看见条纹移动，能告诉我们什么？ {#temporal-coding}

### 动态输入能改变分节图案 {#dynamic-pair-rule}

Clark 在 pair-rule 网络模型中比较了固定的输入空间图案与随时间移动的 gap 输入。动态输入改变了各核依次接触不同调控因子的顺序，使模型重现了后续 pair-rule 基因的时空表达关系和分节图案。Lim 等随后用活体成像跟踪内源 *eve* 与 *ftz* 的转录，发现两组条纹均系统性向前移动，移动的速度和幅度有所不同。前者给出一种有动态输入的机制，后者直接观察到条纹自身的动态。 [Clark，2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5633203/) · [Lim 等，2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6099890/)

Lim 等观察到，靠前的条纹较早开始移动，靠后的条纹通常移得更远，约跨过两到三个核间距。双基因成像还能比较同一胚胎内 *eve* 和 *ftz* 的转录，看到 *ftz* 条纹向前移得更快。这使不同模型除了比较最终条纹位置，还可以比较移动开始的次序、移动距离，以及两组条纹在途中出现的暂时重叠。 [Lim 等，2018，图 1–3](https://pmc.ncbi.nlm.nih.gov/articles/PMC6099890/)

## 怎样区分状态编码与轨迹编码？ {#state-versus-trajectory}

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

### 一个有记忆的最小读出模型 {#finite-memory}

令 $A(t)$ 为一个上游蛋白的浓度，$z(t)$ 为它控制产生的短寿命中间态。若产生率与 $A$ 成正比、一阶去除时间是 $\tau$，则有

$$
\dot z=\alpha A(t)-z/\tau,\qquad
z(T)=z(0)e^{-T/\tau}+\alpha\int_0^T e^{-(T-s)/\tau}A(s)\,ds .
$$

设两条输入都在 $T$ 前回到同一基线，其中一条此前多了一段持续时间为 $\Delta$ 的脉冲，且在测量前 $\delta$ 时结束。若脉冲令输入提高 $A_0$，两条轨迹在读出时刻留下的中间态差就是 $\alpha A_0\tau(1-e^{-\Delta/\tau})e^{-\delta/\tau}$。因此，即使当前浓度相同，用 $z$ 作出的表达选择仍可能不同。改变脉冲结束的时刻，还可以用差异的衰减估计记忆的时间尺度。

### 怎样让两种读出给出不同预测？ {#history-test}

<div id="testable-predictions"></div>

一个可区分两类读出的检验是比较同一位置和阶段、当前上游浓度相近、此前输入历史不同的核。把正在启动的转录用作输出，可以减少先前已产生的 mRNA 自身积累带来的混淆。如果在控制其他当前输入后，新转录概率仍随历史系统变化，当前测量的输入状态就不足以预测输出。进而可以寻找保存历史的蛋白或较慢的转录状态。如果现有观测下两种历史给出相似响应，这为所测时段的快照模型提供了支持。

Huang 等通过短暂或较长时间抑制 Bicoid 的转录活性，发现不同靶基因和前部结构对 Bicoid 活性的时段和持续时间有不同需求。短时中断便会影响最前端的结构，较长中断的影响扩展到更靠后的区域。这为母源输入的时间读出提供了扰动证据。要进一步判断 gap 蛋白快照之外的历史是否被 pair-rule 层利用，需要在这一级比较当前输入相近的不同历史。 [Huang 等，2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5515579/)

## Clark 与 Petkova 分别改变了什么？ {#compare-dynamic-and-snapshot}

把 Clark 与 Petkova 放在一起读。Clark 比较同一个动力学模型在固定与动态输入下的结果。Petkova 将同一个快照解码器用于随时间变化的输入，看它能否预测真实条纹。两项结果可以同时成立。时间可能对生成正确的输入至关重要，给定时刻的输入仍可能足以预测不少输出特征。 [Clark，2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5633203/) · [Petkova 等，2019，图 6](https://tglab.princeton.edu/wp-content/uploads/2013/03/Petkovaal_2019.pdf#page=9)

[下一篇 · 位置的信息还藏在邻域里吗？](06_network_optimization.md)
