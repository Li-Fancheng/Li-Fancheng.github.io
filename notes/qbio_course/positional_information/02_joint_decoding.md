# 从分子噪声到条纹预测
## 从 Gregor 的感知极限和 Dubuis 的联合编码，到 Petkova 的最优解码检验

上一篇建立了从母源梯度到 gap 表达轨迹的图像。现在选定一个发育时刻，把同一位置上来自不同胚胎的核作比较。即使位置相同，测到的蛋白浓度也会波动。我们先问一个读数能定位到多准，再问这种精度能否预测下游条纹。

## 3. 带噪声的信号能把位置说得多准？（2007–2013） {#local-estimation}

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

*浓度噪声如何变成位置不确定性。* 示意图。把纵向读数的不确定范围投影到空间轴上，可直接比较两种斜率。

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

### Dubuis 2013 · 四种蛋白组成一个概率编码 {#multigene-fisher}

<div id="expression-space"></div>
<div id="gap-genes-to-stripes"></div>
<div id="complementary-slopes"></div>

单种 gap 蛋白常只在少数区域变化明显。一个表达峰两侧甚至可能出现相同的浓度。联合读取 Hb、Kr、Kni、Gt 得到表达向量 $\mathbf g$，不同基因的斜率可以覆盖前后轴的不同区段。实验上，在许多分期相近的胚胎中对齐位置，再比较相同 $x$ 的四种蛋白读数，估计均值 $\boldsymbol\mu(x)$、协方差 $C(x)$ 和条件分布 $p(\mathbf g\mid x)$。后者才是带噪声的编码。

#### 噪声方向怎样影响局部定位？ {#correlation-geometry}

<div id="fisher-bound"></div>
<div id="dubuis-joint-precision"></div>

在小噪声、后验集中于单个位置、局部可近似固定协方差的条件下，信号方向由 $\mathbf v=\partial_x\boldsymbol\mu$ 给定，最优局部位置误差近似满足

$$
\boxed{\sigma_x^{-2}\simeq
 \mathbf v^{\mathsf T} C^{-1}\mathbf v}.
$$

它是高斯模型中 Fisher 信息的均值项。[附录 A](#appendix-a) 从局部线性估计推出这个结果，也给出 $C$ 随位置变化时的附加项。几何上，若噪声沿着表达曲线的切向散开，读数跳动很容易被解释成位置改变。若噪声主要垂直于切向，即使波动幅度一样大，也更容易把它与位置变化区分开。

![两个基因的噪声椭圆与位置变化引起的均值方向，展示相关噪声如何提高或降低分辨率。](figures/02_noise_geometry.svg)

*相关噪声的效果取决于方向。* 示意图。相同的噪声椭圆配上不同的信号方向，会得到不同的位置误差。

#### 互信息怎样量化整个区间的可辨认性？ {#entropy}

<div id="mutual-information"></div>
<div id="continuous-information"></div>

位置的局部精度只回答附近两处是否容易混淆。互信息把整个分析区间考虑进来。给定位置先验 $p(x)$，联合分布为 $p(x,\mathbf g)=p(x)p(\mathbf g\mid x)$，边缘分布 $p(\mathbf g)$ 由所有位置的读数混合而成。定义

$$
I(X;\mathbf G)
=\int dx\,d\mathbf g\ p(x,\mathbf g)
 \log_2\frac{p(\mathbf g\mid x)}{p(\mathbf g)} .
$$

这个量用 bits 表示读到 $\mathbf G$ 后平均减少的位置不确定性。信息量随发育时刻、读数集合和位置先验而变。[附录 B](#appendix-b) 推导它与位置误差的近似关系。

<div id="bits-and-error"></div>
<div id="dubuis-binary-expression"></div>
<div id="discrete-and-continuous"></div>

Dubuis 等考察核周期 14 开始后 38–48 分钟、胚胎前后轴中间 80% 的区域。四种蛋白的连续读数联合提供约 **4.1 bits**（直接估计 $4.1\pm0.23$ bits，按局部误差近似估计 $4.14\pm0.05$ bits），多数分析位置上的局部误差约为胚胎全长的 **1%**。把同一组读数各自阈值化，即使调整阈值尽可能保留信息，联合信息也降至 $2.92\pm0.03$ bits。连续浓度中间值因此是位置编码的一部分。1% 表示估计分布的典型宽度，区分所有相邻核的正确率还取决于核间距和错误分布。 [Dubuis 等，2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3799327/)

![Dubuis 等比较单基因及多基因联合读取推得的前后轴局部位置误差。](figures/dubuis_2013_fig04.png)

*多个基因怎样互补。* 原图 C 同时画出了单基因与联合读取的估计误差。单种蛋白只在部分区段给出精确位置，四种蛋白联合使误差在大部分分析区间接近 $0.01L$。 [Dubuis 等，2013，图 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC3799327/#fig04)

## 4. 下游条纹能由最优解码预测吗？（2019） {#global-decoding}

### 从联合表达反推位置 {#branch-ambiguity}

给定一个核的表达读数 $\mathbf g$，贝叶斯公式给出它可能对应的位置 $x^*$ 的后验

$$
p(x^*\mid\mathbf g)
=\frac{p(\mathbf g\mid x^*)p(x^*)}{p(\mathbf g)} .
$$

对每个真实位置 $x$，把来自该处的读数各自转成后验，再取平均，就得到解码图。记野生型参考分布给出的后验为 $p_{\mathrm{WT}}(x^*\mid\mathbf g)$，则对任意一组待解码的胚胎有

$$
M(x^*,x)=
\int d\mathbf g\ p_{\mathrm{WT}}(x^*\mid\mathbf g)\,
                     p_{\mathrm{test}}(\mathbf g\mid x).
$$

在野生型检验中，对角线表示推断位置与真实位置一致，沿推断位置方向的宽度显示不确定性，偏离对角线表示系统性偏移。若一个位置对应多个高概率分支，说明读数容易被解成几个相距较远的位置，单个局部标准差就很难概括结果。

![模型中的对称单基因表达导致双分支解码，加入第二种表达读数后，后验集中到对角线附近。](figures/03_global_ambiguity.svg)

*读解码图时同时看对角线和次峰。* 示意图。单个对称表达峰的两侧可能给出相同浓度，第二种读数可以区分两侧。两处都可能有很陡的局部斜率，同时存在全局歧义。

### Petkova 2019 · 固定野生型的规则，预测扰动后的条纹 {#optimal-decoding}

<div id="implementable-decoder"></div>

Petkova 等提出，pair-rule 系统可能近似用尽了单核 gap 蛋白快照中的定位信息。这项假设导出一个独立的实验检验。

1. 在野生型胚胎的参考时间窗估计 $p_{\mathrm{WT}}(\mathbf g\mid x)$，建立从四种 gap 蛋白浓度到位置后验的规则。用野生型条纹位置标记哪些参考坐标应该启动相应的条纹。
2. 在母源输入受扰动的胚胎中测 gap 表达，沿用同一个野生型解码器。一个核可能被解成原本应表达某条条纹的参考位置。把这种对应沿胚胎画出来，就能预测条纹的移位、丢失、异位出现或位置模糊。
3. 将预测与独立测得的 pair-rule 条纹对照。许多条纹位置和变化符合预测。模型在部分突变背景和表达组合上的偏差也提供了线索，尤其是需要把野生型概率模型外推到罕见读数时。

相同的规则还可以对野生型中不同时刻的 gap 表达逐帧读取。模型预测了 Eve 条纹在核周期 14 中的若干移动与变窄。实验由此检验了**读出功能**能否由局部快照近似描述。分子网络怎样实现这种功能，以及给定当前读数后过去的表达还能否改变输出，是进一步的机制问题。 [Petkova 等，2019，图 4–6](https://pmc.ncbi.nlm.nih.gov/articles/PMC6526179/)

![果蝇母源输入、四种 gap gene 蛋白的表达、pair-rule 条纹与统计解码方案。](figures/petkova_2019_fig01.jpg)

*从局部 gap 表达到条纹预图案。* 原图把分节的调控层次与解码假设并排画出。 [Petkova 等，2019，图 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC6526179/)

下一篇把这个快照读出基准与动态 pair-rule 模型放在一起，进一步问**同一个核的表达历史、或者邻核的读数，是否提供了实际可用的额外线索？** [进入下一篇](03_network_optimization.md)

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

### 附录 E · 信息量和新增读数 {#information-theory-appendix}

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
