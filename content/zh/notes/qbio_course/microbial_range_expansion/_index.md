---
title: "The statistical physics of microbial range expansion"
subtitle: "微生物空间扩张的统计物理"
date: 2026-12-09
summary: "从密度波、前沿谱系和内部剖面出发，理解微生物扩张中的选择、营养输运、生长推挤与粗糙界面。"
layout: qbio-series
qbio_topic: microbial_range_expansion
math: true
weight: 6
---

俯视图给出菌落轮廓，荧光图给出菌株标记的空间分布，剖面给出垂直生物量分布。下图来自两项独立实验。

{{< microbial-observations >}}

![圆盘俯视图标出 R(t)、径向 r 和切向 s，局部俯视图标出 h(s,t)，竖直剖面标出 z 和 H_bio](/notes/qbio_course/microbial_range_expansion/figures/teaching_coordinates.svg)

A 从菌落中心向外量 $r$，在参考半径 $R(t)$ 的圆周上用 $s=R(t)\theta$ 把角度换成弧长。B 放大一小段边缘，沿参考边缘量 $s$，沿培养基平面向外量局部推进量 $h(s,t)$。C 转到竖直剖面，从基底向上量 $z$，从基底到菌体表面的距离是膜厚 $H_{\mathrm{bio}}$。B 的箭头在俯视平面内，C 的箭头沿基底法向。

## 观测量与模型变量 {#coordinate-map}

| 观察对象 | 状态变量 | 相关章节 |
| --- | --- | --- |
| 径向密度波 | 密度、局部净增长、有效细胞扩散 | [Fisher–KPP](fisher_kpp/) |
| 沿边缘的谱系 | 频率、漂变、扇区边界 | [踏脚石与等时几何](frontier/) |
| 沿边缘交换的营养 | 浓度、局部反应、非局部作用 | [空间互养](ecology/) · [Menon–Korolev 扩展](menon_korolev/) |
| 菌落内部与膜厚 | 生长源、压力、材料速度与深度通量 | [生长力学与生物膜](mechanics_and_shape/) |
| 俯视轮廓的局部斜率 | 前沿推进坐标、斜率、菌株比例 | [KPZ 与形态竞争](interface_dynamics/) |

### 本专题使用的符号

| 符号 | 物理含义 |
| --- | --- |
| $r,\ s,\ z$ | 向外的位置、沿前沿的坐标、垂直基底的深度 |
| $D_c,\ D_s$ | 有效细胞扩散、沿边缘的有效混合。Menon–Korolev 用 $D_s=m/2$（格距、世代均取 1） |
| $D_M,\ D_h$ | 代谢物扩散、界面曲率平滑 |
| $g_0,\ g,\ \sigma$ | 低密度净增长率、单位现有面积或体积的净增长率、菌株间的选择强度 |
| $\mathbf v,\ v_n$ | 生物量材料速度、轮廓法向推进速度 |
| $f,\ h(s,t)$ | 前沿的局部菌株比例、俯视平面内的局部推进量 |
| $H_{\mathrm{bio}},\ H_{\mathrm{het}}(t,\Delta s)$ | 垂直膜厚、前沿上相隔 $\Delta s$ 的两次取样属于不同类型的概率 |
| $a,\ \xi=x-ct$ | 相邻格点间距、沿 $x$ 方向移动的行波坐标 |
| $\epsilon_v=v_B/v_A-1$ | 等时模型中快株相对慢株的单培养速度差 |

机制图采用笔记的统一符号，原始论文图保留论文记号，两套记号的对应关系见正文与图注。

## 进阶阅读

- 第 01 篇的[进阶数学笔记](fisher_kpp_advanced/)与[酵母孔列案例](fisher_kpp_assay/)。
- 第 03 篇的 [Menon–Korolev 专题附录](menon_korolev/)。

目录和正文标注的是六篇主线的建议阅读时间。进阶页单独显示各自的阅读时长。
