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

同一盘菌落可以拍三种照片。俯视图记录菌落走到哪里，荧光图记录哪些标记随边缘延续，侧面剖面则给出区分内部生长和外缘推进所需的深度。下面的代表图来自两项不同的实验。

{{< microbial-observations >}}

![俯视图定义径向与切向，侧面视图定义基底法向的深度](/notes/qbio_course/microbial_range_expansion/figures/teaching_coordinates.svg)

在培养基平面上，$r$ 指向外缘，$R(t)$ 是圆形菌落的参考半径，沿边缘的弧长是 $s=R(t)\theta$。$z$ 垂直于基底，约定从基底朝生物量上方增加。直线前沿里 $r$ 和 $s$ 可直接取为两个正交坐标。形态模型里的 $h(s,t)$ 是**从俯视图量的推进坐标**。在侧面剖面量到的厚度另写为 $H$。<span id="coordinate-map"></span>

## 观察决定方程里有哪些变量

| 观察对象 | 保留的自由度 | 从哪里读起 |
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
| $D_c,\ D_s$ | 有效细胞扩散、沿边缘的有效混合。二者可来自不同机制 |
| $D_M,\ D_h$ | 代谢物扩散、界面曲率平滑 |
| $g_0,\ g,\ \sigma$ | 低密度净增长率、单位体积的生长源、菌株间的选择强度 |
| $\mathbf v,\ v_n$ | 生物量材料速度、轮廓法向推进速度 |
| $f,\ h,\ H$ | 前沿的局部菌株比例、俯视推进坐标、膜厚或侧视高度 |

引用论文图时保留图上的原记号，在图注交代对应关系。阅读顺序从行波出发，经过前沿谱系和互养，在第三幕分成内部生长与界面形态两篇，最后用同一个双色边缘把问题接起来。
