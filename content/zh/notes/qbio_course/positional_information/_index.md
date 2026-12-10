---
title: "果蝇胚胎怎样编码空间位置？"
subtitle: "从母源梯度建立坐标，到带噪声的组合读出与时空信息"
date: 2026-10-17
lastmod: 2026-12-10
summary: "沿着果蝇胚胎的分节实验，追问空间坐标如何建立、定位精度如何提高，以及连续的蛋白表达怎样被读成有序条纹。"
layout: qbio-series
article_class: positional-information-note
math: true
toc: false
tags:
  - 位置信息
  - 基因调控
  - 统计物理
qbio_topic: positional_information
weight: 2
---

早期果蝇胚胎中的核共享细胞质，却能沿前后轴启动不同的转录程序。**母源信号怎样建立空间坐标？有限而有噪声的分子读数怎样支持精确定位？下游又怎样把连续浓度变成离散、有序的表达条纹？**

三篇笔记按这个问题展开。先用 Bicoid 梯度、浓度阈值和移动的 gap 表达域解释坐标怎样形成，再追踪 Gregor、Dubuis 和 Petkova 怎样从分子噪声走到独立的条纹预测，最后追问下游能否利用表达历史与邻域信息，以及分子资源怎样限制编码网络。

[快速阅读路线](/notes/qbio_course/positional_information/network_optimization/#references)从 Tkačik 与 Gregor 的综述入手，重点读 Gregor 2007 → Dubuis 2013 → Petkova 2019，再用 Clark 2017 对照动态机制与瞬时解码。
