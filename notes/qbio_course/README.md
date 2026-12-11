# 定量生物学导论 · 2026 秋季

西湖大学 2026 年秋季《定量生物学导论》课程学习笔记。整理模型假设、推导过程和结论的适用范围。

- [从单细胞分裂差异到群体增长](single_cell_to_population_growth/cell_cycle_correlations_note.md)
- [基因调控网络的理论](grn/GRN_theory.md)
- [果蝇胚胎怎样编码空间位置？](positional_information/positional_information_note.md)
- [趋化：从随机游走到集体模式形成](chemotaxis/lecture_notes.md)
- [生命系统中的随机动力学](stochastic_dynamics/stochastic_dynamics_note.md)

果蝇位置编码分为 7 篇，其余四个课程主题各分为 3 篇，共 19 篇。每篇围绕一个完整问题，从模型的起点讲到结果的解释和检验；多数篇目的技术推导与补充问题归在篇末，可按需要展开。趋化的三篇依次讨论单细胞输运、浓度感知与精度限制、信号反馈和集体聚集，其中感知篇的推导直接随正文展开。随机动力学的三篇从表达涨落出发，依次讨论有效随机性与隐藏状态、从反应事件建立动力学、时间关联与稀有事件的后果。同一个生灭模型连接不同理论描述，主要推导随问题展开，技术计算归入常规附录。

上面的链接是各主题的源文件目录；编号为 `01_`、`02_` 等的 Markdown 文件是各篇正文，图片与源文件放在同一主题目录。位置编码从七个问题展开，从母源梯度到有噪声的解码，再到表达历史与空间关联。随机动力学主题按三篇独立编号。各篇围绕具体的生长、刺激和测量情景，说明模型为什么这样建立、结果怎样理解，以及哪些实验可以区分不同解释。

延伸专题 The statistical physics of microbial range expansion 依次阅读[序幕](microbial_range_expansion/01_fisher_kpp.md)、[第一幕](microbial_range_expansion/02_frontier.md)、[第二幕](microbial_range_expansion/03_ecology.md)、[生长力学](microbial_range_expansion/04_bulk_growth.md)、[前沿形态](microbial_range_expansion/05_interface_dynamics.md)和[理论综合](microbial_range_expansion/06_epilogue.md)。

[Menon–Korolev 模型](microbial_range_expansion/menon_korolev.md)是该专题的扩展笔记，讨论交叉供养与空间失混。

网站阅读入口为 `/notes/qbio_course/`，各主题原网址保留为阅读目录，并兼容指向旧章节的锚点链接。阅读顺序与目录摘要记录在 `data/qbio_series.json` 中。趋化的复现命令见其 README。

自制图共用 [plot_style.py](plot_style.py)：文字使用 Arial（缺少时回退到可用的无衬线字体），公式使用 Computer Modern，导出保留字形轮廓的 SVG 与 300 dpi PNG。网页优先使用 SVG，图片可点击查看原图。自制图与论文图的展示宽度逐张记录于仓库的 `data/qbio_figures.json`，按信息密度调整；论文原图文件保持不变。
