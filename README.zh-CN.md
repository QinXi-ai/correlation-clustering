# 相关聚类的 Cluster LP 积分间隙恰为 4/3

[**主论文 PDF**](a2_four_thirds_paper/four_thirds.pdf) · [中文证明](proofs/guide/cluster-lp.zh-CN.md) · [完整复现包](https://github.com/QinXi-ai/correlation-clustering/raw/main/a2_line_moment_paper/a2_proofs.zip) · [English](README.md) · [![Proof checks](https://github.com/QinXi-ai/correlation-clustering/actions/workflows/verify.yml/badge.svg?branch=main)](https://github.com/QinXi-ai/correlation-clustering/actions/workflows/verify.yml)

在相关聚类中，正边两端分到不同簇，或负边两端分到同一簇，都算一次错误。分区要求每个顶点只能属于一个簇。Cluster LP 允许它把总量为一的权重分给多个簇。这样最多能节省多少代价？

**最多节省最优分区代价的四分之一。** 设 $I$ 为最少错边数， $L$ 为允许所有非空顶点子集作列的 Cluster LP 最优值。主稿给出计算机辅助证明，对任意有限无权完备符号图， $L\ge 3I/4$。只要 $L>0$，有限图上就取不到等号，但 $I/L$ 的上确界恰为 $4/3$。

<picture>
  <source media="(max-width: 600px)" srcset=".github/line-graphs-mobile.svg">
  <img src=".github/line-graphs.svg" alt="完全图 K8 中两个星共享一条白边。右图中积分间隙从 m 等于 5 时的 1，经 m 等于 8 时的 107/84，趋向 4/3。" width="100%">
</picture>

**一条边，两个星。** 在 [Cao 等人给出的例子](https://arxiv.org/abs/2404.17509)中，把完全图 $K_m$ 的每条边当作一件物品。相交的两条边组成正对，不相交的组成负对。以每个顶点为中心，给它的满星分配 $1/2$ 的质量。图中白边的两个端点各贡献一半，恰好把这件物品覆盖一次。

当 $m=8$ 时，共有 28 件物品。LP 最优值是 **84**，最优分区代价是 **107**。[主稿第 8 节](proofs/a2_four_thirds_paper/lower.tex)给出任意 $m\ge5$ 时的精确值。记 $T=\binom{m}{3}$，则

$$
L=\frac{3T}{2},\qquad I=2T-5,\qquad \frac{I}{L}=\frac43-\frac{10}{3T}.
$$

图越来越大， $4L/3-I$ 始终等于五。把范围扩大到任意 $n$ 件物品的实例，[最坏积分间隙](proofs/a2_four_thirds_paper/finite.tex)为 $4/3-\Theta(n^{-3/2})$。

## 如何复核一般上界

1. [第 2 节](proofs/a2_four_thirds_paper/budget.tex)提前停止按列抽样，为尚未分配的顶点对计算剩余预算。
2. [第 3 节](proofs/a2_four_thirds_paper/reduction.tex)重新最小化剩余预算。改变一个顶点的簇归属可得到两条不等式，结合共享的随机阈值，将任意阶问题归约到带符号的三元组。
3. [第 4 节](proofs/a2_four_thirds_paper/parameters.tex)给出有理参数，[第 5 节](proofs/a2_four_thirds_paper/certificate.tex)在 [867 个四面体](proofs/guide/certificate.md)上验证多项式非负性。[附录 A](proofs/a2_four_thirds_paper/reproduction.tex)列出重建证书所需的全部剖分数据。

[直接展开](proofs/a2_prefix_certificate.py)检查 620,300 个系数，[独立程序](proofs/a2_prefix_replay.py)用有限差分重建 732,134 个系数。两套结果统一次数并归一化后逐项相同。

在仓库根目录或完整复现包的解压目录中运行下列命令。只需 Python 3.10 或更新版本的标准库，可离线运行。

~~~sh
python -I -S -B a2_line_verify_all.py --all
~~~

成功时最后一行是 `ALL_THREE_CHECKS_PASSED`。程序验证有限计算与参考实现，任意阶图的数学归约见论文。只想核对主不等式，可进入 [proofs](proofs) 目录，运行 `python -I -S -B -O a2_prefix_manuscript_check.py`，直接从 TeX 表格重建证书。

[校验清单](proofs/A2_SHA256SUMS) · [主稿 Linux 记录](proofs/a1_search_results/a2_prefix_validation.txt) · [完整包 Windows 记录](proofs/a1_search_results/a2_line_archive_replay.txt) · [三份稿件的详细推导](proofs/guide/three-papers.zh-CN.md)

## 加入点对矩之后

[**加强稿**](a2_moment_paper/moments.pdf)加入三点分区的概率约束和点对矩矩阵的半正定约束。记加强松弛的最优值为 $L_\triangle$，则 $I\le(4/3-2\cdot10^{-22})L_\triangle$。这是理论上的严格改进。[配套程序](proofs/guide/pair-moments.zh-CN.md)复核部分推导和构造，未实现完整的原图近似算法。

[**线图补充稿**](a2_line_moment_paper/line_moments.pdf)回到图中这族例子。使用加强松弛后，积分间隙的极限从 $4/3$ 降到 $(9+\sqrt{17})/12$。这一极限有[解析证明](proofs/a2_line_moment_paper/complete.tex)。

三份研究稿均待外部同行评审。欢迎[提交问题或更正](https://github.com/QinXi-ai/correlation-clustering/issues/new)，注明稿件、定理或公式编号，或附上复核命令和实际输出。
