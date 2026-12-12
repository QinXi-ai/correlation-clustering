# Correlation clustering · Cluster LP 的四分之三猜想

[主论文 PDF](a2_four_thirds_paper/four_thirds.pdf) · [中文证明](a2_prefix_four_thirds.md) · [三份研究稿导读](A2_PROOFS_README.md) · [完整复现包](a2_line_moment_paper/a2_proofs.zip)

在任意有限无权完备符号图上，令 $I$ 为分区的最小错边数，$L$ 为允许所有非空顶点子集作列的 Cluster LP 最优值。主稿给出计算机辅助证明

$$
L \ge \frac{3}{4}I, \qquad \sup_{L>0}\frac{I}{L}=\frac{4}{3}.
$$

上界见主稿第 2 至 5 节及附录 A。第 8 节用完全图的线图证明常数最优。后两份研究稿研究加入三角分区律和点对矩约束后的加强松弛。三份稿件均待外部同行评审。

| 研究稿 | 论文与源码 | 复核指南 |
| --- | --- | --- |
| 普通 Cluster LP 的精确积分间隙 | [PDF](a2_four_thirds_paper/four_thirds.pdf) · [TeX](a2_four_thirds_paper/four_thirds.tex) | [中文](a2_prefix_four_thirds.md) · [English](A2_FOUR_THIRDS_README.md) |
| 点对矩与严格小于 $4/3$ 的近似比 | [PDF](a2_moment_paper/moments.pdf) · [TeX](a2_moment_paper/moments.tex) | [中文](a2_moment_extension.md) · [English](A2_MOMENTS_README.md) |
| 线图上三种松弛的比较 | [PDF](a2_line_moment_paper/line_moments.pdf) · [TeX](a2_line_moment_paper/line_moments.tex) | [推导与精确值](A2_PROOFS_README.md) |

## 复核全部三份研究稿

克隆仓库后在根目录运行下列命令。也可以单独下载并解压[完整复现包](a2_line_moment_paper/a2_proofs.zip)，在解压目录中运行同一命令。只需 Python 3.10 或更高版本的标准库，复核过程无需联网、求解器或 LaTeX。

~~~sh
python -I -S -B a2_line_verify_all.py --all
~~~

成功时最后一行为 `ALL_THREE_CHECKS_PASSED`。程序检查[文件清单](A2_SHA256SUMS)，重建有限证书并执行回归测试。任意阶图到多项式不等式的数学归约见主稿。完整原图近似算法的实现不在此包内。

若只关心普通 Cluster LP，可运行下列第一条命令。第二条命令从论文中的表格独立复核证书。

~~~sh
python -I -S -B a2_prefix_verify_all.py
python -I -S -B -O a2_prefix_manuscript_check.py
~~~

[主证书说明](a2_prefix_certificate.md) · [独立复核器](a2_prefix_replay.py) · [Linux 验证记录](a1_search_results/a2_prefix_validation.txt) · [完整包 Windows 复核记录](a1_search_results/a2_line_archive_replay.txt)

## Reproduction

The first manuscript gives a computer-assisted proof of the sharp $4/3$ gap of the ordinary cluster LP. The other two study a stronger relaxation. All three are research manuscripts awaiting external peer review.

Run the first command above from the repository root or the extracted archive with Python 3.10 or newer. The checks use only the standard library. They certify the finite computations and test the reference implementations. The analytic arguments are in the manuscripts.

The SHA-256 digest of [a2_proofs.zip](a2_line_moment_paper/a2_proofs.zip) is

~~~text
9e3461b696c1a1064de496da6bf539572bb7249a0e5107e857f9e8e5351c4cb7
~~~
