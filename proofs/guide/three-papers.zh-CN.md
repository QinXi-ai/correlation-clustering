# Cluster LP 四分之三猜想与两项后续结果

[中文首页](../../README.zh-CN.md) · [复核目录](../README.md) · [原文](../A2_PROOFS_README.md)

**对任意有限无权完备符号图，一般猜想 $`L\ge 3I/4`$ 成立，常数最优。** $`I`$ 是最优分区的错边数， $`L`$ 是普通 Cluster LP 最优值。三份研究稿按下列顺序阅读。一般上界与锐性只需第一份。三份均尚待外部同行评审。

| 研究稿 | 精确结论 | 复核重点 |
|---|---|---|
| [普通 LP 的锐界](../a2_four_thirds_paper/four_thirds.pdf) | $`3I\le4L\le4F(z)`$， $`\sup I/L=4/3`$ | 第 2 至 5 节和附录 A 证明上界。第 8 节给出锐性例子。 |
| [三角分区与点对矩](../a2_moment_paper/moments.pdf) | $`I\le(4/3-2\cdot10^{-22})L_\triangle`$ | 新增三点分区律与半正定点对矩阵，因而 $`L\le L_\triangle\le I`$。 |
| [线图上的精确比较](../a2_line_moment_paper/line_moments.pdf) | 在完全图的线图上， $`I/L_\triangle\to(9+\sqrt{17})/12`$ | 第 2 节给出反射不等式和匹配构造。附录 A 只处理六点宿主。 |

在普通 LP 中，每个非空点集都是允许的列。盖的质量为任意非负实数，满足每个顶点的行和为一。令 $`y_{ij}`$ 为同时含 $`i,j`$ 的列总质量，费用 $`F(z)`$ 在正边上为 $`1-y_{ij}`$，在负边上为 $`y_{ij}`$。主证明先截断列时钟，再在剩余图上对预算作两种单行变分。通过条件枢点抽样、共享阈值与半正定修正，把任意阶证明化为连续三元域上的多项式非负性。证书在 867 个叶片上检查 620,300 个非负系数，独立程序升次后复核 732,134 项。二者逐项符合，另有不同剖分的检查。

有限无权图只要 $`L>0`$ 就有 $`I\le4L/3-1/500000`$。固定 $`n`$ 时，最坏积分间隙为 $`4/3-\Theta(n^{-3/2})`$。主稿还处理正实乘积点权，给出对显式有理盖的确定性多项式舍入。详见[中文主证明](cluster-lp.zh-CN.md)和[英文复核说明](cluster-lp.md)。

第二份研究稿的严格改进以加强松弛为分母。原图输入的确定性算法相对 $`L_\triangle`$ 使用 García-Soriano 与 Schohn 的有界权近似分离定理。相对 $`I`$ 另有不依赖它的高阶局部分布构造。积分间隙本身的证明也不依赖分离定理。完整原图算法的理论常数极大，未作实际运行。[中文加强稿说明](pair-moments.zh-CN.md)和[英文复核说明](pair-moments.md)区分了数学证明、有限证书和回归测试。

## 为什么加强松弛改变了锐性例子

以宿主 $`K_m`$ 的边为物品，相交为正，不交为负。写 $`P=3\binom m3`$、 $`d=m-2`$。当 $`m\ge5`$ 时普通 LP 和整数最优值分别是 $`P/2`$ 和 $`2P/3-5`$。因此 $`4L/3-I`$ 恒为五，而 $`I/L`$ 逼近 $`4/3`$。

把加强松弛的解按宿主置换平均。正、负对的同簇率分别记为 $`y,r`$。三件物品在宿主形成三角形或三边路径时，全同簇概率分别为 $`p,q`$。分区律要求 $`p\ge(3y-1)/2,\ q\le r`$。

固定宿主边 $`ij`$，把事件“物品 $`ij,ik`$ 同簇”的向量减去 $`yh`$，得到 $`U_k`$，其中 $`h`$ 是常量单位向量。交换 $`i,j`$ 得到 $`V_k`$。将第二组向量的均值分量反号后比较两组向量，得到

```math
0\le\frac1{2d}\sum_k\|U_k-V_k+2\bar V\|^2
 =y(1-y)-(p-y^2)+2\left(\frac{p+(d-1)q}{d}-y^2\right).
```

代入 $`p,q`$ 的界，得 $`4y^2+(1-6/d)y-(1-2/d)\le4(1-1/d)r`$。当 $`m\ge8`$ 时，在左式正根处作切线，恰好给出目标 $`y-(d-1)r/4`$ 的最优上界。把标准坐标向量投影到宿主点对与三元组包含矩阵的核上，能构造达到上界的 Gram 矩阵。同时，满星列与单点列就能给出所需边际。

| 宿主 | $`L_\triangle/P`$ | 证明方式 |
|---|---|---|
| $`K_4,K_5`$ | 分别为 $`1/4,1/2`$ | 两者均有 $`L=I`$。 |
| $`K_6`$ | $`0.5633262238194307490789163888969241`$ 与该值加 $`10^{-34}`$ 之间 | 14 个二次方程的唯一局部根给出可行解。105 阶矩阵证明全局最优。[精确检查](../a2_line_six_check.py) |
| $`K_7`$ | $`751/1280`$ | 负对同簇率 $`3/256`$，向量构造达到二次界。[精确检查](../a2_line_seven_check.py) |
| $`K_m,\ m\ge8`$ | $`1-(6-d+\sqrt{17d^2-44d+36})/(8d)`$ | 任意阶解析证明。[八至十点二次域检查](../a2_line_moment_check.py) |

六点宿主的近似根只负责定位，等式在经压缩映射证明存在的精确根上成立。这里的 $`m`$ 是宿主阶数，实际聚类物品数是 $`\binom m2`$。

另记 $`C`$ 为 [Baliga](https://doi.org/10.5281/zenodo.24635313) 附录 O 的紧凑楔形 SDP 值。下表给出两族图的极限比。第二行可取加法群 $`\mathbb F_{2^k}^2`$ 上、以 $`(t,t^3)`$ 为生成元的 Cayley 图作宿主， $`t\ne0`$。[第 4 节](../a2_line_moment_paper/hosts.tex)证明该族无三角形、有四环，并直接验证谱条件。

| 宿主图族 | $`I/L`$ | $`I/C`$ | $`I/L_\triangle`$ |
|---|---:|---:|---:|
| 完全图 | $`4/3`$ | $`(2+\sqrt2)/3`$ | $`(9+\sqrt{17})/12`$ |
| 满足定理 4 条件的无三角形宿主 | $`4/3`$ | $`(2+\sqrt2)/3`$ | $`(2+\sqrt2)/3`$ |

Baliga 附录 AB 已在两族高围长图上给出紧凑 SDP 的极限和匹配向量。第三份稿件说明这些向量在无三角形宿主上可以配上完整三角分区律和盖。若宿主有三角形，这组向量会给出负的三点全分离概率。完全宿主的严格分离另用[冲突图的最小特征值](../a2_line_moment_paper/compact.tex)证明。[谱回归](../a2_line_spectral_check.py)检查若干有限例子。

## 复核

解压完整包，在解压目录使用 Python 3.10 或更新版本。只需标准库，无需联网、求解器或 TeX 环境。第一条命令验证完整包。其余命令可单独运行。

~~~text
python -I -S -B a2_line_verify_all.py --all
python -I -S -B a2_prefix_verify_all.py
python -I -S -B a2_moment_verify_all.py
python -I -S -B a2_line_verify_all.py
~~~

最后一条只运行线图稿的四项检查。完整检查额外重跑加强稿和主证明，末行是 ALL_THREE_CHECKS_PASSED。只想重建主证书时，亦可运行 [独立复核器](../a2_prefix_replay.py) 或 [直接读论文表格的检查器](../a2_prefix_manuscript_check.py)。

**Verification in English.** Extract the entire package and run the first command above from the extracted directory with Python 3.10 or newer. The original two supplements are included byte for byte. Their contents are also available directly in the root directory. The base paper proves the sharp ordinary cluster-LP gap. The second paper proves a smaller bound using a strengthened relaxation. The note compares the relaxations on line graphs. Its only computer-assisted optimality proof is the six-vertex host in Appendix A. The other checks for that note are finite regressions. None of these programs implements the entire graph-input approximation algorithm from the second paper.

[主稿 Linux 记录](../a1_search_results/a2_prefix_validation.txt) · [主包 Windows 记录](../a1_search_results/a2_prefix_archive_replay.txt) · [加强稿 Linux 记录](../a1_search_results/a2_moment_validation.txt) · [双稿 Windows 记录](../a1_search_results/a2_moment_archive_replay.txt) · [线图稿记录](../a1_search_results/a2_line_validation.txt)
