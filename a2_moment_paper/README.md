# Pair moments and a correlation clustering approximation below four thirds

[**Paper (PDF)**](moments.pdf) · [Source](../proofs/a2_moment_paper/moments.tex) · [Supplement with the main certificate](https://github.com/QinXi-ai/correlation-clustering/raw/main/a2_moment_paper/moments_supplement.zip) · [中文说明](../proofs/guide/pair-moments.zh-CN.md)

The ordinary cluster LP has a sharp gap of $4/3$. Adding consistent distributions over partitions of triples and a positive semidefinite matrix of pair moments gives a stronger relaxation. Its optimum $L_\triangle$ satisfies

$$
L \le L_\triangle \le I \le (4/3-2\cdot10^{-22})L_\triangle.
$$

Start with the [definition and main theorem](../proofs/a2_moment_paper/overview.tex). The [algorithmic argument](../proofs/a2_moment_paper/optimization.tex) and [alternative construction](../proofs/a2_moment_paper/hierarchy.tex) give two ways to obtain fractional data. The approximation guarantee is of theoretical interest. The [finite checks](../proofs/a2_moment_paper/checks.tex) test constants and constructions without running the full graph-input algorithm.

From the extracted supplement or the [proofs directory](../proofs), run the companion checks and the underlying certificate with Python 3.10 or newer.

~~~sh
python -I -S -B a2_moment_verify_all.py --with-base
~~~

The final line is `MOMENT_CHECKS_PASSED`. [Back to the research overview](../README.md)
