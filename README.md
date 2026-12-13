# The sharp 4/3 gap of the cluster LP

[**Main paper (PDF)**](a2_four_thirds_paper/four_thirds.pdf) · [Proof guide](proofs/README.md) · [Archive (ZIP)](https://github.com/QinXi-ai/correlation-clustering/raw/main/a2_line_moment_paper/a2_proofs.zip) · [Reproduce](#reproduce) · [中文](README.zh-CN.md) · [![Proof checks](https://github.com/QinXi-ai/correlation-clustering/actions/workflows/verify.yml/badge.svg?branch=main)](https://github.com/QinXi-ai/correlation-clustering/actions/workflows/verify.yml)

In **correlation clustering**, a partition pays one for every positive pair it separates and every negative pair it joins. The cluster LP lets each vertex split its membership among several clusters. How much can that freedom save?

**At most one quarter of the optimal partition cost.** Our computer-assisted proof gives $L \ge 3I/4$ on every finite complete signed graph, where $I$ is the minimum number of disagreements and $L$ is the cluster LP optimum. No finite instance with $L>0$ attains equality, yet the supremum of $I/L$ is exactly $4/3$.

<picture>
  <source media="(max-width: 600px)" srcset=".github/line-graphs-mobile.svg">
  <img src=".github/line-graphs.svg" alt="Two half-weight stars in K8 share one edge. The ratio I/L rises from 1 at m = 5 through 107/84 at m = 8 and tends to 4/3." width="100%">
</picture>

**One edge, two stars.** In the [example of Cao et al.](https://arxiv.org/abs/2404.17509), the items are the edges of $K_m$. Pairs that meet are positive. All others are negative. Give each full star mass $1/2$. The white edge gets half its coverage from each highlighted star. A partition must choose just one cluster for that edge.

For $m=8$, the LP pays **84** and the best partition pays **107**. For every $m\ge 5$, [Section 8](proofs/a2_four_thirds_paper/lower.tex) gives an exact count. With $T=\binom{m}{3}$,

$$
L=\frac{3T}{2},\qquad I=2T-5,\qquad \frac{I}{L}=\frac43-\frac{10}{3T}.
$$

The difference $4L/3-I$ stays at five as the graph grows. Over **all** instances on $n$ items, the [worst gap](proofs/a2_four_thirds_paper/finite.tex) is $4/3-\Theta(n^{-3/2})$.

## How the upper bound works

1. **Stop sampling early.** [Section 2](proofs/a2_four_thirds_paper/budget.tex) stops the random cluster process at a fixed time. It assigns a budget to each pair that survives.
2. **Change one row of the cover.** [Section 3](proofs/a2_four_thirds_paper/reduction.tex) minimizes the residual budget. [Two changes to one vertex's memberships](proofs/guide/reduction.md) give inequalities that, together with a shared random threshold, reduce the proof to signed triples.
3. **Check a continuous domain.** [Section 4](proofs/a2_four_thirds_paper/parameters.tex) and [Section 5](proofs/a2_four_thirds_paper/certificate.tex) specify rational polynomials and prove their nonnegativity on [867 tetrahedral pieces](proofs/guide/certificate.md). [Appendix A](proofs/a2_four_thirds_paper/reproduction.tex) gives the data for rebuilding the certificate.

The [direct expansion](proofs/a2_prefix_certificate.py) checks 620,300 coefficients. An [independent checker](proofs/a2_prefix_replay.py) reconstructs 732,134 coefficients at higher degrees by finite differences. The two arrays agree term by term after degree elevation and normalization.

## Reproduce

From a clone or the extracted [proof archive](a2_line_moment_paper/a2_proofs.zip), run the following with **Python 3.10+**. Only the standard library is required. The checks run offline.

~~~sh
python -I -S -B a2_line_verify_all.py --all
~~~

Look for `ALL_THREE_CHECKS_PASSED`. The programs verify the finite certificates and test the rounding implementations. The reduction from arbitrary graphs to signed triples is a mathematical argument in the main paper.

<details>
<summary><strong>Check just the main inequality or verify the archive digest</strong></summary>

In a clone, enter the [proofs](proofs) directory first. In the extracted archive, stay in its root. Either command below can be run independently.

~~~sh
# Reconstruct the certificate from the geometric data.
python -I -S -B -O a2_prefix_replay.py

# Read the subdivision tables directly from the TeX source.
python -I -S -B -O a2_prefix_manuscript_check.py
~~~

SHA-256 of `a2_proofs.zip`

~~~text
9e3461b696c1a1064de496da6bf539572bb7249a0e5107e857f9e8e5351c4cb7
~~~

[Manifest](proofs/A2_SHA256SUMS) · [Reproduction guide](proofs/guide/cluster-lp.md) · [Linux log](proofs/a1_search_results/a2_prefix_validation.txt) · [Windows log](proofs/a1_search_results/a2_line_archive_replay.txt)

</details>

## Can a stronger relaxation beat 4/3?

[**Pair moments and a correlation clustering approximation below four thirds**](a2_moment_paper/moments.pdf) adds triangle partition laws and a positive semidefinite matrix of pair moments. For the stronger value $L_\triangle$, the manuscript proves $I\le (4/3-2\cdot 10^{-22})L_\triangle$. The improvement is theoretical. The [code](proofs/guide/pair-moments.md) checks parts of the argument and omits the full graph-input algorithm.

[**Pair moments on line graphs**](a2_line_moment_paper/line_moments.pdf) returns to the family pictured above. The limiting ratio drops from $4/3$ to $(9+\sqrt{17})/12$ for the stronger relaxation. The [proof of this limit](proofs/a2_line_moment_paper/complete.tex) is analytic.

## Questions and corrections

All three manuscripts are awaiting peer review. We welcome independent checks, simpler arguments and counterexamples to individual steps. [Open an issue](https://github.com/QinXi-ai/correlation-clustering/issues/new) with the manuscript and equation number, or the command and output you obtained.

[Main paper source](proofs/a2_four_thirds_paper/four_thirds.tex) · [Companion source](proofs/a2_moment_paper/moments.tex) · [Line graph note source](proofs/a2_line_moment_paper/line_moments.tex) · [Original research snapshot](https://github.com/QinXi-ai/correlation-clustering/tree/c3a625c542d5da6e9ac63d13bb5ccf9951e1b54d)
