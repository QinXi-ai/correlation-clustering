# Three conditional samples give four thirds for arbitrary clique covers

[Overview](../../README.md) · [Proof index](../README.md) · [Original](../a2_majority_cliques.md)

**Theorem.** Let $`G=(V,E^+)`$ be any finite simple graph. All nonedges are
negative. Give the vertices arbitrary positive weights $`w_i`$, and a pair
$`ij`$ weight $`w_i w_j`$. Let $`z_C\ge0`$ satisfy
$`\sum_{C\ni i} z_C=1`$ for every $`i`$. Assume only that every positive-mass
column induces a clique of $`G`$. Write $`y_{ij}=\sum_{C\supseteq\{i,j\}}z_C`$.
There is a partition into positive cliques which cuts positive weight at most

```math
\frac43\sum_{ij\in E^+}w_iw_j(1-y_{ij}).
```

The sizes, intersections, masses and number of cliques are unrestricted.
In particular the clique-column LP for Cluster Deletion has gap at most
$`4/3`$. In the original correlation clustering problem the same upper
bound follows whenever **at least one** unrestricted optimum has
$`\sum_{ij\in E^-}w_i w_j y_{ij}=0`$. Both conclusions concern the full input,
including the costs of all positive pairs with zero overlap.

## Rounding

Pick a pivot $`u`$ from the remaining vertices with probability proportional
to $`w_u`$. Draw **three independent columns with replacement** from the
probability distribution $`(z_C:C\ni u)`$. Output all remaining vertices
that occur in at least two draws, and repeat. The pivot is always output.
Two subsets of at least two positions in a set of three intersect, so every
output part is a clique. Restricting columns to survivors preserves all
overlaps on the surviving vertices.

The argument follows the conditional pivot and variance method of
[García-Soriano and Schohn, section on rounding the cluster LP](https://arxiv.org/abs/2607.27829v3).
Here the inclusion decision is a majority of three common draws. The
certificate uses three covariance powers and the entire $`4/3`$ budget.

## The one-step inequality

It suffices to consider an arbitrary remaining set of total weight $`W`$.
Let $`B_{vw}=4(1-y_{vw})/3`$ on positives and $`B_{vw}=4y_{vw}/3`$ on
negatives. A pair releases its budget when at least one endpoint is output.
Set $`y_{vv}=1`$ and treat equal endpoints as positive. For an ordered
triple $`u,v,w`$, abbreviate $`a=y_{uv}, b=y_{uw}, c=y_{vw}`$,
$`t=\sum_{C\supseteq\{u,v,w\}} z_C`$. Write

```math
m(a)=3a^2-2a^3,\qquad
 J=3t^2-2t^3+6t(a-t)(b-t),\qquad P=m(a)+m(b)-J.
```

In a round pivoting at $`u`$, the inclusion probability of $`v`$ is $`m(a)`$.
The two endpoints are both included with probability $`J`$. This requires
at least two joint hits, or one joint hit, one $`v`$-only hit and one
$`w`$-only hit in some order. Thus $`P`$ is the probability of deciding
the pair. Its expected budget minus payment is

```math
D_u(v,w)= B_{vw}P-
 \begin{cases}P-J&vw\in E^+,\\ J&vw\in E^-.\end{cases}
```

This formula includes repeated indices. In particular $`D_u(v,v)=0`$.
The total expected surplus in the round is
$`\sum_{u,v,w} w_u w_v w_w D_u(v,w)/(2W)`$.

For $`x=2a-1`$ define

```math
\begin{aligned}
 h_1(x)&=\frac{1+x}{2}
    \left(1-\frac{3x}{4}+\frac{x^2(-137+282x-160x^2)}{200}\right),\\ h_2(x)&=\frac{x(540+53x)}{1000},\qquad
 h_3(x)=\frac{1+x/4}{\sqrt{12}} .
\end{aligned}
```

Let

```math
V_u(v,w)=\sum_{k=1}^3 h_k(2a-1)h_k(2b-1)\,[4(t-ab)]^k .
```

For fixed $`u`$ the matrix $`4(t-ab)`$ indexed by $`v,w`$ is a covariance
matrix of $`2\mathbf1_{v\in C}`$ in a single conditional draw. Its entrywise
$`k`$th power is positive semidefinite. Equivalently, use the Gram matrix
of products of $`k`$ independent centered copies. Multiplication on both
sides by the diagonal matrix of $`h_k`$ preserves this property. It follows
that $`\sum_{v,w}w_vw_w V_u(v,w)\ge0`$.

The local inequality verified below is

```math
\sum_{\rm cyclic}\big(D_u(v,w)-V_u(v,w)\big)\ \ge\ 0. \tag{1}
```

The weights $`w_u w_v w_w`$ are unchanged by the cyclic permutations.
Summing (1) over all ordered triples therefore proves the one-step
inequality. Summing the conditional expectations over the rounds proves
the theorem, since each pair releases its budget exactly once. Alternatively
enumerate all pivot and draw choices and take any with nonnegative actual
surplus. There are finitely many choices and the expectation guarantees
existence.

## Exact verification of the continuum

In the all-positive case relabel the three overlaps so $`a\le b\le c`$.
The full local domain obeys

```math
0\le t\le a\le b\le c,\qquad b+c-t\le1 .
```

Its barycentric coordinates are
$`(1-b-c+t,c-b,2(b-a),2(a-t),t)`$ at the five vertices

```math
(0,0,0,0),\quad (0,0,1,0),\quad(0,1/2,1/2,0),\quad
 (1/2,1/2,1/2,0),\quad(1,1,1,1).
```

With a negative pair put its overlap first. Then $`a=t=0`$.
If the two other pairs are positive this gives the face on the first
three vertices. With two or more negative pairs the entire cyclic sum
is zero. The cases with repeated vertices are included.

The left side of (1) is a polynomial of degree at most 12. Substituting
barycentric coordinates, homogenize to degree 12 by multiplying each
lower homogeneous part by the appropriate power of the coordinate sum.
Nonnegative coefficients imply nonnegativity on the simplex. Some of
the coefficients have mixed signs before subdivision. An edge cut at
an internal rational point gives two child simplices covering the parent.
The saved binary trees record just the edge and cut ratio at each split.

| Domain | Leaves | Maximum depth | Coefficients checked on leaves |
|---|---:|---:|---:|
| One zero-overlap negative pair | 2 | 1 | 182 |
| Three positives | 174 | 20 | 316,680 |

The [certificate search](../a2_majority_certificate.py) uses the equivalent
joint formula

```math
J=m(a)m(b)+
 \frac{3(1-x^2)(1-y^2)r+3xy r^2+r^3}{16},
 \qquad x=2a-1,\quad y=2b-1,\quad r=4(t-ab).
```

It computes the root polynomial over the rationals and carries out rational
de Casteljau subdivision using scaled integers.

The [standalone replay](../a2_majority_audit.py) uses only the Python standard
library and the [two subdivision trees](../a1_search_results/a2_majority_tree.json).
It reconstructs both children at every split, checks that the trees are
complete, and uses the direct joint-hit probability above at each leaf.
It evaluates the homogeneous polynomial on all nonnegative integer vectors
of coordinate sum at most 12. For a multi-index $`k`$ of sum 12 the forward
difference $`\Delta^k p(0)`$ is the coefficient of $`z^k`$ times
$`\prod_i k_i!`$, since every other degree-12 monomial has a smaller
exponent in some coordinate. All 316,862 signs pass. This second calculation
uses 1,077,622 integer evaluations and no inherited polynomial coefficients.

~~~powershell
python -u a2_majority_certificate.py
python -I -S -u a2_majority_audit.py
~~~

## Boundary of this certificate

For three negative pairs with $`a=b=c=t=1/2`$, use one common column of
mass $`1/2`$ and the three singleton columns of mass $`1/2`$. Each
$`D_u=-1/6`$ and $`V_u=1/3`$. Thus (1) fails on a feasible signed triple.
The graph itself has zero optimum. This local obstruction only concerns
the certificate. The unrestricted problem can require mixed columns, as
already happens on a positive $`K_4`$ missing one edge, whose full column
costs one while a partition into positive cliques costs at least two.
