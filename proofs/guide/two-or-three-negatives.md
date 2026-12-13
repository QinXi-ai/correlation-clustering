# Independent verification for triples with two or three negative pairs

[Overview](../../README.md) · [Proof index](../README.md) · [Original](../a2_gapexp_multi.md)

This checks the signed-triple inequality over the entire stated domain
with at least two negative pairs. It uses the pivot parameters of the
[prefix reduction](reduction.md), in particular
$`V_-(y)=0.4114-0.0677y-0.73y^2`$. The degree-eight budgets include the
additional saving with $`\lambda=3/500`$. No optimizer, saved
subdivision tree or other program is required.

~~~powershell
python -S -u a2_gapexp_multi.py
~~~

The [verifier](../a2_gapexp_multi.py) uses Python integers and rational
arithmetic throughout. All finite decimals below are exact.

## A polynomial lower bound

Using the Taylor lower polynomial $`P`$ and its shifted version $`P_*`$
from the prefix reduction, the verifier forms

```math
\begin{aligned}
B_+(y)&=\tfrac13(1-y)[4+2(1-2y)P_*(2-y)]
                  -\tfrac3{500}(1-y)(y-1/2)^2,\\ B_-(y)&=\tfrac13 y[4+(5-4y)P(2-y)]-\tfrac3{500}y,\qquad
G_\sigma(y)=-B_\sigma'(y).
\end{aligned}
```

The correction preserves $`B_+(1/2)`$ and $`G_+(1/2)`$, and gives
$`G_+(1)=123038094083/144000000000`$.

Denote the three overlaps by $`a,b,c`$. The term of the cyclic sum with
opposite edge $`c`$ has arms $`a,b`$. At least one arm is negative, so
$`E=0`$. Put $`K=t-ab`$. This leaves the joint and covariance quantities

```math
J=m_am_b+d_ad_b K,\qquad Q=\frac43 H_aH_b K.
```

The row reset term is

```math
Z=\frac12 V_c[G_a(t-cb)+G_b(t-ca)].
```

We use the same expressions under cyclic permutation.

With three negatives order the overlaps $`a\le b\le c`$. There are no row
copy terms, since $`u_-=0`$. For the sum, which is affine in $`t`$,
we verify both endpoints of the enlarged interval $`0\le t\le a`$.

With two negatives, label them $`a\le b`$ and let $`c`$ be positive.
Every feasible triple satisfies $`0\le b-a\le1-c`$ and
$`\max(0,b+c-1)\le t\le a`$. We check both endpoints even if the
actual interval is smaller. Only the row copy term opposite $`c`$ can
be nonzero. The derivative $`G_-'`$ is positive on $`[0,0.705]`$,
as verified from its univariate Bernstein coefficients. Hence

```math
U=u_+(c)\frac{(b-a)(G_-(b)-G_-(a))}{1-c}
       \le u_+(c)(G_-(b)-G_-(a)).
```

At $`c=1`$ we have $`a=b`$, and both sides vanish under the convention
in the reduction. Since the score subtracts $`U`$, using the right side
gives a lower bound everywhere without any division by $`1-c`$.

Split each negative coordinate at $`0.28`$ and the positive coordinate
at $`0.5,0.815`$, respecting the admissible intervals. Each cell is an
intersection of closed halfspaces, including the chosen lower endpoint's
condition on $`b+c`$ when there are two negatives. The formula on each
cell is polynomial. The degrees of $`m,d,H,V,u,B,G`$ are at most
$`4,3,4,2,2,8,7`$ respectively. Thus $`J`$ has degree at most eight,
$`Q`$ at most ten, $`Z`$ at most eleven and the polynomial lower bound
has degree at most sixteen.

## Exact coverage and coefficient signs

The verifier computes the vertices of each cell from all independent
triples of boundary equations using Cramer's rule. It cones the facets
not containing a fixed vertex from that vertex. On each such facet it
cones the edges not containing a fixed facet vertex. Convexity gives a
cover by tetrahedra with disjoint interiors. Lower-dimensional boundaries
are included by continuity. An additional check sums exact determinant
volumes. With $`q=0.705`$, the three-negative domain has volume $`q^3/6`$
per endpoint. With $`l=0.165`$, the two-negative domain has volume

```math
\int_0^q\int_0^b (1-l-b+a)\,da\,db
   = (1-l)q^2/2-q^3/6
```

per endpoint. The portion with $`b+c\ge1`$ has volume $`q^3/6`$.
The measured sums agree in every case.

Let $`p_0,\ldots,p_3`$ be the vertices of a tetrahedron and $`q_0`$
a common denominator of their coordinates. For a nonzero quadruple
$`x`$ of nonnegative integers put $`D=q_0\sum_i x_i`$,
$`Y=q_0\sum_i x_i p_i`$. Evaluate the lower bound at $`Y/D`$, with the
chosen affine endpoint for $`t`$. To see the exact scaling in the code,
let $`A,C`$ be common coefficient denominators for $`(m,d,H,V,u)`$
and $`(B,G)`$ respectively. The arm fields are multiplied as follows.

| Field | $`m`$ | $`d`$ | $`H`$ | $`V,u`$ | $`B`$ | $`G`$ |
|---|---:|---:|---:|---:|---:|---:|
| Scale | $`AD^4`$ | $`AD^3`$ | $`AD^4`$ | $`AD^2`$ | $`CD^8`$ | $`CD^7`$ |

Consequently the integer returned by the formula is the polynomial lower
bound times $`6CA^2D^{16}`$. As a function of $`x`$ it is homogeneous of
degree sixteen. Its value at the origin is zero.

Evaluate this form on all 4,845 integer quadruples with nonnegative
entries of sum at most sixteen. For each multi-index $`k`$ of sum
sixteen, the mixed forward difference $`\Delta^k P(0)`$ is the
coefficient of $`x^k`$ times $`\prod_i k_i!`$. Every other monomial has a
smaller exponent in at least one of the four coordinates and contributes
zero. Equivalently this difference is $`16!`$ times the corresponding
Bernstein coefficient. The verifier checks all signs and reconstructs an
evaluation outside the grid at $`(2,3,5,7)`$ on every tetrahedron.

| Negative pairs | Tetrahedra | Coefficients | Zero | Negative |
|---|---:|---:|---:|---:|
| Two | 102 | 98,838 | 152 | 0 |
| Three | 16 | 15,504 | 75 | 0 |

No further subdivision is needed. Nonnegative coefficients imply that
the homogeneous form is nonnegative for all nonnegative real coordinates.
This proves the two claimed cases, including all one-sided limits at
zero overlaps and repeated endpoints.

The script also checks the seven logarithm floors in (8) by a rational
series remainder, the two strict sign-domain exclusions, $`G_+(1)>0`$,
agreement at branch endpoints, and all hit and miss probabilities used
above. It derives the score from the scalar expressions without importing
the main certificate code.
