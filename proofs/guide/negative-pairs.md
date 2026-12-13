# Independent checks of the signed regions containing negative pairs

[Overview](../../README.md) · [Proof index](../README.md) · [Original](../a2_signedmaj_one_negative.md)

The [reduction](reduction.md) asks for a nonnegative cyclic
sum in its equation (7). The [standalone checker](../a2_signedmaj_one_negative.py)
proves this on the entire region with exactly one negative pair. It uses
Python integers and rational numbers and has no local imports, saved
polynomial tables or solver inputs.

The [companion checker](../a2_signedmaj_several_negative.py) uses the same
integer arithmetic to cover the two- and three-negative regions.

Write $`a`$ for the negative overlap and $`b\le c`$ for the two positive
overlaps. The domain is

```math
0\le a\le .705,\qquad .165\le b\le c\le1,\qquad
 c\le1-|a-b|,\qquad
 \max(0,\max(a,b)+c-1)\le t\le\min(a,b).
```

All terminating decimals denote rationals. The functions are those of
the reduction at $`h=1.7161`$, including
$`V_-(a)=.4114-.0677a-.73a^2`$.
The checker verifies the probability bounds at the polynomial pieces
and a rational lower bound for the logarithm used in the budgets.

## The two possible threshold orders

Let $`p,q`$ be the negative arm's hit and miss probabilities,
$`m_a=ap+(1-a)q`$, and $`d_x=\mathbf1_{\{x>1/2\}}`$ for positive arms.
Write $`r_b,r_c`$ for the positive cutoffs. Set $`l=\min(r_b,r_c)`$.
Conditioning first on the uniform threshold gives the three joint
probabilities

```math
\begin{aligned}
 J_{bc}={}&l d_b d_c+(r_b-l)d_b c+(r_c-l)d_c b
           +(1-r_b-r_c+l)t,\\ J_{ax}={}&r_x d_x m_a+(1-r_x)\big[tp+(x-t)q\big],
                \qquad x\in\{b,c\}.
\end{aligned}
```

For example, in the first formula the two arms use the same draw when
the threshold exceeds both cutoffs. The last probability is then $`t`$.
These formulas give a separate calculation of the joint law from the
covariance expansion in the reduction.

Insert these values into the three expected surpluses and subtract the
three covariance terms, using $`l-r_b r_c`$ for the only potentially
nonzero threshold covariance. Subtract also

```math
\frac{V_-(a)}2\{G_b(t-ac)+G_c(t-ab)\}
 +u_b\frac{(G_a-G_c)(a-c)}{1-b}
 +u_c\frac{(G_a-G_b)(a-b)}{1-c}.
```

The resulting scalar is affine in $`t`$. We check both ends of its
interval. For each end we check **both** substitutions $`l=r_b`$ and
$`l=r_c`$ on the entire piece. One of the two is the true expression
at every point. This avoids solving for the order of two cubic cutoffs.

Where a positive variable $`x`$ belongs to $`[.815,1]`$, multiply by
$`1-x`$ to clear its corresponding denominator. Below $`.815`$, the
transfer $`u_x`$ vanishes. The bound $`b\le(1+a)/2<1`$ always holds.
If $`c=1`$, feasibility forces $`a=b`$ and $`t=a`$. The inequality for
this face follows by keeping $`a=b,t=a`$ fixed and letting $`c`$ increase
to one. The numerator containing $`a-b`$ is identically zero along this
path, in agreement with the convention of the reduction at $`c=1`$.

## Exact covering and coefficient signs

Split $`a`$ at $`.28`$, and $`b,c`$ at $`.5,.815`$. Two additional
linear cuts choose the order of $`a,b`$ and the sign of
$`\max(a,b)+c-1`$. Each resulting piece is a convex polytope.
The checker enumerates all intersections of triples of its bounding
planes and retains every feasible vertex. To triangulate each
full-dimensional piece, choose a vertex, take the facets avoiding it,
and join the vertex to each triangulated facet. On each polygonal
facet use the same construction from its first vertex to every edge
avoiding it. A ray from the chosen vertex through an interior point
meets such an opposite facet. This gives a covering with disjoint
interiors. Closure includes the lower-dimensional pieces, since the
actual probability law is continuous at the cutoffs and the singular
face has already been handled.

There is a second check of the volume. For $`L=.165`$ and $`A=.705`$,
integrating the length $`1-|a-b|-b`$ in the $`c`$ direction gives

```math
\int_0^A\int_L^{(1+a)/2}(1-|a-b|-b)\,db\,da
 =\frac{(1+A-2L)^3-(1-2L)^3}{12}
  -\frac{(A-L)^3}{3}
 =\frac{4450641}{32000000}.
```

For each tetrahedron write every coordinate as its linear form in
the four barycentric variables. The arithmetic keeps homogeneous
polynomials throughout. At addition the lower degree is raised by
powers of the sum of the barycentric variables, which equals one.
Multiplication adds exponent vectors. In the implementation each
vector is packed in base 64 and all degrees are checked to be below
64. All common denominators are positive. A nonnegative integer
numerator for every coefficient proves nonnegativity throughout
the tetrahedron. A further exact check at each centroid compares the
homogeneous evaluation against direct scalar arithmetic.

| Quantity | Count |
|---|---:|
| Tetrahedra | 116 |
| Homogeneous polynomials | 464 |
| Maximum total degree | 16 |
| Positive coefficients | 397,102 |
| Zero coefficients | 562 |
| Negative coefficients | 0 |

No further subdivision is needed. Run from `proofs/` or the extracted supplement with Python 3.

~~~powershell
python -I -S a2_signedmaj_one_negative.py
~~~

## Two and three negative pairs

With at most one positive pair, the two arms at a root cannot both be
positive. The shared-threshold covariance is therefore zero. The
positive arm, if present, has hit and miss probabilities
$`1-r+r\mathbf1_{\{y>1/2\}}`$ and $`r\mathbf1_{\{y>1/2\}}`$.
Given any two arms with overlaps $`a,b`$, hit probabilities $`p_a,p_b`$
and miss probabilities $`q_a,q_b`$, the direct joint probability is

```math
t p_a p_b+(a-t)p_aq_b+(b-t)q_ap_b+(1-a-b+t)q_aq_b.
```

The companion checker takes two negative overlaps in increasing order.
The remaining overlap $`x`$ is positive for two negative pairs, and is
the least of all three for three negative pairs. For a positive $`x=1`$,
the negative overlaps coincide, so the same fixed-equal-arms limit as
above handles the denominator. There is no denominator to clear with
three negative pairs.

The exact volumes can be found by subtracting three disjoint invalid
regions from the corresponding boxes before division by the symmetry
factor. For the box $`[L,1]\times[0,A]^2`$ the region where the negative
overlaps sum to more than $`1+x`$ has volume
$`(2A-1-L)^3/6`$. Each region where the positive overlap and one
negative overlap sum to more than one plus the third overlap has volume
$`A^3/6`$, since $`1-A>L`$. Divide the remaining volume by two.
For $`[0,A]^3`$ each invalid region has volume $`(2A-1)^3/6`$.
Divide the remaining volume by six. The exact checker compares these
integrals with the sums of the tetrahedron volumes.

| Negative pairs | Volume | Tetrahedra | Polynomials | Degree at most | Positive coefficients | Zero coefficients |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | $`14196671/96000000`$ | 83 | 166 | 16 | 137,704 | 200 |
| 3 | $`2527537/48000000`$ | 21 | 42 | 15 | 34,201 | 71 |

Both checks finish without any negative coefficients or further
subdivision. The companion script imports the first checker from its
own directory.

~~~powershell
python -S a2_signedmaj_several_negative.py
~~~
