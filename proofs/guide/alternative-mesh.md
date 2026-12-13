# Exact verification of the signed local inequality

[Overview](../../README.md) · [Proof index](../README.md) · [Original](../a2_optex_certificate.md)

This is an independent check of (7) in
[the prefix reduction](reduction.md) with the rational budgets
and trial functions given there. In particular the coefficient of $`y^2`$
in $`V_-(y)`$ is $`-0.73`$. The [integer verifier](../a2_optex_positive.py) and
[geometry and formula audit](../a2_optex_crosscheck.py) use only the Python
standard library. The argument below explains why the integer tests cover
the full real domain.

## Domain

The cyclic sum is invariant under any permutation of the vertices because
its individual terms are symmetric in their two arms. Sort the three
overlaps as $`a\le b\le c`$, preserving each sign with its overlap. Test all
eight sign strings in this order. The domain within each signing is a
convex polytope specified by these inequalities, the individual ranges
$`[0.165,1]`$ on positives and $`[0,0.705]`$ on negatives, and
$`b+c\le 1+a`$. For each point it suffices to test

```math
t=\max(0,b+c-1)\quad\text{and}\quad t=a .
```

Subdivide every positive coordinate at $`0.5,0.815`$, every negative
coordinate at $`0.28`$, and cut along $`b+c=1`$ whenever the lower endpoint
changes formula. Also separate the sides of $`x+y=1`$ for pairs of positive
coordinates with one in $`[0.165,0.5]`$ and the other in $`[0.5,1]`$.
Within each cell the two choices of $`t`$ are affine. At overlapping
endpoints the formulas agree. In particular the threshold probability
is zero at $`0.5`$, so the threshold decision at this point is irrelevant.

The function `tetrahedra` solves all triples of bounding planes, retains
the vertices satisfying all inequalities, and triangulates by coning
from one vertex to the facets not containing it. Each facet is
triangulated from one of its vertices in the same way. The audit checks
that all tetrahedra are nondegenerate and inside the stated domain, and
that every two in a fixed signing admit an integer separating plane.
It independently integrates the volume of each signing. For fixed $`b`$
the upper bound for $`a`$ is $`m=\min(b,u_a)`$, with $`\ell_i,u_i`$ the
coordinate endpoints. The interval for $`c`$ goes from
$`L=\max(b,\ell_c)`$ to $`H=\min(u_c,1+u_a-b)`$. If $`H>L`$ and $`m>\ell_a`$
the section has area

```math
(m-\ell_a)(H-L)-
 \frac{(H-z)_+^2-(L-z)_+^2}{2},\qquad z=1+\ell_a-b .
```

Otherwise its area is zero. This piecewise quadratic integrates exactly
by Simpson's rule between crossings of the affine boundaries.
The total tetrahedral volume equals the integral for each signing. As
the domains are full dimensional and the tetrahedra closed, disjoint
interiors and equality of volumes imply coverage including boundaries.

## Removing the piecewise minimum

Multiply the cyclic sum by
$`\Phi=\prod_{x\text{ in a positive top interval}}(1-x)`$, taking the top
interval to be $`[0.815,1]`$. This clears every denominator in the row
variation terms. The case of a vanishing factor is addressed below.

The only remaining piecewise quantities on each cell are the minima
$`\min(r_a,r_b)`$ and their cyclic counterparts. Their coefficients are
polynomials, and no term contains a product of two such minima. A
negative arm has $`r=0`$, and an arm on the top positive interval has
$`r=1`$, so in both cases $`\min(r_a,r_b)-r_ar_b=0`$.

Write $`R_L(u)`$ and $`R_H(v)`$ for the two positive threshold polynomials,
with $`u=1-2a`$ for the low arm and $`v=2b-1`$ for the middle arm. Use the
polynomial $`R_H`$ without clipping when evaluating it outside the middle
interval in an auxiliary bound. It is increasing on $`[0,\infty)`$ and
$`R_H(u)\ge R_L(u)`$ there. Two middle arms are therefore ordered by their
overlaps. For a low and a middle arm with $`v\ge u`$ the minimum equals
$`R_L(u)`$. When $`v\le u`$ we can choose between two valid tests.

1. Test both branches $`R_L(u)`$ and $`R_H(v)`$.
2. Test both endpoints of the enclosing interval
   $`[R_H(v)-R_H(u)+R_L(u),R_H(v)]`$.

The lower endpoint of this interval is at most each actual branch by
monotonicity and dominance. Its width is of order $`u^2`$ near zero.
Two low arms use the first test. For either test, a fixed order can
also be certified directly by the sign of all Bernstein coefficients
of the cubic difference on the tetrahedron.

Each chosen test bounds the minimum at every point of the tetrahedron.
Affineness in each minimum then reduces the proof to all combinations
of endpoints. In the implementation the first branch is the base
polynomial and each possible replacement contributes an additive
difference. Once one test per minimum has been fixed on the whole
tetrahedron, the smallest coefficient among the combinations at a
given position equals its base coefficient plus the sum of the negative
parts of the differences at that position. Every position must pass.

## Integer polynomial check

Use barycentric variables $`z_0,\ldots,z_3`$ with sum one. To add two
homogeneous polynomials of different degrees, first multiply the lower
degree polynomial by the appropriate power of $`\sum_i z_i`$. Products
are ordinary coefficient convolutions. All arithmetic is exact, and a
common positive denominator is used across the base and difference
polynomials. For a polynomial of degree $`D`$ with ordinary coefficient
$`p_\alpha`$ at $`z^\alpha`$, store the integer obtained by scaling
$`p_\alpha\prod_i\alpha_i!`$ by that denominator. Thus the array is a
positive multiple of its Bernstein coefficients. Nonnegative entries
give nonnegativity on the entire simplex.

When a test fails, bisect an edge. On each coefficient line for the
two corresponding variables, de Casteljau subdivision replaces adjacent
entries by their arithmetic mean. The two edges of the resulting
triangular array give the restrictions to the two children. The code
uses sums and powers of two to leave a common multiplier $`2^D`$ at both
children. A depth or node limit causes failure, never acceptance.

When $`\Phi>0`$ this proves the desired inequality. For $`c=1`$, feasibility
implies $`a=b=t`$. If $`a<1`$, keep $`a=b=t`$ fixed and take $`c`$ to one from
below. The apparent singularity in the $`c`$ term is identically zero
on that path, including when the other two signs differ. Its prescribed
value is zero at the endpoint. All other terms converge. If $`a=b=c=1`$,
all signs are positive and all terms vanish by direct substitution.

## Replay

From `proofs/` or the extracted supplement, run both commands without Python optimization
flags so the assertions are active.

~~~powershell
python -S -u a2_optex_positive.py all
python -S -u a2_optex_crosscheck.py
~~~

| Signs in overlap order | Initial tetrahedra | Both endpoint tests | Leaves | Maximum depth |
|---|---:|---:|---:|---:|
| $`+++`$ | 42 | 84 | 131 | 7 |
| $`++-`$ | 21 | 42 | 42 | 0 |
| $`+-+`$ | 69 | 138 | 138 | 0 |
| $`+--`$ | 17 | 34 | 34 | 0 |
| $`-++`$ | 55 | 110 | 110 | 0 |
| $`-+-`$ | 31 | 62 | 62 | 0 |
| $`--+`$ | 43 | 86 | 86 | 0 |
| $`---`$ | 21 | 42 | 42 | 0 |
| **Total** | **299** | **598** | **645** | **7** |

There are 2, 4, 485 and 154 leaves of degree 13, 15, 16 and 17
respectively. The total number of leaf coefficient positions is
$`\sum_D n_D\binom{D+3}{3}=649909`$. The companion audit also checks the
budget coefficient floors and compares each of the 598 initial
polynomial tests at seven rational points to direct enumeration of
the four draw outcomes and the shared threshold intervals. All 4,186
exact comparisons pass. These comparisons test the formula construction.
The proof for the continuum comes from the coefficient signs.

This verifies (7) for the specified functions. The reduction theorem
therefore gives $`3I\le4L`$ for arbitrary positive product weights.
