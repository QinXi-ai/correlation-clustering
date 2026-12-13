# A finite rational certificate for the signed triple inequality

[Overview](../../README.md) · [Proof index](../README.md) · [Original](../a2_prefix_certificate.md)

We verify (7) of the [prefix proof](reduction.md) on its full continuous domain. The coordinate in each of the three positions carries its sign. All constants are the exact rational numbers specified in that proof. Two implementations below use different polynomial bases, different ways to calculate the joint selection probabilities and different ways to check the domain. A [third calculation](alternative-mesh.md) also changes the mesh and the bounds on the minima.

## Replay options

Run in `proofs/` or in the extracted supplement with Python 3.10 or newer. No package installation, solver, optimization run or graph census is needed.

~~~powershell
python -I -S -O a2_prefix_replay.py
python -I -S -O a2_prefix_certificate.py
python -I -S -O a2_prefix_consistency.py
python -I -S -O a2_prefix_manuscript_check.py --mesh a1_search_results/a2_prefix_mesh.json
~~~

The first command needs only [the checker](../a2_prefix_replay.py) and [the mesh](../a1_search_results/a2_prefix_mesh.json). The second command reconstructs the proof without reading data. Its modules are [signed polynomials](../a2_prefix_polys.py), [domain](../a2_prefix_domain.py) and [Bernstein arithmetic](../a2_prefix_bernstein.py).

The [comparison](../a2_prefix_consistency.py) raises the generator's polynomials to the replay degree, undoes the different factorial conventions and divides each vector by the positive greatest common divisor of its entries. All 732,134 positions agree exactly. Six invalid controls test overlapping and incomplete meshes, malformed trees and a missing required split.

The [manuscript check](../a2_prefix_manuscript_check.py) reads both tables in the [paper](../a2_four_thirds_paper/four_thirds.pdf) from their TeX sources. It reconstructs 78 full-dimensional cells by successive clipping, then expands the homogeneous polynomials directly on the leaves. It checks both sets of counts using exact division and degree elevation. The formulas are independently transcribed in the script. Omitting the optional mesh comparison makes this check independent of all stored JSON.

For automatic reconstruction and comparison of both JSON files, use the [full verification driver](../a2_prefix_verify_all.py). It writes regenerated data to a temporary directory and compares the parsed JSON so line endings do not matter.

~~~powershell
python -I -S a2_prefix_verify_all.py
~~~

## 1. A polyhedral cover

The local score is the sum over three possible pivots, with arms unordered. We may sort the overlaps as $`a\le b\le c`$ and allow all eight sign strings. The ordered domain for each sign string is

```math
\ell_x\le x\le h_x\quad(x=a,b,c),\qquad
 a\le b\le c,\qquad b+c\le1+a.
```

Here $`(\ell_x,h_x)=(0.165,1)`$ on a positive pair and $`(0,0.705)`$ on a negative pair. These are closed ranges. The two triple-mass endpoints are $`a`$ and $`\max(0,b+c-1)`$. The expression is affine in the triple mass, including at repeated indices. It suffices to check the endpoints.

Use the following five pieces.

| Label | Sign | Overlap |
|---|---|---|
| N | negative | $`[0,.28]`$ |
| D | negative | $`[.28,.705]`$ |
| L | positive | $`[.165,.5]`$ |
| R | positive | $`[.5,.815]`$ |
| T | positive | $`[.815,1]`$ |

Split at $`b+c=1`$ and at $`x+y=1`$ for every L,R pair. All the walls are rational. Enumerate every intersection of three independent bounding planes and keep the feasible vertices. From one vertex cone the facets not containing it, and on each such facet cone its boundary edges from one facet vertex. This covers the polytope by tetrahedra. All original tetrahedral vertices have denominator dividing 1200.

The independent checker treats the mesh as untrusted data. It checks every vertex against all its bounds, as well as positivity of the absolute determinant. For each pair of distinct tetrahedra of the same signing it finds a nonzero integer linear functional with disjoint open projection intervals. This proves disjointness of their interiors. It then checks the total determinant against the following integral for each signing.

In unit coordinates hold $`b`$ fixed, put $`m=\min(b,h_a)`$, $`v=\max(b,\ell_c)`$, and let $`f(x,z)=(1-b+x-z)_+^2`$. The section is the rectangle $`[\ell_a,m]\times[v,h_c]`$ cut by $`c-a\le1-b`$. Its area is

```math
\tfrac12\{f(m,v)-f(\ell_a,v)-f(m,h_c)+f(\ell_a,h_c)\}.
```

Integrate from $`\max(\ell_a,\ell_b)`$ to $`\min(h_b,h_c)`$, splitting at $`h_a,\ell_c`$ when interior. Each truncated square has a direct cubic primitive on its positive interval. The checker uses this formula in grid units. All signs have the common strict interior point $`(.3,.4,.5)`$. A finite union of closed tetrahedra that is contained in such a polytope and has its full volume covers the polytope, including its boundary.

## 2. Eliminating the non-polynomial minimum

Only pairs of arms of types L and R can contribute nonzero $`E=\min(r_i,r_j)-r_ir_j`$, since the other probabilities are zero or one. For each pair $`i<j`$, a minimum enters the sum of scores affinely. There are no products between different minima.

Write $`s_0=1.31^3/2`$ and

```math
L(u)=s_0u-1.1368u^2-.1061u^3,\qquad
 R(u)=s_0u+.0931u^2+(50979989/50009400)u^3.
```

These symbols denote the threshold polynomials in this section. The second is increasing on nonnegative arguments and dominates the first there.

* If both arms are R, the minimum is the first threshold $`r_i`$.
* If the first is L and the second R with $`y_i+y_j\ge1`$, then $`1-2y_i\le2y_j-1`$. The minimum is again $`r_i`$.
* Otherwise put $`u=1-2y_i,\ v=|1-2y_j|`$, so $`0\le v\le u\le.67`$. Use the entire interval

```math
L(v)-v(u-v)\ \le\ \min(r_i,r_j)\ \le\ r_j .
```

  Indeed $`r_j\ge L(v)`$, and

```math
L(u)-L(v)+v(u-v)
  =(u-v)\{s_0-1.1368u-.1368v-.1061(u^2+uv+v^2)\}.
```

  The expression in braces is at least $`0.12784863`$ by evaluation at $`u=v=.67`$.

Use all Cartesian choices of endpoints of these intervals. The enclosing interval need not give achievable joint probabilities at both endpoints. Affineness suffices, whatever the sign of the multiplier of each minimum. The interval is accurate to second order near $`u=v=0`$, where a looser independent choice of two cubic branches can fail.

On a given cell multiply the score by

```math
\Phi=\prod_{k:\,k\text{ has type T}}(1-y_k).
```

This clears every denominator in the copy terms. Away from $`c=1`$, this factor is strictly positive. At $`c=1`$, feasibility forces $`a=b=t`$. For $`a<1`$ keep these three values and all signs fixed and let $`c`$ tend to one from below. Along this path the copy term opposite $`c`$ vanishes identically. The other terms converge, so the true inequality holds at the endpoint with the prescribed zero copy term. If $`a=b=c=1`$, all signs are positive and the score is zero by substitution. This particular limit is important when the signs on $`a,b`$ differ. At $`y=1/2`$ the forced bit changes but its threshold and the associated $`E`$ vanish. Other polynomial junctions agree by construction.

## 3. Certificate without external data

The [generator](../a2_prefix_certificate.py) expands the cleared score in three variables using the covariance formula for $`J`$ and exact differentiation of $`B`$. On a tetrahedron with vertices $`p_0,\ldots,p_3`$ and for a polynomial $`P`$ of total degree $`d`$, form

```math
\mathscr H(X)=D^d P\left(\frac{\sum_{i=0}^3p_iX_i}{D}\right),
 \qquad D=\sum_{i=0}^3 X_i.
```

It suffices to verify the ordinary coefficients of $`\mathscr H`$ are all nonnegative. The coordinate stored at multi-index $`\alpha`$ is a common positive multiple of the coefficient times $`\prod_i\alpha_i!`$, or equivalently of the Bernstein coefficient.

The implementation homogenizes in a fourth coordinate, then factors the matrix with columns $`(p_i,1)`$ into row permutations, shears and a diagonal matrix. A shear $`X_i\gets X_i+rX_j`$ sends the normalized coefficients on each line with fixed other exponents to $`v'_k=\sum_{l=0}^k\binom{k}{l}r^{k-l}v_l`$, with $`k`$ the exponent at $`j`$. Pascal recursion performs this transform with denominators cleared by positive factors. A negative mixed coefficient triggers a bisection. On the corresponding line take repeated adjacent averages, keeping the two boundary sequences of the de Casteljau triangle. This gives the two children. Each step checks both children and a depth violation raises an error. No region is accepted on the basis of the subdivision heuristic.

## 4. Independent evaluation and interpolation

Each mesh record contains a three-letter type string, four integer vertices in grid units, and two lists of binary trees, first for the upper endpoint and then for the lower endpoint. Alternatives are listed lexicographically over pairs $`01,02,12`$, with the lower bound first. A dot denotes a leaf. A hexadecimal digit $`4i+j`$ for $`0\le i<j\le3`$ denotes bisection of edge $`ij`$. Its first child replaces vertex $`j`$ by the midpoint, the second replaces $`i`$. A tree must end exactly at its last complete child.

The independent checker evaluates the expression anew on each leaf. For two positive arms let $`\lambda`$ be the chosen minimum, $`a,b`$ their overlaps and $`\eta_a,\eta_b`$ their forced bits. Directly partitioning the uniform threshold interval gives

```math
J=\lambda\eta_a\eta_b+(r_a-\lambda)\eta_a b
    +(r_b-\lambda)\eta_b a+(1-r_a-r_b+\lambda)t.
```

For a positive arm $`a`$ and a negative arm $`b`$,

```math
J=r_a\eta_a m_b+(1-r_a)\{tp_b+(a-t)q_b\}.
```

For two negative arms take the dot product of
$`(t,a-t,b-t,1-a-b+t)`$ with $`(p_ap_b,p_aq_b,q_ap_b,q_aq_b)`$.
These formulas also apply to the lower bound on the diagonal as in the reduction.

The degrees of $`J,m,B,G,H,M,F_0,u,V`$ are at most $`7,4,8,7,4,1,1,2,2`$, respectively. The covariance terms have degree at most ten. Thus a uniform bound for the cleared degree on a leaf is $`d=15+\#\mathrm T`$. In the code let $`D`$ denote the common denominator used for an evaluation. With $`A=1369257372000000,\ C=288000000000`$, the positive integer scales are

| Field | Scale |
|---|---|
| $`r,p,q`$ | $`AD^3`$ |
| $`m`$ | $`AD^4`$ |
| $`J`$ | $`A^2D^7`$ |
| $`H`$ | $`A^2D^4`$ |
| $`M,F_0`$ | $`AD`$ |
| $`u,V`$ | $`AD^2`$ |
| $`B,G`$ | $`CD^8,CD^7`$ |
| Full cleared score | $`6CA^4D^d`$ |

For overlap $`x/D`$ put $`k=C(3/500)/4=432000000`$ and $`v=kD^5(2x-D)`$.
The budget deductions and their negative derivatives contribute
$`-v(D-x)(2x-D),v(5D-6x)`$ to the scaled positive $`B,G`$, and
$`-4kxD^7,4kD^7`$ to the negative pair. These are integer expressions at the same scales.

Fix the fourth indeterminate of the homogeneous polynomial to one. Every degree-$`d`$ homogeneous monomial corresponds to a unique monomial of degree at most $`d`$ in the other three indeterminates. For each integer triple $`(i,j,k)\ge0,\ i+j+k\le d`$, take barycentric coordinates proportional to $`(i,j,k,1)`$. Use $`D=D_0(1+i+j+k)`$ where all leaf vertices have common denominator $`D_0`$. The resulting values are those of the dehomogenized polynomial up to the same positive factor $`6CA^4D_0^d`$.

The checker takes forward differences in each coordinate. For a polynomial $`f`$ of total degree at most $`d`$, the Newton expansion is

```math
d!f(X)=\sum_{|\alpha|\le d}
     \frac{d!}{\alpha_0!\alpha_1!\alpha_2!}
     \Delta^\alpha f(0)\prod_{r=0}^2 X_r^{\underline{\alpha_r}} .
```

Here $`x^{\underline k}=\prod_{j=0}^{k-1}(x-j)`$. Expanding the falling factorials gives ordinary integer coefficients, with the common positive scaling retained. No assumption about values between grid points is needed. All coefficients must be nonnegative. A separate evaluation at $`(11,7,5,1)`$, outside the interpolation grid, must agree with this reconstruction on every leaf.

## 5. Exact counts

| Negative pairs | Initial tetrahedra | Polynomial tests | Cuts | Leaves | Generator coefficients | Replay coefficients |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 38 | 212 | 73 | 285 | 137,235 | 244,946 |
| 1 | 124 | 362 | 0 | 362 | 301,097 | 305,220 |
| 2 | 89 | 178 | 0 | 178 | 147,696 | 147,696 |
| 3 | 21 | 42 | 0 | 42 | 34,272 | 34,272 |
| **Total** | **272** | **794** | **73** | **867** | **620,300** | **732,134** |

The main run uses the actual total degree, up to 16. Its 1,555 zeros and all remaining positive coefficients prove nonnegativity. The independent calculation uses the uniform bound, up to 18, and has 1,611 zeros. Neither calculation has a negative leaf coefficient. Maximum depth is nine. Only all-positive triples need subdivision.

This proves the local condition on every real signed triple in the stated range and completes the [general upper bound](cluster-lp.zh-CN.md).
