# From a local inequality to a four-thirds partition

[Overview](../../README.md) · [Proof index](../README.md) · [Original](../a2_prefix_optimization.md)

This note proves the reduction to a scalar inequality on signed triples.
The [integer certificate and its independent replay](certificate.md)
verify that inequality on the full real domain for the parameters below.
There is also a [second triangulation and verification](alternative-mesh.md).

## Statement and notation

Let $`\mathcal V`$ be a finite set of vertices with weights $`w_i>0`$. The cost of an
error on a distinct unordered pair $`ij`$ is $`w_iw_j`$. Write $`\sigma_{ij}`$
for its positive or negative sign. A feasible cover assigns nonnegative
masses $`z_S`$ to the nonempty subsets of $`\mathcal V`$, with
$`\sum_{S\ni i}z_S=1`$ for every vertex. Define

```math
y_{ij}=\sum_{S\supseteq\{i,j\}}z_S,\qquad
 \ell_+(y)=1-y,\qquad \ell_-(y)=y .
```

The fractional cost is $`F(z)=\sum_{i<j}w_iw_j\ell_{\sigma_{ij}}(y_{ij})`$.
Write $`I`$ for the minimum cost of a partition and $`L=\min_z F(z)`$.
In sums with repeated indices take $`y_{ii}=1`$ and $`\sigma_{ii}=+`$.

**Reduction theorem.** Fix $`h\ge1`$. Define

```math
\kappa_+(y)=\frac{2(1-y)}{2-y},\quad
 \kappa_-(y)=\frac{y}{2-y},\quad
 \widehat B_\sigma(y)=\kappa_\sigma(y)
    +\left(\frac43\ell_\sigma(y)-\kappa_\sigma(y)\right)h^{2-y}.
 \tag{1}
```

Take differentiable budgets $`B_\sigma\le\widehat B_\sigma`$ on $`[0,1]`$
with $`B_+(1)=0`$ and $`G_+(1)\ge0`$, where $`G_\sigma=-B'_\sigma`$.
One-sided derivatives suffice at the endpoints. A type $`(\sigma,y)`$
is admissible if

```math
B_\sigma(y)\le 1+B_{-\sigma}(y).
 \tag{2}
```

Include the positive self type $`(+,1)`$ in the test domain in any case.
If the trial functions below satisfy (7) for all admissible signed
triples, then $`3I\le4L`$ for every such graph. In particular the conclusion
includes all unit-weight instances. No assumption on the denominators,
number or signs of the columns is required.

## Poisson prefix

For a given cover run independent Poisson clocks of rates $`z_S`$ up to
time $`\log h`$. At each ring put all as yet unassigned members of that
column into one part, ignoring empty parts. For a pair of overlap $`y`$
the total rate of columns hitting at least one endpoint is $`2-y`$.
The rate hitting both is $`y`$, and the rate hitting exactly one is
$`2(1-y)`$. For $`h>1`$ the first ring hitting the pair therefore gives
conditional error probability $`\kappa_\sigma(y)`$ given a hit during the
prefix. The probability of no hit is $`h^{-(2-y)}`$, which also covers the
empty prefix at $`h=1`$.

For any cover let
$`\mathcal B(z)=\sum_{i<j}w_iw_jB_{\sigma_{ij}}(y_{ij})`$. We will prove
the stronger residual assertion

```math
I\le\mathcal B(z)
       \quad\text{for every feasible cover of every graph}.       \tag{3}
```

Restrict the input cover to vertices left after the prefix, deleting
empty columns. Row masses and pair overlaps of the survivors are
unchanged. By (3) an optimal partition of these vertices costs at most
the sum of their remaining pair budgets. This includes the event that
the prefix assigned no vertex. In the resulting upper bound on expected
total cost, the contribution from each pair per unit pair weight is

```math
(1-h^{-(2-y)})\kappa_\sigma(y)
          + h^{-(2-y)}B_\sigma(y)\le \tfrac43\ell_\sigma(y)
```

by (1). This is an accounting identity for the aggregate bound. Different
pairs may share their residual budgets. Taking an optimal input cover
proves the conclusion once (3) is established.

## Reoptimization and changes of sign

Suppose (3) fails. Choose a counterexample of minimum order. Hold its
vertex weights fixed and, among all signings of these vertices and all
counterexample covers, choose one of minimum $`\mathcal B`$. This minimum
exists. For each signing the cover polytope is compact, since all masses
are at most one, and its budget minimizer is a counterexample whenever
that signing has any counterexample. There are finitely many signings.
In particular $`z`$ now minimizes the nonlinear budget on its own signing.

If a distinct pair violates (2), flip just its sign. For the same cover
the budget drops by more than $`w_iw_j`$. The optimum integer cost drops
by at most $`w_iw_j`$, because every fixed partition changes cost by that
amount in absolute value. This leaves a counterexample with smaller
budget. Thus every pair of the selected instance is admissible.

The cost of extracting a nonempty set as one part consists of its
internal negatives and crossing positives. The extraction resolves every
pair meeting this set. If its cost is at most the sum of the budgets of
the resolved pairs, restrict the cover to the remaining vertices and
apply (3) by minimality of the order. This contradicts the counterexample.
Hence every nonempty extraction must have strictly negative surplus,
where surplus means resolved budget minus cost.

## Two row variations

View columns as label atoms of masses $`z_S`$ and each vertex as the set of
its incident labels. Atoms can be split, and an empty column can always
be discarded. For an ordered triple $`i,j,k`$ put

```math
a=y_{ij},\quad b=y_{ik},\quad c=y_{jk},\qquad
 t=\sum_{S\supseteq\{i,j,k\}}z_S .
```

A subscript $`a`$, $`b`$ or $`c`$ on a function denotes evaluation at the
corresponding **signed** type. Below, $`G_a`$ means
$`G_{\sigma_{ij}}(a)`$, for example. Equal numerical overlaps need not
have equal signs.

For fixed distinct $`j,k`$, replace row $`j`$ by row $`k`$ on a fraction
$`\varepsilon`$ of every atom, leaving all other rows fixed. Both rows
have mass one. The change of $`y_{ij}`$ for $`i\ne j`$ is
$`\varepsilon(b-a)`$. Differentiating at zero from the right and dividing
by $`w_j`$ gives $`\sum_{i\ne j}w_iG_a(a-b)\ge0`$. Repeat with the two rows
reversed and add. Restoring the two omitted self terms gives

```math
\sum_i w_i(G_a-G_b)(a-b)
 \ \ge\ (w_j+w_k)G_+(1)(1-c)\ \ge0 .                     \tag{4}
```

If $`c=1`$, the two rows coincide up to measure zero and $`a=b`$ for all
$`i`$. For any nonnegative type function $`u`$, define

```math
U_i(j,k)=
 \begin{cases}
 u_c(G_a-G_b)(a-b)/(1-c), & c<1,\\ 0,& c=1 .
 \end{cases}
```

For the second variation, on a fraction $`\varepsilon`$ of every atom
containing $`k`$, reset membership of $`j`$ independently of its former
membership, with probability $`c`$ of inclusion. This is implemented by
splitting each affected mass into two pieces. The removed and reinserted
mass of row $`j`$ are both $`\varepsilon c`$. The overlap $`y_{ij}`$ changes
by $`\varepsilon(cb-t)`$ for $`i\ne j`$. First-order optimality now gives
$`\sum_{i\ne j} w_iG_a(t-cb)\ge0`$. At $`i=j`$ the omitted term is
$`w_jG_+(1)c(1-c)`$. Reverse the two rows and average. For any nonnegative
type function $`V`$ define

```math
Z_i(j,k)=\frac{V_c}{2}\big[G_a(t-cb)+G_b(t-ca)\big].
```

We have proved

```math
\sum_iw_i U_i(j,k)\ge0,\qquad
 \sum_iw_i Z_i(j,k)\ge
   \frac{V_c}{2}(w_j+w_k)G_+(1)c(1-c)\ge0.              \tag{5}
```

When $`j=k`$ both left sides vanish, since $`c=1`$ and $`t=a=b`$.
One may set $`u`$ to zero on negatives and $`V`$ to zero on positives.
These variations use no linearity or convexity assumption on the budgets.

## The trial and its covariance terms

Choose a pivot $`i`$ with probability proportional to $`w_i`$. Draw one
column through $`i`$ with probabilities $`z_S`$ and an independent uniform
$`U`$ on $`[0,1]`$. Let $`X_j`$ be the indicator of membership in the draw.
The following rules select vertices for one output part.

* On a positive arm of overlap $`a`$, choose a parameter $`r_a\in[0,1]`$.
  If $`U<r_a`$, select according to $`\eta(a)=\mathbf1_{\{a>1/2\}}`$.
  Otherwise use $`X_j`$.
* On a negative arm set $`r_a=0`$. Select with probability $`p_a`$ on a
  hit and $`q_a`$ on a miss, using fresh independent coins per vertex,
  with $`p_a,q_a\in[0,1]`$.

The pivot is always selected. Put

```math
(m_a,d_a)=
 \begin{cases}
 (a+r_a(\eta(a)-a),\,1-r_a), & ij\text{ positive},\\ (ap_a+(1-a)q_a,\,p_a-q_a), & ij\text{ negative}.
 \end{cases}
```

Here $`m_a`$ is the selection probability. Define

```math
\begin{aligned}
 K&=t-ab,\qquad E=\min(r_a,r_b)-r_ar_b,\qquad
 A=(\eta(a)-a)(\eta(b)-b),\\ J&=m_am_b+d_ad_bK+E(A+K).
\end{aligned}
```

For distinct endpoints $`J`$ is their joint selection probability.
Indeed, conditional on $`U`$, the covariance from the original draw is
$`K`$ multiplied by the two conditional slopes on the hit indicators.
Their expected product is $`d_ad_b+E`$. The two conditional means have
covariance $`EA`$. The same formula for $`j=k`$ gives $`J=m_a`$ on a positive
arm. On a negative arm it uses two independent coins for the same hit
and gives $`J=ap_a^2+(1-a)q_a^2\le m_a`$.

The following expression is the expected pair surplus for distinct
endpoints, per unit pair weight,

```math
D_i(j,k)=
 (B_c-\mathbf1_{jk+})(m_a+m_b)
 +(2\mathbf1_{jk+}-\mathbf1_{jk-}-B_c)J .               \tag{6}
```

The probability of resolving the pair is $`m_a+m_b-J`$. Its error
probability is $`m_a+m_b-2J`$ on positives and $`J`$ on negatives. For a
self pair (6) gives $`2(J-m_a)\le0`$, a lower bound on the actual zero
surplus. The sum over ordered triples may therefore include repetitions.

For arbitrary real functions $`H,M,F_0`$ on signed types define

```math
Q_i(j,k)=\frac43\left[
   H_aH_b K + M_aM_b E K + F_{0,a}F_{0,b} E A\right].
```

For a fixed pivot, $`K`$ is a covariance matrix of the indicators $`X_j`$.
The matrix $`E`$ is the covariance matrix of the indicators $`U<r_a`$.
The matrix $`A`$ is an outer product. Their entrywise products $`EK`$
and $`EA`$ are positive semidefinite by the Schur product theorem.
Multiplying a matrix on both sides by the same real diagonal matrix
preserves positive semidefiniteness. Thus
$`\sum_{j,k}w_jw_k Q_i(j,k)\ge0`$.

## Local condition and conclusion

Define $`R_i(j,k)=D_i(j,k)-Q_i(j,k)-U_i(j,k)-Z_i(j,k)`$.
The hypothesis to be certified is

```math
\boxed{\quad R_i(j,k)+R_j(k,i)+R_k(i,j)\ge0.\quad}     \tag{7}
```

Its domain consists of the three admissible signed types and

```math
\max(0,a+b-1,b+c-1,c+a-1)\le t\le\min(a,b,c).
```

These bounds follow by inclusion-exclusion inside each unit row.
Repeated vertices obey the same bounds. For fixed signed types (7) is
affine in $`t`$, so the two endpoints suffice.

Sum (7) over all ordered triples with weights $`w_iw_jw_k`$ and divide
by three. The cyclic terms have the same total. Inequalities (5) and
the positive semidefinite terms show that the resulting sum of the
$`D_i(j,k)`$ is nonnegative. Dividing by $`2\sum_i w_i`$ gives a lower
bound on the expected actual surplus of the trial. This contradicts
strictly negative surplus for all nonempty extractions and proves (3).
The prefix argument then proves the reduction theorem.

## A rational choice of residual budgets

For the candidate $`h=17161/10000=(131/100)^2`$, put $`s=2-y`$,
$`R(s)=(h^s-1)/s`$, and define

```math
P(s)=\sum_{d=0}^{6}
 \frac{\left\lfloor 10^9(\log h)^{d+1}/(d+1)!\right\rfloor}{10^9}s^d,
 \qquad Q(s)=P(s)+R(3/2)-P(3/2).
```

Put $`\theta=3/500`$ and take

```math
\begin{aligned}
 B_-(y)&=\frac{4y}{3}+\frac{y(5-4y)}{3}P(s)-\theta y,\\ B_+(y)&=\frac{4(1-y)}3+\frac{2(1-y)(1-2y)}3 Q(s)
                  -\theta (1-y)(y-1/2)^2 .
\end{aligned}
 \tag{8}
```

All coefficients are rational since $`h^{3/2}=(131/100)^3`$. In (1)
the exact expressions are (8) with $`\theta=0`$ and both polynomials replaced by $`R(s)`$.
The power series of $`R-P`$ has nonnegative coefficients. Hence $`P\le R`$,
and $`Q-R`$ is nonnegative below $`s=3/2`$ and nonpositive above.
Since $`1-2y=2s-3`$, both budgets in (8) obey (1) even before the
deductions. Thus the prefix saves at least $`\theta h^{-2}\mathcal D(z)`$,
where $`\mathcal D(z)`$ is the weighted sum of $`y`$ on negatives and
$`(1-y)(y-1/2)^2`$ on positives. We also have
$`B_+(1)=0`$ and
$`G_+(1)=4/3-2Q(1)/3-\theta/4=123038094083/144000000000>0`$.

Condition (2) allows testing positives only on $`[0.165,1]`$ and negatives
only on $`[0,0.705]`$. Here is a rational check with some extra slack.
Writing $`z=31/231`$, we have
$`\log h=4\operatorname{arctanh}(z)>4(z+z^3/3+z^5/5)>0.54`$. Consequently

```math
Q(s)\ge P(s)\ge P_0(s)=(540+145s+26s^2+3s^3)/1000
 \qquad(s\ge0).
```

Temporarily set $`\theta=0`$. For $`0\le y\le0.165`$, the quantity $`3(B_+-B_--1)`$ is at least
$`1-8y+(2-11y+8y^2)P_0(2-y)`$. The coefficient of $`P_0`$ is positive
and decreasing on this interval. The lower bound decreases to
$`948356316723/20000000000000>0`$. For $`v=1-y\in[0,0.295]`$, the quantity
$`3(B_--B_+-1)`$ is at least
$`1-8v+(1+5v-8v^2)P_0(1+v)`$. All its nonconstant coefficients are
negative, so its minimum is
$`474317530239/20000000000000>0.023`$. Restoring $`\theta=3/500`$
reduces either bound by at most $`3\theta=0.018`$. This proves the two domain restrictions.

## Exact parameters of the local inequality

All finite decimals below denote exact rationals. For the budget
polynomial in (8), the coefficients of $`10^9 P(s)`$, in increasing order
of degree, are

```math
(540054274,\ 145829309,\ 26251914,\ 3544364,\ 382829,\ 34458,\ 2658).
```

To check the floors using rational arithmetic, take $`z=31/231`$ and
$`l=4\sum_{j=0}^7 z^{2j+1}/(2j+1)`$. The series for the logarithm gives

```math
l<\log h<l+\frac{4z^{17}}{17(1-z^2)}.
```

Substituting each endpoint for $`\log h`$ gives the same seven floors.
In particular $`G_-(0)=-442218373/150000000`$. The derivatives in the
two row terms can be evaluated as

```math
\begin{aligned}
 3G_+(y)&=4+(6-8y)Q(s)+2(1-y)(1-2y)P'(s)
       +3\theta(y-1/2)(5/2-3y),\\ 3G_-(y)&=-4-(5-8y)P(s)+y(5-4y)P'(s)+3\theta,\qquad s=2-y.
\end{aligned}
```

Here $`P'`$ differentiates with respect to $`s`$.

### Positive type

Set $`x=2y-1`$, $`q=|x|`$, $`d=(1.31)^3=2.248091`$, and

```math
b=\frac{1-(d/2)(0.63)-0.0931(0.63)^2}{(0.63)^3}
   =\frac{50979989}{50009400}.
```

On the testing interval $`0.165\le y\le1`$ take

```math
r_+(y)=
 \begin{cases}
 (d/2)q-1.1368q^2-0.1061q^3,&y\le 0.5,\\ (d/2)q+0.0931q^2+bq^3,&0.5<y<0.815,\\ 1,& y\ge0.815.
 \end{cases}
```

In the first branch $`q\le0.67`$, the factor after removing $`q`$ is at
least $`0.31476121`$, and $`r_+(y)\le(d/2)(0.67)<1`$. The second polynomial
increases from zero to one by the definition of $`b`$. Thus this is a
valid threshold probability.

With $`r=r_+(y)`$ define

```math
\begin{aligned}
 H_+(y)={}&(1-r)\left(1+\frac{2+d}{12}x\right)
  +q^2\begin{cases}
    0.2338+0.5784q,& y\le0.5,\\ 0.1142+0.0616q+0.0743q^2,& y>0.5 ,
  \end{cases}\\ M_+(y)={}&\begin{cases}
    1-0.3269q,&y\le0.5,\\ 1+0.4142q,&y>0.5,
  \end{cases}\\ F_{0,+}(y)={}&\begin{cases}
    1+1.2169q,&y\le0.5,\\ 1-0.1936q,&y>0.5 .
  \end{cases}
\end{aligned}
```

For the row terms put

```math
v=\max\{0,(y-0.815)/0.185\},\qquad
 u_+(y)=v(0.1106+0.0659v),\qquad V_+(y)=0 .
```

Since $`0\le v\le1`$, we have $`0\le u_+\le0.1765`$.

### Negative type

For $`0\le y\le0.705`$ use $`r_-(y)=0`$ and the following hit and miss
probabilities,

```math
\begin{aligned}
 p_-(y)&=
 \begin{cases}
  0.727+1.027724y-0.1883y^2,& y<0.28,\\ 1,&y\ge0.28 ,
 \end{cases}\\ q_-(y)&=y^2(0.2925+0.4092y).
\end{aligned}
```

The polynomial for $`p_-`$ is increasing up to $`0.28`$ and equals one
there. The miss probability lies between zero and $`0.7017`$. The other
functions on this type are

```math
\begin{aligned}
 H_-(y)&=-0.7149+0.7442y-0.5095y^2,\\ M_-(y)&=F_{0,-}(y)=u_-(y)=0,\\ V_-(y)&=0.4114-0.0677y-0.73y^2 .
\end{aligned}
```

The factor $`E`$ vanishes whenever either arm is negative, so the
values of $`M_-`$ and $`F_{0,-}`$ do not affect (7). The polynomial
$`V_-`$ decreases to $`3373/4000000>0`$ on the testing interval.
All sign and probability requirements are therefore satisfied.
The [exact verification of (7)](certificate.md) completes the
proof of $`3I\le4L`$. The [constructive version](rounding.md)
uses single-incidence moves to replace global reoptimization in the
unit-weight case.
