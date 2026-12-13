# Deterministic rounding with binary rational vertex weights

[Overview](../../README.md) · [Proof index](../README.md) · [Original](../a2_weighted_cover.md)

## Statement

On each unordered pair $`e=ij`$ the cut and join costs are
$`w_iw_j\pi_e`$ and $`w_iw_j(1-\pi_e)`$, respectively. The vertex
weights are positive rationals, and the probabilities are rationals in
$`[0,1]`$. The signed case takes $`\pi_e\in\{0,1\}`$. Let $`z`$ be an
explicit rational cover, with each row of mass one. Write

```math
W_e=w_iw_j,\qquad y_e=\sum_{S\supseteq e}z_S,\qquad
 \ell_e(y)=\pi_e(1-y)+(1-\pi_e)y,\qquad
 F=\sum_e W_e\ell_e(y_e).
```

The majority graph contains the pairs with $`\pi_e\ge1/2`$.
For $`n\ge2`$ put

```math
N=\binom n2,\qquad
 \delta=\max\left\{\frac1{10^7N^3},
       \frac1{10^{10}\lceil\sqrt{n^3}\rceil}\right\},\qquad \mu=\min_e W_e .
```

**Theorem.** Given these data, a deterministic algorithm polynomial in
their binary length finds a partition of cost at most

```math
(4/3-\delta/2)F.
```

If the majority graph is a disjoint union of cliques, its components
give an optimal partition. Otherwise the returned partition also has
cost at most

```math
4F/3-\mu/500000 .
```

The cases $`n<2`$ have cost zero. All thresholds below use the cost
of the supplied cover. The algorithm does not need the LP optimum.

We use the signed-triple inequality, its independent-sign extension,
the uniform saving argument and the finite-size rate theorems from the
[paper](../a2_four_thirds_paper/four_thirds.pdf). We specify the quantitative
inputs below. The key point about bit complexity is that the local search
will only run on a graph with polynomially bounded vertex weight ratio.

## Four candidate bounds

Let $`\bar B_e`$ and $`\bar\kappa_e`$ be the sign averages of the
degree-eight residual budgets and the ordinary whole-column rounding
charges, evaluated at $`y_e`$. The budgets include the corrections
$`-0.006(1-y)(y-1/2)^2`$ on positives and $`-0.006y`$ on negatives.
Recall that $`\kappa_+(y)=2(1-y)/(2-y)`$ and $`\kappa_-(y)=y/(2-y)`$.
We need the candidate bounds only for $`F>0`$. For a terminal charge
$`T_e`$ including the pair weight, define

```math
\mathcal P(r,T)=\sum_e\left[W_e\bar\kappa_e+
             (T_e-W_e\bar\kappa_e)r^{-(2-y_e)}\right].
```

Put $`P=\sum_e\min(W_e,2F)`$. Each summand dominates the individual
LP cost, so $`F\le P\le2NF`$. Set $`h=(131/100)^2`$,
$`s=(2P/F)^2\in[4,(4N)^2]`$ and

```math
\begin{aligned}
 B_e^w&=W_e\bar B_e,\qquad
 K^+=\sum_e W_e\pi_e\kappa_+(y_e),\\ T_e^w&=W_e(1-\pi_e)\kappa_-(y_e)
       +\min\{2F,W_e(1-\pi_e)(1-\kappa_-(y_e))\}.
\end{aligned}
```

The proof of the second stopping time theorem gives

```math
\min\left\{\sum_e B_e^w,\ \mathcal P(h,B^w),\ \mathcal P(s,T^w)\right\}
 \le \frac43 F-\frac{F^4}{64000P^3}
 \le \left(\frac43-\frac1{512000N^3}\right)F.                    \tag{1}
```

On an induced input use that input's $`P,F`$ in $`s`$.

The charge $`T^w`$ is realizable on any survivor set $`U`$. The ordinary
whole-column completion costs at most $`K^-(U)+K^+(U)`$, where the
superscripts denote the two sign contributions. Joining all survivors
costs $`K^-(U)+\sum_{e\subseteq U}W_e(1-\pi_e)(1-\kappa_-(y_e))`$.
Take the cheaper completion and use
$`\min(a,\sum b_e)\le\sum\min(a,b_e)`$ for nonnegative inputs,
with $`a=2F\ge K^+\ge K^+(U)`$, since $`\kappa_+\le 2\ell_+`$.
This gives cost at most
$`\sum_{e\subseteq U}T_e^w`$. The ordinary completion is deterministic
by choosing a column minimizing immediate cost plus the remaining
$`\bar\kappa`$ charge at each step. The cap $`2F`$ in the terminal
charges stays fixed throughout the prefix.

### The fourth candidate

Use $`n`$ here for the size of the core **before** the first draw and
hold it fixed on every survivor set $`U`$. Put $`r_*=256n`$ and
$`\tau=1/(32n)`$. Call a pair hard in this candidate when
$`.45\le y_e\le .55`$. Let $`H(U)`$ be the sum of $`W_e\pi_e`$
over hard pairs within $`U`$. In $`J(U)`$, multiply each such weight
by the number of $`x\in U\setminus e`$ with $`y_{ix},y_{jx}\le3\tau`$
for $`e=ij`$. Use the terminal charge

```math
T_*(U)=\tfrac12 H(U)+21000n\sum_{e\subseteq U}W_e\bar f_e+10J(U),
 \qquad f_+(y)=(1-y)(y-1/2)^2,\quad f_-(y)=y .
```

Let $`A_*`$ be the expected cost of the prefix through $`\log r_*`$
plus this terminal charge. The proof of the product-weight rate in
the paper gives

```math
\min\left\{\sum_e B_e^w,\ \mathcal P(h,B^w),\ A_*\right\}
 \le (4/3-10^{-10}/n^{3/2})F.
```

Together with (1) this bounds the best of the four candidates by
$`(4/3-\delta)F`$. Both terms defining $`\delta`$ can only increase
when the number of vertices decreases, so we retain the original
$`\delta`$ when setting numerical tolerances.

The [survivor routine](../a2_weighted_survivors.py) implements the
terminal-charge lemma of the paper. It first uses weighted closed
neighborhood pivots on distances $`1-y\le\tau/2`$, with metric
$`\min\{1,2(1-y)/\tau\}`$. It then uses weighted closed neighborhood
pivots on the blocks, joining blocks in the auxiliary graph $`R`$
when some cross overlap is at most $`\tau`$. The latter procedure
charges the nonedges of $`R`$ with a common active neighbor. Each
pivot costs at most three times its resolved charge. In each resulting
group, retain the blocks having a hard pair with one exterior block
chosen to maximize the retained weight. If there is no exterior block,
retain none. Discarded blocks are separate parts. Split the retained
blocks into an open neighborhood in $`R`$ and its complement,
minimizing uncut edge weight. Orient the resulting two sides of each
group by conditional expectation, merging retained blocks globally by
side. One can minimize the original cost directly, since the expected
lifted cost under fair flips is bounded by $`T_*(U)`$. At each step
only pairs to previously fixed groups affect the choice.

## Rounding on a bounded range of weights

Consider an induced input on which the largest vertex weight divided
by the smallest is at most $`R`$. Scale all vertex weights by dividing
by their minimum, so they lie in $`[1,R]`$. In this section all costs,
including $`F`$ and $`\mu`$, are in these scaled units. The algorithm
below takes time polynomial in $`R`$ and the input length. We may use
the original $`n,N`$ as upper bounds in operation counts.

If the induced graph has at most one vertex, return it immediately.
If the majority graph is a union of cliques, return its components.
Otherwise an inconsistent majority triangle gives $`F\ge\mu/2\ge1/2`$.
Indeed $`\ell_e`$ dominates half the LP error for its majority sign,
and the three majority errors sum to at least one by the row constraints.
This also handles arbitrarily small positive $`F`$ after scaling.

Use the following tolerance **per** truncation or discretization,

```math
\varepsilon=\min\{10^{-9},\delta F/8\}.
```

Its reciprocal is at most $`\max\{10^9,16/\delta\}`$. The constant
$`C=50`$ bounds the absolute values of both residual budgets and their
first two derivatives, also after sign averaging. Put
$`g=123038094083/144000000000=-B_+'(1)`$.

### Finite prefixes

For each prefix let $`Z=\sum_S z_S\le n`$. For $`q`$ remaining
independent draws from the original distribution $`z_S/Z`$, the charge
of a surviving pair is

```math
W_e\bar\kappa_e+(T_e-W_e\bar\kappa_e)
                 (1-(2-y_e)/Z)^q .
```

For the $`r_*`$-prefix also include the following term for each
surviving triple $`ij,x`$ charged by $`10J`$, with
$`t_{ijx}=\sum_{S\supseteq\{i,j,x\}}z_S`$,

```math
10W_{ij}\pi_{ij}
 \left(1-\frac{3-y_{ij}-y_{ix}-y_{jx}+t_{ijx}}{Z}\right)^q .
```

The numerator in the fraction is the mass of all columns meeting
the triple. All zeroth powers are one. The sum of charges averaged
over $`Q\sim\mathrm{Poisson}(Z\log r)`$ gives the corresponding
prefix bound. With $`R`$ again denoting the vertex weight ratio, an
absolute charge bound is $`M=CNR^2`$ for $`r=h,s`$, since
$`0\le T_e^w\le W_e`$. For $`r=r_*`$ take $`M=23000nNR^2`$,
using at most $`nN`$ triple terms. Use

```math
q_{\max}=\left\lceil\log_2(2Mr^n/\varepsilon)\right\rceil.
```

Indeed $`\mathbb E2^Q=r^Z\le r^n`$, so replacing $`Q`$ by
$`\min(Q,q_{\max})`$ costs at most $`\varepsilon`$. The cutoff can be
computed by integer comparisons. Enumerate the draw counts up to the
cutoff and minimize the sum of charges. Then at each draw minimize the
immediate weighted cost plus the new charges on surviving pairs.
Conditional expectation bounds the final cost plus terminal charges by
the original prefix bound plus $`\varepsilon`$. Every computed power
and comparison is rational and the exponents are polynomially bounded.

### The weighted grid and local search

For the direct budget candidate and the survivors of the $`h`$-prefix,
use the following weighted version of the
[residual algorithm](rounding.md). On a nonempty input
with $`m`$ supported columns take the grid denominator

```math
d=\left\lceil\max\{1,CNR^2m/\varepsilon,\ 2CnR/g\}\right\rceil .
```

Round each column mass down to a multiple of $`1/d`$ and fill row
deficits with singleton atoms. Each overlap decreases by at most
$`m/d`$, so the total budget increases by at most $`\varepsilon`$.
There are at most $`nd`$ nonempty atoms. This discretization occurs
only once for each candidate.

Whenever a supported sign satisfies
$`B_\sigma(y_e)>1+B_{-\sigma}(y_e)`$, transfer all its probability
mass to the other sign. If the
transferred probability is $`x>0`$, the budget falls by more than
$`xW_e`$ and the cost of a fixed partition changes by at most $`xW_e`$.
At most $`N`$ such transfers start with a mixed pair. Every other
transfer saves more than one.

For atoms $`A,B`$ and $`j\in A\setminus B`$, use the score

```math
H_j(A,B)=\sum_{i\ne j}w_i\bar G_{ij}(y_{ij})
                  (\mathbf1_{i\in A}-\mathbf1_{i\in B}),
 \qquad \bar G_{ij}=-\bar B_{ij}' .
```

If $`H_j(A,B)<-g/2`$, move $`j`$ from $`A`$ to $`B`$, dropping an
empty atom. The budget change is at most

```math
\frac{w_j H_j(A,B)}d+\frac{Cw_j nR}{2d^2}
 \le -\frac{g w_j}{4d}\le-\frac{g}{4d}.
```

Return to the sign checks after each operation.

When neither change applies, the row inequalities used by the
signed-triple proof hold with the weights. To check this, fix $`j,k`$
and write $`a=y_{ij},b=y_{ik},c=y_{jk}`$ and
$`t=\sum_{S\supseteq\{i,j,k\}}z_S`$. Average the score first with
$`A`$ uniform among atoms containing $`j`$ but not $`k`$, and $`B`$
uniform among atoms containing $`k`$ but not $`j`$. For $`c<1`$
this gives

```math
\sum_{i\ne j}w_i\bar G_{ij}(a)(a-b)\ge -(g/2)(1-c).
```

Taking $`A`$ instead among the common atoms gives, for $`0<c<1`$,

```math
\sum_{i\ne j}w_i\bar G_{ij}(a)(t-cb)\ge -(g/2)c(1-c).
```

The missing diagonal terms are $`w_jg(1-c)`$ and $`w_jgc(1-c)`$.
Since $`w_j\ge1`$, they cover both tolerances. Reverse $`j,k`$
and combine the two directions as in the row inequalities. The
degenerate copy or reset terms vanish at the excluded endpoints.

The signed-triple criterion now supplies a nonempty extraction of
nonnegative weighted surplus. Enumerate pivots, their incident atoms
and the intervals between supported arm thresholds. Use the actual pair
weights in the surplus. Conditional on these choices, selection at
distinct vertices is independent after averaging the arm signs.
Fix the selections successively by conditional expectation. This
achieves at least the mean for pivots sampled proportionally to their
weights. Restrict the atoms and repeat.

Extraction never increases the remaining budget, which stays in
$`[-CNR^2,CNR^2]`$. Apart from the $`N`$ possible transfers from
mixed pairs, the number of changes is bounded by
$`2CNR^2/\min\{1,g/(4d)\}`$, plus at most $`n`$ extractions.
Telescoping pays for every sign change when the partition is evaluated
on the original probabilities. Thus the direct budget candidate loses
at most $`\varepsilon`$, the $`h`$-prefix candidate at most
$`2\varepsilon`$, and the $`s`$ and $`r_*`$ prefixes at most
$`\varepsilon`$ each. Take the cheapest actual partition. By the four
candidate bounds its cost
is at most

```math
(4/3-3\delta/4)F .                          \tag{2}
```

### Keeping the absolute saving as well

On this same bounded range, include the uniform-saving procedure among
the candidates. To apply it, divide pair costs by the minimum pair
weight $`\mu\ge1`$ in the current scaling. This division is rational.
The local search itself still uses vertex weights in $`[1,R]`$. Its
error in units of the minimum pair weight is at most
$`\varepsilon/\mu\le10^{-9}`$.

Explicitly, write
$`\mathcal D=\sum_e W_e\bar f_e/\mu`$. For $`\mathcal D>.001`$ the
$`h`$-prefix saves at least
$`(.00203\,\mathcal D-2\cdot10^{-9})\mu>\mu/500000`$.
For $`\mathcal D\le.001`$, use the majority signing and compare the
whole-column stopping procedure to direct grid rounding on that
signing. The potential proof uses only the condition that every pair
weight is at least one in the units of that proof. In its split graph
step, count a class by the sum of its vertex weights. To fix a class's
choice of exterior neighbor, maximize the expected total weight of the
other classes that will be in that part. This maximizes conditional
expected gain since the class's own weight is a common positive factor.
All calculations are rational. The majority instance has normalized
defect at most $`\mathcal D`$, and the two procedures give a saving
of at least $`.01\mu`$ there. Changing back to the probabilities
loses at most $`(1+4/3)(64/15)\mathcal D\mu`$, leaving more than
$`\mu/500000`$. These are the uniform saving and probability-cost
estimates of the paper, with the grid error above.

Consequently, on a bounded range of weights we obtain (2) and,
whenever the majority graph is inconsistent, the absolute saving
$`\mu/500000`$ simultaneously. Both claims survive undoing the
vertex weight scaling.

## Reduction from arbitrary weight ratios

Return to the original weights and the original $`F`$. We may assume
the majority graph is inconsistent, so $`F\ge\mu/2>0`$. Take a dyadic
number $`b`$ with $`F\le b^2<4F`$, for instance the smallest integral
power of two whose square is at least $`F`$. Put

```math
t=\frac{\delta}{100n^2},\qquad
 V_{\rm low}=\{i:w_i< tb\},\qquad
 A=\{i:w_i\ge2b\},\qquad G=\{i:w_i\ge16b/t\}.
```

Call $`A`$ the anchors. The two upper thresholds serve different
purposes. Vertices in $`G\subseteq A`$ permit immediate extraction,
whereas the grouping of **all** anchors can later be recovered from
a cost bound. Temporarily leave out $`V_{\rm low}`$ and put
$`V_0=V\setminus V_{\rm low}`$. All restrictions of the cover
preserve the overlaps of surviving pairs.

### Extracting vertices of very large weight

While any $`r\in G`$ remains, extract $`r`$ together with every
remaining $`j`$ for which $`y_{rj}>1/2`$. Indeed,

```math
w_rw_j\ge16b^2\ge16F,\qquad
 \min\{y_{rj},1-y_{rj}\}\le\ell_{rj}(y_{rj})\le1/16.
```

Thus all overlaps to $`r`$ are either at most $`1/16`$ or at least
$`15/16`$. The unit row masses give
$`y_{jk}\ge y_{rj}+y_{rk}-1`$ and
$`|y_{jk}-y_{rk}|\le1-y_{rj}`$. Hence a pair joined by the
extraction has overlap at least $`7/8`$, and a pair separated by it
has overlap at most $`1/8`$. The LP charge of each resolved pair is
at least $`7/8`$ of the chosen decision's cost. This argument applies
to fractional probabilities without any sign change.

Every remaining vertex now has weight in $`[tb,16b/t)`$. Apply the
bounded-range algorithm with $`R=16/t^2`$, using the original
$`\delta`$. Let $`F_0`$ be the LP cost on pairs contained in $`V_0`$.
Since $`8/7\le4/3-3\delta/4`$, the combined partition of $`V_0`$
costs at most

```math
(4/3-3\delta/4)F_0 .                      \tag{3}
```

Every anchor pair has weight at least $`4b^2\ge4F`$. A violation of
its majority sign would cost at least $`2F`$, contradicting (3).
In particular all anchor relations in this partition agree with the
majority signs. A tie on an anchor pair is impossible.

### Inserting the omitted vertices

For each $`l\in V_{\rm low}`$, choose the cheapest placement among the
parts containing anchors and a private new part. In this comparison
count only costs between $`l`$ and anchors. These decisions can be made
independently.

For the analysis, sample a column containing $`l`$ with probabilities
$`z_S`$. Its hit vector on $`A`$ incurs expected cost exactly
$`\sum_{k\in A}w_lw_k\ell_{lk}(y_{lk})`$ against the anchors if we
could follow each hit separately. If the column hits no anchor, use
the private part. Otherwise choose any hit anchor $`h`$ and place $`l`$
in its part. For every other anchor $`k`$ at which this decision differs
from the hit vector, either

* the majority pair $`hk`$ is positive, $`h`$ is hit and $`k`$ is missed, or
* the majority pair $`hk`$ is negative and both are hit.

The mass of columns witnessing this event is at most the majority
LP error on $`hk`$, hence at most $`2\ell_{hk}(y_{hk})`$. Restricting
the columns to those containing $`l`$ and choosing $`h`$ can only
decrease that mass. Each discrepancy costs at most $`w_lw_k`$.
Since $`w_l/w_h<t/2`$, the expected extra cost for $`l`$ is at most

```math
\sum_{\substack{h,k\in A\\h\ne k}}2w_lw_k\ell_{hk}(y_{hk})
 \le 2t\sum_{\{h,k\}\subseteq A} W_{hk}\ell_{hk}(y_{hk})
 \le 2tF.                                                       \tag{4}
```

The left sum is over ordered pairs. The deterministic cheapest
placement satisfies the same bound.

The remaining pairs touching $`V_{\rm low}`$ have no anchor endpoint.
Each has weight less than $`2tb^2<8tF`$, so even charging their entire
weight costs at most $`8n^2tF`$. If $`F_{\rm low,A}`$ denotes the
supplied LP cost between omitted vertices and anchors, (3) and (4)
give total cost at most

```math
\begin{aligned}
 (4/3-3\delta/4)F_0+F_{\rm low,A}+(2n+8n^2)tF
 &\le (4/3-3\delta/4)F+\delta F/10\\ &\le (4/3-\delta/2)F .
\end{aligned}
```

### The absolute saving after insertion

If $`F\ge\mu/\delta`$, the relative saving alone is at least
$`\mu/2`$. Otherwise $`8tF<\mu`$. In this case an omitted vertex
cannot have a different nonanchor vertex, since their pair weight
would be less than $`\mu`$. Thus, if a vertex was omitted, it is the
only such vertex and all other vertices are anchors. Every pair on
$`V_0`$ attains its individual minimum by (3), so its combined cost is
at most $`F_0`$. By (4) the total is at most $`(1+2t)F`$, which saves
more than $`\mu/500000`$ since $`F\ge\mu/2`$.

If no vertex was omitted, the large-weight extractions cost at most
$`8/7`$ of their incident LP charges. When the remaining majority graph
is inconsistent, the bounded-range algorithm saves at least its minimum
pair weight divided by $`500000`$, hence at least $`\mu/500000`$.
Otherwise the remaining cost is at most its LP charge, so the entire
cost is at most $`8F/7`$. Again $`F\ge\mu/2`$ suffices.

## Bit complexity

The dyadic scale and all three threshold tests use binary rational
comparisons. The scale has polynomial bit length even when $`F`$ is
very large or very small. The bounded-range routine is invoked only
with $`R\le 16(100n^2/\delta)^2`$. Hence $`R`$, the grid denominator,
the atom count and the iteration bound are polynomial in the input
length. The exponents in all three finite prefixes are polynomial.
After gridding, overlaps are multiples of $`1/d`$, probabilities remain
at their input values or become zero or one, and weights stay fixed.
The score and budget evaluations use fixed-degree rational polynomials.
Sums of polynomially many rational terms of polynomial bit length
have polynomial bit length. No expansion proportional to an input
weight or to the original ratio of vertex weights is needed.

## Reference implementation

The [weighted program](../a2_weighted_round.py), its
[regression tests](../a2_weighted_test.py) and the additional
[survivor tests](../a2_weighted_survivors_test.py) use Python 3.10 or newer.
They use the local [terminal algorithm](../a2_weighted_survivors.py),
[budget polynomials](../a2_gapexp_multi.py),
[cover utilities](../a2_gapexp_constructive.py) and
[conditional arm probabilities](../a2_probability_round.py).
The only other dependencies are in the standard library.

Pass a JSON file name or a single dash for standard input.
Number vertices from $`0`$ through $`n-1`$. The weight list follows
this order. A column consists of its vertex list and mass. Use integers
or quoted fractions or decimal strings for exact quantities. Specify
either positive pairs or probability triples. All omitted pairs have
probability zero.

~~~powershell
$case = '{"n":3,"weights":["3/2",1,2],"positive":[[0,1],[1,2]],"cover":[[[0,1],"1/2"],[[1,2],"1/2"],[[0],"1/2"],[[2],"1/2"]]}'
$case | python -I -S a2_weighted_round.py -
$mixed = '{"n":3,"weights":["3/2",1,2],"probabilities":[[0,1,"2/3"],[1,2,"3/4"]],"cover":[[[0,1],"1/2"],[[1,2],"1/2"],[[0],"1/2"],[[2],"1/2"]]}'
$mixed | python -I -S a2_weighted_round.py -
python -I -S a2_weighted_test.py
python -I -S a2_weighted_survivors_test.py
~~~

Both examples return the partition $`\{\{1,2\},\{0\}\}`$, cost
$`3/2`$ and supplied-cover cost $`7/4`$. The output fields
$`\mathrm{D}`$ and $`\mathrm{rho}`$ are in the original weight units.
The former is $`\sum_e W_e\bar f_e`$ before normalization. The latter
is the weighted sum of the sign-averaged distances of the overlaps to
the zeros of their respective defect functions.

The implementation stores identical atoms together. It first tries
to extract a part of nonnegative surplus, which is always safe when
the check succeeds. On a failed trial the stability argument implies
that a transfer exists. The algorithm batches equal transfers only
when a step of mass $`x`$ decreases the weighted budget by at least
$`xg w_j/4`$. Halving the integer batch size must succeed by one atom.
Every final partition is checked against its two applicable cost
bounds using rational arithmetic.

Tests cover all 4,034 combinations of half-grid covers through three
vertices, two weight lists at each order and five probabilities per
pair. Further checks include 120 seeded random instances, eight
extreme-weight and rescaling cases with weight ratio up to $`2^{24576}`$,
100 weighted transfer comparisons, and the defect threshold from both
sides and at equality. A separate case exercises an instance where the
potential gives the cheapest candidate. On the star covers of the line
graphs of $`K_4,K_5,K_6,K_7`$, the capped completion attains the
respective optimal costs $`3,15,35,65`$.

The additional tests compare 576 conditional charges and 3,456 individual
draws with an exact recursion on all survivor sets of a five-vertex
instance, using three choices of triple intersection mass. They also
check 4,170 terminal partitions of half-grid inputs and 511 survivor
sets of an interval construction at the block thresholds. On the
eight- and nine-vertex examples in the tests, the extra candidate
gives the cheapest partition and costs 135 and 156 respectively.
