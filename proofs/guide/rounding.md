# Deterministic rounding of an explicit Cluster LP cover

[Overview](../../README.md) · [Proof index](../README.md) · [Original](../a2_gapexp_constructive.md)

Use the budgets (8), trial and certified local inequality (7) of the
[prefix reduction](reduction.md). The rounding algorithm
uses unit vertex weights. Put $`n=|V|`$, $`N=\binom n2`$. The input consists of the
signed complete graph and an explicit list of nonempty columns with
positive rational masses $`z_S`$ summing to one at each vertex.

**Theorem.** A deterministic algorithm, polynomial in the binary input
length, returns a partition of cost at most $`4F(z)/3`$. If the positive
graph is not a disjoint union of cliques, its cost is at most

```math
\frac43 F(z)-\frac{1}{500000}.                 \tag{A}
```

The [paper](../a2_four_thirds_paper/four_thirds.pdf) also proves the additive
bound $`\min_{i<j}w_iw_j/500000`$ for positive product weights whenever
$`L>0`$. Here we specify the algorithm for unit vertex weights.
It requires a supplied cover. Finding the optimal cover is a separate problem.

Return the positive components at zero cost when each is a clique.
Otherwise, write $`h=(131/100)^2`$ and use the nonnegative quantity

```math
\mathcal D=\sum_{ij\in E^-}y_{ij}+
        \sum_{ij\in E^+}(1-y_{ij})(y_{ij}-1/2)^2.
```

The budgets in (8) of the reduction include a deduction of $`3/500`$
times these pair contributions. Hence the exact prefix with residual
budgets has expected charge at most

```math
\frac43F(z)-\frac{3}{500h^2}\mathcal D .        \tag{B}
```

For $`\mathcal D>1/1000`$ the margin exceeds $`0.00203/1000`$.
For $`\mathcal D\le1/1000`$ we use a second option.

## Stopping at a clique that meets all hard pairs

The [full proof](../a2_four_thirds_paper/uniform.tex) gives the following
algorithm. Positive pairs above $`3/4`$ are easy. Other positives are
hard. On the current vertex set $`U`$, let $`H`$ count hard pairs,
$`K`$ sum all $`\kappa_\sigma`$, and $`Q`$ sum them on easy and negative
pairs only. Keep the current restrictions of the original cover.
The potential is

```math
\Psi(U)=K-\tfrac1{45}(\mathbf1_{\{H>0\}}-Q).
```

* If $`H=0`$, return the easy classes at zero cost. The overlap bounds
  make the easy relation, with the diagonal, an equivalence relation.
* If some supported column meets every hard pair without separating
  easy pairs or joining a negative pair, contract the easy classes.
  The column becomes a clique and the rest an independent set.
  Either retain the clique or let each of its vertices choose a
  uniformly random exterior neighbor when it has one. In the latter
  option group by the chosen neighbor and fix the choices by conditional
  expectation. The better option retains at least $`2H/5`$ hard pairs.
* Otherwise take the column $`S`$ minimizing the extraction cost plus
  $`\Psi(U\setminus S)`$. Every extraction that eliminates all hard
  pairs in this case must err on some easy or negative pair. The
  first-hit identity for $`K`$ and $`Q`$ therefore guarantees that
  the extraction cost plus the new potential is at most the old one.

The returned cost is at most $`\Psi(V)`$. Also compute the residual-grid
partition described below on the entire input, with no prefix. Take
the cheaper solution. With $`\alpha=h^{-3/2}<.45`$, the weighted average
$`\alpha\mathcal B+(1-\alpha)\Psi(V)`$ is below $`4F(z)/3-.0104`$
by Section 6 of the paper. This leaves more than $`.01`$ after the
grid error.

## Precision and derivatives

Set $`\epsilon=10^{-9}`$ and $`C=50`$. For both signs write (8) as
$`B_\sigma(y)=\sum_{j=0}^8 b_{\sigma,j} y^j`$. Expanding each power of
$`2-y`$ by the binomial theorem gives

```math
\sum_{\sigma,j} \big(1+j+j(j-1)\big)|b_{\sigma,j}|
                =\frac{6922113139133}{144000000000}< C,\qquad
 g_*=-B_+'(1)=\frac{123038094083}{144000000000}>0.
```

For $`0\le y\le1`$ the triangle inequality term by term bounds the
absolute values of $`B_\sigma,B_\sigma',B_\sigma''`$ by this same sum.
The algorithm can equally take any larger constant.

## A rational, deterministic prefix

Write $`Z=\sum_S z_S\le n`$. The superposition of all clocks up to
time $`\log h`$ has count $`Q`$ of Poisson mean $`Z\log h`$.
Conditional on $`Q=q`$, the ordered labels are independent draws with
probabilities $`z_S/Z`$ from the **original** list, even when a drawn
column has already been fully assigned. For $`q`$ remaining draws a
surviving pair has expected future charge

```math
A_q(y,\sigma)=(1-p_q)\kappa_\sigma(y)+p_q B_\sigma(y),
 \qquad p_q=(1-(2-y)/Z)^q ,
```

where $`p_0=1`$. The charge is the actual error if resolved and the
budget otherwise. Summing over the initial pairs and averaging over
$`Q`$ gives $`4F(z)/3`$ less the slack in (B).

Take $`K=n+\lceil\log_2(2CN/\epsilon)\rceil`$, computed by integer
comparisons. The Poisson generating function with mean
$`\lambda=Z\log h`$ gives
$`\mathbb E[2^Q]=e^{-\lambda}\sum_{q\ge0}(2\lambda)^q/q!=h^Z<2^n`$.
Markov's inequality gives $`\Pr(Q>K)\le2^{n-K}`$. For any count the
total expected charge lies in $`[-CN,CN]`$, since each $`A_q`$ is a
convex combination of $`\kappa_\sigma`$ and $`B_\sigma`$. Replacing
$`Q`$ by $`\min(Q,K)`$ therefore changes the expected total charge by
at most $`2CN\,2^{n-K}\le\epsilon`$.
Enumerate $`q=0,\ldots,K`$ and select the least total charge
$`\sum A_q`$. This is at most the expectation for the truncated count.
At each next draw minimize the immediate extraction cost plus the sum
of $`A_{q-1}`$ on survivors over the original list of labels, allowing
empty draws. The weighted average of these options equals the previous
charge, so the total cannot increase. All charges are rational, with
powers of exponent at most $`K=O(n+\log n)`$. No Poisson probabilities
or logarithms of $`h`$ need to be evaluated by the algorithm.

## Residual descent with equal masses

The following procedure works on any residual signing and explicit
cover. It returns a partition of cost at most its initial
$`\mathcal B(z)+\epsilon`$, where $`\mathcal B=\sum_{i<j}B_{\sigma_{ij}}(y_{ij})`$.
Let $`m`$ be the initial number of
nonempty columns in the residual list. For an empty residual return
immediately. Choose an integer

```math
D=\left\lceil\max\{1,\ CNm/\epsilon,\ 2Cn/g_*\}\right\rceil.
```

Replace each column of mass $`z_S`$ by $`\lfloor Dz_S\rfloor`$ labelled
copies of mass $`1/D`$, filling each row's deficit with singleton copies.
Each pair overlap decreases by at most $`m/D`$. Thus the total budget
increases by at most $`CNm/D\le\epsilon`$. This rounding is performed
only once. The resulting cover has at most $`nD`$ nonempty atoms since
each row belongs to exactly $`D`$ atoms.

Repeat the following operations, starting again at the first operation
after every change.

1. **Change a sign.** If (2) fails, flip that pair's sign. The budget
   decreases by more than one. The cost of any fixed partition changes
   by at most one under this operation.
2. **Move one vertex between two atoms.** For every vertex $`j`$ and
   every pair of labelled atoms $`A,B`$ with $`j\in A`$, $`j\notin B`$,
   test the quantity

```math
H_j(A,B)=\sum_{i\ne j}G_{\sigma_{ij}}(y_{ij})
                   (\mathbf1_{i\in A}-\mathbf1_{i\in B}).
```

   If $`H_j(A,B)<-g_*/2`$, move $`j`$ from $`A`$ to $`B`$ and discard
   $`A`$ if it becomes empty. This preserves all row masses. Only pairs
   incident to $`j`$ change, each by at most $`1/D`$ in overlap. Their
   combined first-order budget change is $`H_j(A,B)/D`$, because
   $`G=-B'`$. The actual change is at most

```math
-g_*/(2D)+Cn/(2D^2)\le -g_*/(4D).
```

3. **Extract one part.** If no change above is available, the trial
   of the prefix reduction gives a nonempty part of nonnegative surplus,
   as proved below. Output this part and restrict all atoms to survivors,
   dropping empty atoms. Stop when no vertices remain.

To justify operation 3, fix distinct $`j,k`$ and use
$`a=y_{ij}`$, $`b=y_{ik}`$, $`c=y_{jk}`$, $`t=y_{ijk}`$ as in the
reduction. For $`c<1`$, average $`H_j(A,B)`$ over an atom $`A`$ drawn
uniformly from those containing $`j`$ but not $`k`$, and $`B`$ uniformly
from those containing $`k`$ but not $`j`$. Both lists have
$`D(1-c)>0`$ entries. The mean incidence difference for $`i`$ is
$`(a-b)/(1-c)`$. Stability of operation 2 gives

```math
\sum_{i\ne j}G_a(a-b)\ge-(g_*/2)(1-c).
```

The omitted term at $`i=j`$ is $`g_*(1-c)`$. Restore it, repeat with
$`j,k`$ interchanged, and add. Multiplication by $`u_c/(1-c)`$ proves
$`\sum_i U_i(j,k)\ge0`$ even when $`1-c`$ is arbitrarily small.
At $`c=1`$ the $`U_i`$ are zero by definition.

For $`0<c<1`$, instead draw $`A`$ uniformly from atoms containing both
$`j,k`$, and $`B`$ from those containing $`k`$ but not $`j`$. The mean
incidence difference is

```math
\frac{t}{c}-\frac{b-t}{1-c}
                       =\frac{t-cb}{c(1-c)} .
```

Thus

```math
\sum_{i\ne j}G_a(t-cb)\ge-(g_*/2)c(1-c).
```

Restoring $`i=j`$ adds $`g_*c(1-c)`$. Reverse the two rows and average
the full sums, then multiply by $`V_c`$, to give
$`\sum_i Z_i(j,k)\ge0`$. At $`c=0,1`$ these terms vanish directly,
as do both row terms when $`j=k`$. The nonnegative sums needed in (5)
therefore hold with this fixed local tolerance.

All signed types now satisfy (2). Sum (7) over ordered triples, include
the nonnegative covariance sums and the two nonnegative row sums just
proved, and divide by twice the current number of vertices. As in (6),
this lower bounds the trial's expected actual surplus by zero. To find
a part deterministically, enumerate the pivot, incident atom and
positive-length intervals between the sorted positive-arm thresholds
together with $`0,1`$. For each choice the positive selections are fixed
and the negative coins are independent. The expected surplus is the sum
of pair terms computed from these selection probabilities. Choose a
maximum and fix each remaining coin in turn to maximize the conditional
expectation over its possible outcomes. This cannot decrease surplus.
The pivot is always selected.

Each extraction costs at most the budget it removes. Each flip's budget
decrease covers the possible additional unit when evaluating the output
on the preceding signing. Moving a vertex between atoms changes no
partition cost. Telescoping proves the claimed residual cost bound.
At every step $`|\mathcal B|\le CN`$, and extraction cannot increase
the budget because its cost is nonnegative. Thus there are at most
$`2CN/\min(1,g_*/(4D))`$ flips and moves together, and at most $`n`$
extractions. Both $`D`$ and $`nD`$ are polynomial in the input length.
Enumeration and all rational operations have polynomial bit complexity.
In particular the search uses only overlap multiples of $`1/D`$ and
fixed-degree rational polynomials after the initial rounding.

The prefix and residual procedures together lose at most $`2\epsilon`$.
When $`\mathcal D>.001`$, subtracting this from the saving in (B)
leaves more than $`1/500000`$. In the complementary case, comparing with
the potential procedure costs only one grid error. This proves (A).

For arbitrary positive real vertex weights, normalize the smallest pair
weight to one and use weighted sums in the potential. An erroneous
extraction on a negative or easy pair then costs at least one as required.
The direct residual inequality supplies the other bound without a grid
error. Undoing the normalization proves the stated weighted margin.

## Exact reference implementation

The [Python routine](../a2_gapexp_constructive.py) uses fractions and the
univariate polynomials from [the separate verifier](../a2_gapexp_multi.py).
It takes $`n`$, the positive pairs on vertices $`0,\ldots,n-1`$, and a
list of columns, each given as a vertex list followed by a rational mass.
Use strings for noninteger masses. For example, these commands round
the half-cover of a four-cycle and run the [test suite](../a2_gapexp_constructive_test.py)
using only the Python standard library.

~~~powershell
$case = '{"n":4,"positive":[[0,2],[0,3],[1,2],[1,3]],"cover":[[[0,2],"1/2"],[[0,3],"1/2"],[[1,2],"1/2"],[[1,3],"1/2"]]}'
$case | python -I -S a2_gapexp_constructive.py -
python -I -S a2_gapexp_constructive_test.py
~~~

The sample returns $`\{1,3\},\{0,2\}`$ with cost $`2`$ and $`F=2`$.
The implementation uses three shortcuts that preserve the proof.

* After sign changes it first tries to find a part of nonnegative
  surplus. Any such part is valid immediately. A failed trial implies
  that an improving move exists by the stability argument above.
* It stores identical atoms together with their combined mass.
  For each $`j`$, the score of a column $`S`$ is
  $`\sum_{i\in S\setminus\{j\}}G_{\sigma_{ij}}(y_{ij})`$.
  The minimum score among columns containing $`j`$ minus the maximum
  among those missing $`j`$ is the smallest possible $`H_j(A,B)`$.
  Scanning in nonincreasing mass order finds a permitted move maximizing
  $`\min(z_A,z_B)`$ without expanding any column into individual atoms.
* It tries to move that much mass, then halves the integer number of
  atoms, rounding down, until a step of mass $`x`$ decreases the budget
  by at least $`xg_*/4`$. At one atom this is guaranteed by operation 2.
  Every accepted step has the required decrease of at least $`g_*/(4D)`$.

The exact tests enumerate all signings through four vertices together
with all covers of masses in $`\tfrac12\mathbb Z_{\ge0}`$. Each row
chooses two distinct atom labels, either old or fresh. Sorting the
multiset of column masks removes label permutations. The cover counts
for $`n=0,1,2,3,4`$ are $`1,1,3,16,139`$, giving 9,032 full rounds.
The tests separately compare compressed move selection with exhaustive
single-atom search on the same inputs after sign adjustment. They check
5,938 moves and 3,093 nonempty stable cases, with the empty case handled
directly. A further 168 rounds include $`\mathcal D=1/1000`$, both sides of
the threshold, and rational perturbations below the grid resolution.
Another 160 tests apply the residual procedure directly. The suite checks
326 split graphs, including classes of easy twins, and the three line graphs
of $`K_4,K_5,K_6`$. A seven-vertex test exercises the branch in which the
grid method beats the potential method. Another 48
directed variations on two stable covers compare the derivative sums
with the literal averages over pairs of atoms. These include
$`c=1/(10^{40}+1)`$ and $`c=1-1/(10^{40}+1)`$.
Two further cases use 2,201-digit and 4,501-digit input denominators.
Both round-trip exactly even when the reduced output denominator exceeds
the default Python integer-to-decimal limit.

## Probability costs

Appendix B of the [paper](../a2_four_thirds_paper/four_thirds.pdf) extends the
theorem to pairs costing $`\pi_{ij}`$ when cut and $`1-\pi_{ij}`$ when joined.
The [probability implementation](../a2_probability_round.py) takes a list of
triples giving the endpoints and $`\pi_{ij}`$. Each omitted pair has
$`\pi_{ij}=0`$. A pair at $`1/2`$ counts as positive in the majority graph.
The example below gives $`F=1`$, cost $`11/12`$, and $`\bar{\mathcal D}=7/24`$.

~~~powershell
$case = '{"n":3,"probabilities":[[0,1,"2/3"],[1,2,"3/4"]],"cover":[[[0,1],"1/2"],[[1,2],"1/2"],[[0],"1/2"],[[2],"1/2"]]}'
$case | python -I -S a2_probability_round.py -
python -I -S a2_probability_test.py
~~~

The [probability tests](../a2_probability_test.py) include 2,017 exhaustive
small cases, 80 direct residual rounds, and all 64 ordered triples of a
four-vertex example. Twelve of those triples have a strictly negative
formal diagonal contribution.
