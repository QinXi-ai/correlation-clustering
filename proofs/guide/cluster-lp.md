# The sharp integrality gap of the cluster LP for correlation clustering

[Overview](../../README.md) · [Proof index](../README.md) · [Original](../A2_FOUR_THIRDS_README.md)

[Manuscript](../a2_four_thirds_paper/four_thirds.pdf) · [LaTeX source](../a2_four_thirds_paper/four_thirds.tex) · [中文证明](cluster-lp.zh-CN.md) · [Reference run](../a1_search_results/a2_prefix_validation.txt)

This supplement accompanies a computer-assisted research proof. The graph is complete and every pair has a sign. Every nonempty vertex set is an allowed LP column. With minimum partition cost $`I`$, minimum fractional cost $`L`$ and the cost $`F(z)`$ of any feasible cover, the result is

```math
3I\le 4L\le4F(z).
```

The supremum of $`I/L`$ is $`4/3`$. For a finite signed instance with $`L>0`$ the additive saving is at least $`1/500000`$ times the smallest pair weight. Section 6 proves this uniform margin. The proof allows positive product weights. Appendix B covers pairs with cut and join costs summing to their product weight.

For fixed order $`n`$, the worst ratio is $`4/3-\Theta(n^{-3/2})`$. Section 9 gives the [unit-weight rate](../a2_four_thirds_paper/finite.tex), and Appendix C gives the [same order for product weights](../a2_four_thirds_paper/rate.tex). On the line graph of $`K_m`$ for $`m\ge5`$, writing $`T=\binom m3`$, we obtain $`L=3T/2`$ and $`I=2T-5`$. Thus $`I/L`$ tends to $`4/3`$ and $`4L/3-I`$ stays equal to five. The [counting proof](../a2_four_thirds_paper/lower.tex) is independent of the computer-assisted upper bound.

## Reproduce the checks

Extract the entire archive. Run the following command from the extracted directory, with Python 3.10 or newer. Only the standard library is required. On systems where Python 3 is named `python3`, substitute that name.

~~~text
python -I -S a2_prefix_verify_all.py
~~~

A successful run ends with `ALL_CHECKS_PASSED`. The driver checks `SHA256SUMS` when present, rebuilds both JSON files in a temporary directory, compares their contents, and uses fresh interpreter processes for the separate calculations. It enables assertions for the tests that use them. It does not need a solver, internet access, a TeX installation or any previously computed coefficients. Times in the reference log can vary. The checks verify the finite inequalities and test the implementations. The mathematical reduction, induction, strictness and running time arguments are in the paper.

### Minimal checks

Each row below can be run separately. For the smallest independent replay, only the first script and the [mesh](../a1_search_results/a2_prefix_mesh.json) are needed. The mesh contains integer coordinates and bisection instructions. It contains no polynomial coefficients.

| Command | What it verifies |
|---|---|
| `python -I -S -O a2_prefix_replay.py` | Domain volumes and separation, joint probabilities by hit states, and signs of 732,134 coefficients by finite differences. |
| `python -I -S -O a2_prefix_certificate.py` | Symbolic construction and subdivision from scratch, with 620,300 coefficients at their actual degrees. |
| `python -I -S -O a2_prefix_consistency.py` | Entry-by-entry agreement after degree elevation and normalization, plus six deliberately invalid inputs. |
| `python -I -S -O a2_prefix_manuscript_check.py` | Two tables read from `certificate.tex` and `reproduction.tex`, convex clipping and direct polynomial multiplication, with independently transcribed formulas. |

The checks cover every real point of the eight signed domains by polynomial nonnegativity on closed tetrahedra. In both degree conventions, 272 initial tetrahedra give 794 root tests and 867 leaves. There are 1,555 zero coefficients at actual degree and 1,611 after elevation. The face with a unit overlap is proved separately in Section 5. The [reduction](reduction.md), [certificate details](certificate.md) and [different triangulation](alternative-mesh.md) explain the derivation.

### Rounding a supplied cover

The [algorithm notes](rounding.md) include runnable examples for the [signed](../a2_gapexp_constructive.py) and [probability](../a2_probability_round.py) implementations. Both take a graph with unit vertex weights and an explicit rational cover. Use zero-based vertices and strings for nonintegral rational numbers. For example, save the following as `cycle.json` and run `python -I -S a2_gapexp_constructive.py cycle.json`.

~~~json
{
  "n": 4,
  "positive": [[0,2],[0,3],[1,2],[1,3]],
  "cover": [
    [[0,2],"1/2"], [[0,3],"1/2"], [[1,2],"1/2"], [[1,3],"1/2"]
  ]
}
~~~

The fractional and returned costs are both 2. The program reports the partition, original cost, fractional objective, defect and distance sum. It does not compute the optimal LP solution. The small-instance tests are regression tests and are unnecessary for the universal inequality.

For the finite-size guarantees with binary-encoded vertex weights, use the [weighted algorithm](../a2_weighted_round.py) and [its documentation](weighted-rounding.md). This implementation accepts signs or rational probability costs. The [survivor procedure](../a2_weighted_survivors.py) evaluates conditional charges using pairs and triples. It requires no joint law beyond that of the supplied columns. For an example, save the following as `weighted.json` and call `python -I -S a2_weighted_round.py weighted.json`.

~~~json
{
  "n": 3,
  "weights": ["3/2",1,2],
  "positive": [[0,1],[1,2]],
  "cover": [
    [[0,1],"1/2"], [[1,2],"1/2"], [[0],"1/2"], [[2],"1/2"]
  ]
}
~~~

The cover costs $`7/4`$. The partition with parts $`\{0\},\{1,2\}`$ costs $`3/2`$. The [weighted tests](../a2_weighted_test.py) include extreme weight ratios, and the [conditional checks](../a2_weighted_survivors_test.py) compare each update to direct enumeration. The [finite-size checker](../a2_prefix_margin_check.py) verifies the rational constant bounds separately.

### Additional checks

The full driver also tests [one or more negative pairs](negative-pairs.md) and [a separate calculation for several negative pairs](two-or-three-negatives.md). A separate [clique-only result](clique-covers.md) is included because it guarantees a partition into positive cliques. The main theorem does not require clique columns. The optional clique-only generator `a2_majority_certificate.py` uses SymPy. The driver uses its independent standard-library replay and needs no SymPy installation.

### Typesetting

The compiled PDF is included. To rebuild it, change into `a2_four_thirds_paper` and run `pdflatex -halt-on-error four_thirds.tex` twice with the packages listed in its preamble. Verify the archive before overwriting the included PDF, since a new compilation may change embedded timestamps and the file digest.
