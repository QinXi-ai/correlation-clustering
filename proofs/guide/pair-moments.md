# Pair moments and an approximation below four thirds

[Overview](../../README.md) · [Proof index](../README.md) · [Original](../A2_MOMENTS_README.md)

[Companion manuscript](../a2_moment_paper/moments.pdf) · [LaTeX source](../a2_moment_paper/moments.tex) · [中文说明](pair-moments.zh-CN.md) · [Reference run](../a1_search_results/a2_moment_validation.txt) · [Base manuscript and certificate](../a2_four_thirds_paper/four_thirds_supplement.zip)

The companion result uses the quantitative cover estimate of the base manuscript. The proof of the ordinary cluster-LP gap is independent of the companion result.

For a complete signed graph, let $`I`$ be the minimum partition cost, $`L`$ the cluster LP value, and $`L_\triangle`$ the value obtained by adding triangle partition laws and a partially specified positive semidefinite matrix on pairs and a constant. The [definition and statements](../a2_moment_paper/overview.tex) give

```math
L\le L_\triangle\le I\le (4/3-2\cdot10^{-22}) L_\triangle.
```

The supremum of $`I/L`$ remains $`4/3`$. The improvement is relative to the strengthened relaxation. The degree-two and degree-four results in [Appendix A](../a2_moment_paper/lifts.tex) concern the specific Boolean column formulation with cover equalities.

The [threshold argument](../a2_moment_paper/thresholds.tex) treats a special class that includes the line graphs of complete graphs and two high-girth line graph families. On those sequences the degree-two gap tends to $`4/3`$. At degree $`2k\ge4`$ the limiting upper bound is $`1/(1-1/(4(k+1)^3))`$, giving $`108/107`$ at degree four. This is a bound for a relaxation with exponentially many column variables.

The manuscript gives a deterministic algorithm for graph input. The guarantee relative to $`L_\triangle`$ uses [García-Soriano and Schohn, Theorem E.4](https://arxiv.org/html/2607.27829v3#A5.Thmtheorem4) for bounded-weight approximate separation. The gap argument uses no separation oracle. The [alternative construction](../a2_moment_paper/hierarchy.tex) achieves the same ratio relative to $`I`$ with large size-labeled local distributions in place of that external result. [Appendix C](../a2_moment_paper/product.tex) extends both guarantees to rational probability costs and positive rational vertex weights. These algorithms are of theoretical interest. The supplement contains exact checks and finite regressions. It does not implement the full approximation algorithm.

## Verify

Extract the entire companion zip. Use Python 3.10 or newer with only the standard library. Starting in the extracted directory, run

~~~text
python -I -S -B a2_moment_verify_all.py --with-base
~~~

This verifies the manifest, checks the calculations below, checks the SHA-256 of the embedded base supplement, extracts that archive into a temporary directory and runs its full verification. The last line is `MOMENT_CHECKS_PASSED`. Omit `--with-base` to skip executing the nested verification. In either case the original embedded archive remains unchanged. Its SHA-256 is `1af768daf14964f0f55fcabdd14264860d2b92cd982e272bbc2bdd3d85c07da8`.

| Program | Scope |
|---|---|
| [Triangle and distance checks](../a2_moment_triangle_check.py) | Bounds over real intervals for all 758 contact patterns using only triangle laws and the vector inequalities. |
| [Rational calculations](../a2_moment_numeric.py) | Rounding constants, optimization errors, the signed clock construction, conditional variances and clone bounds. |
| [Peeling checks](../a2_moment_peel_check.py) | Contraction, weighted edge counts, median-degree charges and a separate check for a stronger five-vertex consistency hypothesis. |
| [Repair checks](../a2_moment_repair_check.py) | All 294,912 orders of first appearances over 12,288 graph and multiplicity choices. |
| [Lift checks](../a2_moment_lifts_check.py) | Boolean and Gram identities, partition examples, and two explicit degree-two witnesses. |
| [Threshold checks](../a2_moment_threshold_check.py) | Degree budgets, weighted projection examples, and the integration formula for line graphs. |

These checks do not certify the external separation theorem or replace the deductions in the paper. See the [scope appendix](../a2_moment_paper/checks.tex). To reproduce the base proof independently, extract the nested archive and follow its own README. No network, solver or TeX installation is needed for either verification.

## Typeset

Run `pdflatex -halt-on-error moments.tex` twice inside `a2_moment_paper`. The PDF is included. Recompilation can change the PDF timestamp, so use a separate directory to keep the archived hash intact.
