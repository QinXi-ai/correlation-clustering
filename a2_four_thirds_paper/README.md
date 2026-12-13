# The sharp integrality gap of the cluster LP for correlation clustering

[**Paper (PDF)**](four_thirds.pdf) · [Source](../proofs/a2_four_thirds_paper/four_thirds.tex) · [Standalone supplement](https://github.com/QinXi-ai/correlation-clustering/raw/main/a2_four_thirds_paper/four_thirds_supplement.zip) · [中文证明](../proofs/a2_prefix_four_thirds.md)

For minimum-disagreement correlation clustering on complete signed graphs, the supremum of $I/L$ is $4/3$. This holds for unit costs and for positive product weights. At fixed order $n$ the worst gap is $4/3-\Theta(n^{-3/2})$.

| Question | Where to look |
| --- | --- |
| How does the argument handle graphs of arbitrary size? | [The sampling budget](../proofs/a2_four_thirds_paper/budget.tex) and [the reduction to signed triples](../proofs/a2_four_thirds_paper/reduction.tex) |
| What needs a computer? | [The local inequality](../proofs/a2_four_thirds_paper/certificate.tex) and [the subdivision tables](../proofs/a2_four_thirds_paper/reproduction.tex) |
| Why is the constant sharp? | [The exact count on line graphs](../proofs/a2_four_thirds_paper/lower.tex) |
| How can I round a supplied cover? | [Example inputs](../proofs/A2_FOUR_THIRDS_README.md) and [the deterministic algorithm](../proofs/a2_four_thirds_paper/algorithm.tex) |

From the extracted supplement or the [proofs directory](../proofs), run the full check for this paper with Python 3.10 or newer.

~~~sh
python -I -S -B a2_prefix_verify_all.py
~~~

The final line is `ALL_CHECKS_PASSED`. [Back to the research overview](../README.md)
