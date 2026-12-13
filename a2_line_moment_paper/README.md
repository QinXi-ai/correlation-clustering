# Pair moments on line graphs

[**Note (PDF)**](line_moments.pdf) · [Source](../proofs/a2_line_moment_paper/line_moments.tex) · [Complete archive](https://github.com/QinXi-ai/correlation-clustering/raw/main/a2_line_moment_paper/a2_proofs.zip) · [中文推导](../proofs/guide/three-papers.zh-CN.md)

Take the edges of $K_m$ as items, with positive pairs for edges that meet. On these instances the same partition optimum $I$ gives three distinct limiting ratios as $m$ tends to infinity.

| Relaxation | Limiting ratio | Proof |
| --- | --- | --- |
| Cluster LP | $4/3$ | [Star decomposition](../proofs/a2_four_thirds_paper/lower.tex) |
| Compact wedge SDP | $(2+\sqrt{2})/3$ | [Conflict graph spectrum](../proofs/a2_line_moment_paper/compact.tex) |
| Triangle laws and pair moments | $(9+\sqrt{17})/12$ | [Reflection at a host edge](../proofs/a2_line_moment_paper/complete.tex) |

All three limits have analytic proofs. The [six-vertex host](../proofs/a2_line_moment_paper/six.tex) uses a separate computer-assisted optimality certificate.

From the extracted archive or the [proofs directory](../proofs), run the checks for this note with Python 3.10 or newer.

~~~sh
python -I -S -B a2_line_verify_all.py
~~~

The final line is `LINE_NOTE_CHECKS_PASSED`. Add `--all` to include both earlier manuscripts. [Back to the research overview](../README.md)
