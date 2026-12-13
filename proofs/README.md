# Proof index

[Research overview](../README.md) · [中文导读](guide/three-papers.zh-CN.md) · [All three papers and checks](https://github.com/QinXi-ai/correlation-clustering/raw/main/a2_line_moment_paper/a2_proofs.zip)

The links below open versions typeset for GitHub. The [manifest](A2_SHA256SUMS) covers the original files in this directory. Run the commands here or in the root of the extracted archive.

## The ordinary cluster LP

| To check | Start here |
| --- | --- |
| The theorem, definitions and reproduction steps | [Overview](guide/cluster-lp.md) · [中文证明](guide/cluster-lp.zh-CN.md) |
| Why signed triples suffice | [Reduction and parameters](guide/reduction.md) |
| Nonnegativity on the whole continuous domain | [Rational certificate](guide/certificate.md) · [Independent calculation](guide/alternative-mesh.md) |
| Cases with negative edges | [One or more negatives](guide/negative-pairs.md) · [Two or three negatives](guide/two-or-three-negatives.md) |
| How to round an explicit cover | [Unit weights](guide/rounding.md) · [Product weights](guide/weighted-rounding.md) |
| Partitions into positive cliques | [Three conditional samples](guide/clique-covers.md) |

## Pair moments and line graphs

- [Pair moments and the improved approximation](guide/pair-moments.md) · [中文说明](guide/pair-moments.zh-CN.md)
- [Three limits on the same family of graphs](../a2_line_moment_paper/README.md) · [中文推导与对照表](guide/three-papers.zh-CN.md)

## Verify

With Python 3.10 or newer, the following command checks all three manuscripts offline.

~~~sh
python -I -S -B a2_line_verify_all.py --all
~~~

The final line is `ALL_THREE_CHECKS_PASSED`. [Compare the reference run](a1_search_results/a2_line_archive_replay.txt) or [view the GitHub run](https://github.com/QinXi-ai/correlation-clustering/actions/workflows/verify.yml).
