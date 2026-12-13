"""Exact finite checks of the permutation repair bound in repair.tex.

Run with python -I -S -B a2_moment_repair_check.py. No project imports.

Each of the six pairs of four labelled groups has four possible states:
absent, in G* only, in G and G* only, or in all of H, G and G*. For each
of these 4**6 nested graph triples we use three multiplicity profiles.
They give 12,288 cases. The four groups need not satisfy any local laws.

An entry m[i] is an integer number of true twins in the expanded unweighted
graph. They form a clique in all three graphs and have identical external
neighbors. A private group becomes m[i] different singleton parts. Even those
vertices remain available as labels. Within a group, only the first clone to
appear can influence an active vertex. Thus the 24 orders of first appearances
suffice, with exact probabilities determined by the multiplicities.

The reported counts are numbers of graph/profile cases. A singleton label is
used if at least one of the 24 orders makes an active group choose the name
of a private singleton. Shared use requires two distinct active groups to
choose the very same private singleton in one order.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import lcm, prod


V = tuple(range(4))
PAIRS = tuple(combinations(V, 2))
ORDERS = tuple(permutations(V))
PROFILES = ((1, 1, 1, 1), (1, 2, 31, 127), (2, 5, 61, 10**12 + 1))
LAMBDA = Fraction(7, 100)


def check(condition, *context):
    if not condition:
        raise AssertionError(context)


def mass(m, groups):
    return sum(m[i] for i in groups)


def closed(graph, i):
    return {i} | {v for e in graph if i in e for v in e}


def order_tree(m):
    """Integer masses on all first-appearance prefixes, in one common scale."""
    # The first unseen group is sampled in proportion to its remaining
    # population. All clones of an unseen group are still available.
    probabilities = {
        order: prod(Fraction(m[v], mass(m, order[k:])) for k, v in enumerate(order))
        for order in ORDERS
    }
    check(sum(probabilities.values()) == 1)
    scale = lcm(*(p.denominator for p in probabilities.values()))
    weights = Counter()
    for order, prob in probabilities.items():
        for k in range(5):
            weights[order[:k]] += prob.numerator * (scale // prob.denominator)
    children = {p: [p + (v,) for v in V if v not in p] for p in weights if len(p) < 4}
    check(len(weights) == 65 and weights[()] == scale)
    return weights, children


def label_data(m, h, weights):
    """Compute agreement masses directly from intersections and unions."""
    neighborhoods = [closed(h, i) for i in V]
    labels = {order: tuple(next(v for v in order if v in group)
                           for group in neighborhoods) for order in ORDERS}
    agreements = {prefix: {} for prefix in weights}
    for e in PAIRS:
        x, y = e
        both = neighborhoods[x] & neighborhoods[y]
        either = neighborhoods[x] | neighborhoods[y]
        for p, weight in weights.items():
            first = next((v for v in p if v in either), None)
            if first is None:
                value, remainder = divmod(weight * mass(m, both), mass(m, either))
                check(remainder == 0)
            else:
                value = weight if first in both else 0
            agreements[p][e] = value
    return labels, agreements


def verify_case(m, h, g, star, weights, children, labels, agreements):
    pair_size = {(i, j): m[i] * m[j] for i, j in PAIRS}
    degree = [mass(m, closed(star, i)) for i in V]
    size = [mass(m, closed(h, i)) for i in V]
    private = {i for i in V if size[i] < LAMBDA * degree[i]}
    active = set(V) - private
    private_cost = sum(m[i] * (m[i] - 1) // 2 for i in private)
    active_pairs = [e for e in PAIRS if active.issuperset(e)]

    # Evaluate actual partitions on G for all 24 possible orders. The name
    # assigned to a private group is irrelevant to the group's own membership.
    used = shared = False
    actual = {}
    for order in ORDERS:
        names = labels[order]
        borrowed = [names[i] for i in active if names[i] in private]
        used |= bool(borrowed)
        shared |= len(set(borrowed)) < len(borrowed)
        cost = private_cost
        for i, j in PAIRS:
            together = i in active and j in active and names[i] == names[j]
            if together != ((i, j) in g):
                cost += m[i] * m[j]
        actual[order] = cost * weights[order]
    for prefix in sorted(children, key=len, reverse=True):
        actual[prefix] = sum(actual[child] for child in children[prefix])

    # Independently compute the conditional costs used by the deterministic
    # procedure. Every value is scaled by the mass of the given prefix.
    base = private_cost + sum(pair_size[e] for e in g)
    adjustments = {e: (-pair_size[e] if e in g else pair_size[e]) for e in active_pairs}
    predicted = {
        p: base * prob + sum(k * agreements[p][e] for e, k in adjustments.items())
        for p, prob in weights.items()
    }
    check(predicted == actual, "conditional cost", m, h, g, star)
    prefix = ()
    while prefix in children:
        best = min(children[prefix], key=lambda p: Fraction(predicted[p], weights[p]))
        check(actual[best] * weights[prefix] <= actual[prefix] * weights[best])
        prefix = best

    # Only triples from distinct groups can induce wedges of H. An expanded
    # triple of groups i,j,k accounts for m[i] m[j] m[k] vertex triples.
    wedge_sum = sum(
        Fraction(prod(m[i] for i in tri), sorted(degree[i] for i in tri)[1])
        for tri in combinations(V, 3)
        if sum(e in h for e in combinations(tri, 2)) == 2
    )
    lost = sum(pair_size[e] for e in g - h)
    isolation = 2 * LAMBDA / (1 - LAMBDA) * sum(pair_size[e] for e in star - h)
    repair = 3 / LAMBDA * wedge_sum
    isolated_edges = private_cost + sum(pair_size[e] for e in h if e not in active_pairs)
    active_errors = sum(
        pair_size[e] * (weights[()] - agreements[()][e] if e in h else agreements[()][e])
        for e in active_pairs
    )
    check(isolated_edges <= isolation, "singleton bound", m, h, star)
    check(active_errors <= repair * weights[()], "wedge bound", m, h, star)
    mean = Fraction(actual[()], weights[()])
    check(Fraction(actual[prefix], weights[prefix]) <= mean <= lost + isolation + repair,
          "total bound", m, h, g, star)
    return bool(private), used, shared


def main():
    totals = Counter()
    for m in PROFILES:
        weights, children = order_tree(m)
        counts = Counter()
        for mask in product((0, 1), repeat=len(PAIRS)):
            h = {e for e, bit in zip(PAIRS, mask) if bit}
            labels, agreements = label_data(m, h, weights)
            rest = [e for e in PAIRS if e not in h]
            for colors in product((0, 1, 2), repeat=len(rest)):
                g = h | {e for e, c in zip(rest, colors) if c == 2}
                star = g | {e for e, c in zip(rest, colors) if c == 1}
                private, used, shared = verify_case(
                    m, h, g, star, weights, children, labels, agreements)
                counts.update(cases=1, private=int(private), used=int(used), shared=int(shared))
        check(counts["cases"] == 4**6)
        print("multiplicities", m, dict(counts))
        totals.update(counts)
    check(totals["cases"] == 12288 and totals["private"] == 6608)
    check(totals["used"] == 1824 and totals["shared"] == 96)
    print("all profiles", dict(totals))
    print("orders checked", totals["cases"] * len(ORDERS),
          "prefixes checked", totals["cases"] * 65)
    print("MOMENT_REPAIR_CHECKS_PASSED")


if __name__ == "__main__":
    main()
