"""A weighted prefix with charges on pairs and triples, and its terminal partition.

All thresholds use the order of the core before any prefix draw.
"""

from collections import Counter
from fractions import Fraction as Q
from math import ceil

from a2_gapexp_constructive import HALF, edge, pairs
from a2_probability_round import loss, mix


def hard(y):
    return Q(9, 20) <= y <= Q(11, 20)


def terminal_terms(V, W, pi, y, n):
    """Terms indexed by pairs for H/2 + 21000 n D and by triples for 10 J."""
    tau = Q(1, 32*n)
    terms = {}
    for i, j in pairs(V):
        e = i, j
        v, p = y[e], pi[e]
        D = W[e]*mix(p, (1-v)*(v-HALF)**2, v)
        H = W[e]*p if hard(v) else Q(0)
        terms[e] = H/2 + 21000*n*D
        if H:
            for x in V-{i, j}:
                if y[edge(i, x)] <= 3*tau and y[edge(j, x)] <= 3*tau:
                    triple = tuple(sorted((i, j, x)))
                    terms[triple] = terms.get(triple, Q(0))+10*H
    return terms


def survival_bases(terms, y, z):
    """One-draw survival on the fixed original distribution of labels."""
    Z = sum(z.values())
    bases = {}
    for a in terms:
        if len(a) == 2:
            rate = 2-y[a]
        else:
            i, j, k = a
            t = sum((mass for s, mass in z.items() if i in s and j in s and k in s), Q(0))
            rate = 3-y[i, j]-y[i, k]-y[j, k]+t
        bases[a] = 1-rate/Z
        assert 0 <= bases[a] <= 1
    return bases


def charges(terms, bases, hit, q):
    powers = {b: b**q for b in set(bases.values())}
    return {a: hit.get(a, 0)+(v-hit.get(a, 0))*powers[bases[a]] for a, v in terms.items()}


def draw_value(s, W, pi, future):
    """The future input contains exactly the terms within the current vertices."""
    value = Q(0)
    for a, v in future.items():
        if s.isdisjoint(a):
            value += v
        elif len(a) == 2:
            value += W[a]*loss(pi[a], a[0] in s and a[1] in s)
    return value


def prefix(V, w, W, pi, z, y, hit, eps, stats):
    n = len(V)
    terms = terminal_terms(V, W, pi, y, n)
    bases = survival_bases(terms, y, z)
    bound = 23000*n*len(W)*max(w.values())**2
    cutoff = (ceil(2*bound*(256*n)**n/eps)-1).bit_length()
    # Equal one-draw survival probabilities have identical powers.
    grouped = Counter()
    for a, v in terms.items():
        grouped[bases[a]] += v-hit.get(a, 0)
    value, q = min((sum(c*b**k for b, c in grouped.items()), k) for k in range(cutoff+1))
    stats["survivor_draws"] += q
    stats["triple_terms"] += len(terms)-len(y)
    cap = value+sum(hit.values())
    parts = []
    for k in reversed(range(q)):
        if not V:
            break
        future = charges(terms, bases, hit, k)
        s = min((label & V for label in z), key=lambda part: draw_value(part, W, pi, future))
        if s:
            parts.append(s)
            V -= s
            terms = {a: v for a, v in terms.items() if s.isdisjoint(a)}
            bases = {a: bases[a] for a in terms}
    return parts, V, sum(terms.values()), cap


def closed_pivots(V, w, adjacent, metric=None):
    """Partition by closed neighborhoods, with a local factor-three check.

    In the second call charge exactly the nonedges with a common active
    neighbor. In the first call use the supplied metric's edge errors.
    """
    parts = []
    while V:
        costs = {}
        for i, j in pairs(V):
            plus = j in adjacent[i]
            if metric is not None:
                charge = metric[i, j] if plus else 1-metric[i, j]
            else:
                charge = int(not plus and bool(V & adjacent[i] & adjacent[j]))
            W = w[i]*w[j]
            costs[i, j] = W, plus, 3*W*charge

        def surplus(s):
            return sum(budget-W*(plus != (i in s and j in s))
                       for (i, j), (W, plus, budget) in costs.items() if i in s or j in s)

        choices = (frozenset({i} | (adjacent[i] & V)) for i in sorted(V))
        part = max(choices, key=surplus)
        if surplus(part) < 0:
            raise ArithmeticError("no closed-neighborhood pivot covers its cost")
        parts.append(part)
        V -= part
    return parts


def block_graphs(U, w, y, n):
    """Build diameter-bounded blocks and the two relations on those blocks."""
    tau = Q(1, 32*n)
    close = {i: set() for i in U}
    metric = {}
    for i, j in pairs(U):
        d = 1-y[i, j]
        metric[i, j] = min(Q(1), 2*d/tau)
        if d <= tau/2:
            close[i].add(j)
            close[j].add(i)
    blocks = closed_pivots(U, w, close, metric)
    index = {i: b for b, group in enumerate(blocks) for i in group}
    mass = {b: sum(w[i] for i in group) for b, group in enumerate(blocks)}
    R = {b: set() for b in mass}
    neighbors = {b: set() for b in mass}
    for i, j in pairs(U):
        a, b = index[i], index[j]
        v = y[i, j]
        if a == b:
            assert 1-v <= tau
        elif v <= tau:
            R[a].add(b)
            R[b].add(a)
        elif hard(v):
            neighbors[a].add(b)
            neighbors[b].add(a)
    return blocks, mass, R, neighbors


def sides(C, mass, R, neighbors):
    """Retain neighbors of one exterior block and minimize uncut R edge weight."""
    outside = sorted(mass.keys()-C)
    if not outside:
        return frozenset(), frozenset()
    x = max(outside, key=lambda b: sum(mass[i] for i in C & neighbors[b]))
    keep = C & neighbors[x]
    if not keep:
        return frozenset(), frozenset()
    edges = [(i, j) for i, j in pairs(keep) if j in R[i]]
    assert all(not (keep & R[i] & R[j]) for i, j in edges)

    def uncut(a):
        return sum(mass[i]*mass[j] for i, j in edges if (i in a) == (j in a))

    first = min((keep & R[p] for p in sorted(keep)), key=uncut)
    return first, keep-first


def terminal_partition(U, w, W, pi, y, n, stats):
    if not U:
        return []
    blocks, mass, R, neighbors = block_graphs(U, w, y, n)
    clusters = closed_pivots(frozenset(mass), mass, R)
    stats["survivor_blocks"] += len(blocks)
    stats["survivor_clusters"] += len(clusters)
    left, right, parts = set(), set(), []

    def join_delta(a, b):
        return sum(W[edge(i, j)]*(1-2*pi[edge(i, j)]) for i in a for j in b)

    for C in clusters:
        a, b = sides(C, mass, R, neighbors)
        parts.extend(blocks[i] for i in sorted(C-a-b))
        if not a and not b:
            continue
        stats["retained_blocks"] += len(a)+len(b)
        first = {i for block in a for i in blocks[block]}
        second = {i for block in b for i in blocks[block]}
        # Future independent orientations contribute the same expectation
        # either way. Only pairs to the already fixed sides can change it.
        same = join_delta(first, left)+join_delta(second, right)
        flipped = join_delta(first, right)+join_delta(second, left)
        if flipped < same:
            first, second = second, first
            stats["orientation_flips"] += 1
        left.update(first)
        right.update(second)
    parts.extend(frozenset(side) for side in (left, right) if side)
    return parts


def candidate(V, w, W, pi, z, y, hit, eps, stats):
    """Return the partition and the two rational bounds for audit checks."""
    n = len(V)
    early, U, terminal, cap = prefix(V, w, W, pi, z, y, hit, eps, stats)
    suffix = terminal_partition(U, w, W, pi, y, n, stats)
    return early, suffix, terminal, cap
