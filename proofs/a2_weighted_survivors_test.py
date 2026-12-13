"""Independent exact checks of the weighted survivor algorithm.

Run python -I -S a2_weighted_survivors_test.py without optimization flags.
"""

import sys
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import comb, isqrt

if __name__ == "__main__":
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parent))

import a2_weighted_round as r
import a2_weighted_survivors as alg


def subsets(V):
    return [frozenset(s) for d in range(len(V)+1) for s in combinations(sorted(V), d)]


def terminal_value(U, W, pi, y, n):
    """Evaluate the defining sums directly, without collecting triple terms."""
    H = D = J = Q(0)
    for i, j in combinations(sorted(U), 2):
        p, v, weight = pi[i, j], y[i, j], W[i, j]
        D += weight*(p*(1-v)*(2*v-1)**2/4+(1-p)*v)
        if 9 <= 20*v <= 11:
            H += weight*p
            for k in U-{i, j}:
                a = y[tuple(sorted((i, k)))]
                b = y[tuple(sorted((j, k)))]
                if 32*n*max(a, b) <= 3:
                    J += weight*p
    return H/2+21000*n*D+10*J


def terminal_check(U, w, W, pi, y, n, stats):
    groups = alg.terminal_partition(U, w, W, pi, y, n, stats)
    assert all(groups) and sorted(i for s in groups for i in s) == sorted(U)
    actual = Q(0)
    for i, j in combinations(sorted(U), 2):
        together = any(i in part and j in part for part in groups)
        actual += W[i, j]*(1-pi[i, j] if together else pi[i, j])
    assert actual <= terminal_value(U, W, pi, y, n)


def recurrences():
    """Use the literal recursion over all labels at each draw on all survivor sets."""
    n = 5
    w = dict(enumerate(map(Q, ("2", "3/2", "4", "1", "9/4"))))
    V, W = frozenset(w), r.pair_weights(w)
    pi = {e: Q((5*i+2) % 11, 11) for i, e in enumerate(W)}
    checks = draws = 0
    for mass in (Q(1, 100), Q(3, 160), Q(1, 50)):
        z = {frozenset([0, 1, 2]): mass, frozenset([0, 1]): Q(1, 2)-mass,
             frozenset([0, 3]): Q(1, 2), frozenset([1, 4]): Q(1, 2),
             frozenset([2]): 1-mass, frozenset([3, 4]): Q(1, 2)}
        Z = sum(z.values())
        y = r.overlaps(V, z)
        hit = {e: W[e]*(pi[e]*2*(1-v)+(1-pi[e])*v)/(2-v) for e, v in y.items()}
        terms = alg.terminal_terms(V, W, pi, y, n)
        bases = alg.survival_bases(terms, y, z)
        # At equality the third row has positive intersection with both first
        # rows. Omitting the triple intersection in inclusion-exclusion fails.
        assert ((0, 1, 2) in terms) == (mass <= Q(3, 160))
        for a, value in bases.items():
            assert value == sum((m for s, m in z.items() if s.isdisjoint(a)), Q(0))/Z
        values = {U: terminal_value(U, W, pi, y, n) for U in subsets(V)}
        for q in range(6):
            charges = alg.charges(terms, bases, hit, q)
            following = {}
            for U, value in values.items():
                current = {a: c for a, c in charges.items() if U.issuperset(a)}
                assert value == sum(current.values())
                checks += 1
                expectation = Q(0)
                for label, m in z.items():
                    s = U & label
                    resolved = sum(W[i, j]*(1-pi[i, j] if i in s and j in s else pi[i, j])
                                   for i, j in combinations(sorted(U), 2) if i in s or j in s)
                    literal = resolved+values[U-s]
                    assert alg.draw_value(s, W, pi, current) == literal
                    expectation += m*literal/Z
                    draws += 1
                following[U] = expectation
            values = following
    assert (checks, draws) == (576, 3456)
    print("conditional charges", checks, "individual draw checks", draws)


def half_covers(n):
    partial = {()}
    for i in range(n):
        fresh = set()
        for row in partial:
            for a, b in combinations(range(len(row)+2), 2):
                columns = list(row)+[0, 0]
                columns[a] |= 1 << i
                columns[b] |= 1 << i
                fresh.add(tuple(sorted(v for v in columns if v)))
        partial = fresh
    for masks in sorted(partial):
        z = Counter()
        for mask in masks:
            z[frozenset(i for i in range(n) if mask >> i & 1)] += Q(1, 2)
        yield z


def exact_face():
    n, stats, checks = 4, Counter(), 0
    V = frozenset(range(n))
    for z in half_covers(n):
        y = r.overlaps(V, z)
        pi = {e: Q(v > 0) for e, v in y.items()}
        for weights in (["1"]*4, ["1/3", "2", "13/5", "9"]):
            w = dict(enumerate(map(Q, weights)))
            W = r.pair_weights(w)
            for U in subsets(V)[1:]:
                terminal_check(U, w, W, pi, y, n, stats)
                checks += 1
    assert checks == 139*2*15
    assert stats["orientation_flips"] and stats["retained_blocks"]
    print("half-grid terminal checks", checks, dict(stats))


def block_thresholds():
    # Unit-length row intervals give exact overlaps. Keep n fixed even
    # when only a few of the original vertices reach the second phase.
    n, stats = 9, Counter()
    tau = Q(1, 32*n)
    x = [Q(0), tau/2, tau, Q(9, 20), Q(1, 2), Q(11, 20), 1-tau, Q(1), 1+tau/2]
    V = frozenset(range(n))
    w = {i: Q(3*i+1, 7) for i in V}
    W = r.pair_weights(w)
    y = {(i, j): max(Q(0), 1-abs(x[i]-x[j])) for i, j in W}
    pi = {e: Q(6, 7) if y[e] >= Q(9, 20) else Q(1, 7) for e in W}
    checks = 0
    for U in subsets(V)[1:]:
        terminal_check(U, w, W, pi, y, n, stats)
        checks += 1
    for a, b, same in [(0, 1, True), (0, 2, False), (0, 3, False), (0, 5, False), (0, 6, False)]:
        groups, _, R, neighbors = alg.block_graphs(frozenset((a, b)), w, y, n)
        assert (len(groups) == 1) == same
        if not same:
            assert (1 in R[0]) == (y[a, b] <= tau)
            assert (1 in neighbors[0]) == (Q(9, 20) <= y[a, b] <= Q(11, 20))
    print("fixed-core threshold checks", checks, dict(stats))


def winners():
    examples = [
        ([5, 1, 7, 6, 5, 4, 2, 4],
         [(0, 2, 4), (3,), (2, 5, 6, 7), (0, 1, 5), (1, 3, 4, 6, 7)], 1, 7, 135),
        ([4, 7, 6, 7, 6, 5, 2, 1, 2],
         [(0, 1, 2, 6), (0, 3, 4, 5, 7, 8), (3, 5), (1, 2, 4, 6, 7, 8)], 0, 0, 156),
    ]
    for weights, labels, q, triples, expected_cost in examples:
        n = len(weights)
        positive = {e for label in labels for e in combinations(label, 2)}
        cover = [(s, Q(1, 2)) for s in labels]
        result = r.round_cover(n, weights, cover, positive=positive)
        stats = result["stats"]
        assert stats["selected_survivors"] == 1 and stats["survivor_draws"] == q
        assert stats["triple_terms"] == triples
        F, cost = Q(result["F"]), Q(result["cost"])
        assert cost == expected_cost
        delta = max(Q(1, 10**7*comb(n, 2)**3), Q(1, 10**10*(isqrt(n**3-1)+1)))
        assert cost <= (Q(4, 3)-delta/2)*F
        print("survivor winner", n, "vertices", q, "draws", triples, "triples", "cost", cost)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without optimization flags")
    recurrences()
    exact_face()
    block_thresholds()
    winners()
