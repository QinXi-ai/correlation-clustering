"""Exact tests for binary-weight rounding. Run python -I -S a2_weighted_test.py."""

import sys
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb
from random import Random

if __name__ == "__main__":
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parent))

import a2_weighted_round as r


def verify(weights, pi, cover, stats, signed=False):
    """Reprice the output and the input directly in the original units."""
    n = len(weights)
    if signed:
        assert all(p in (0, 1) for p in pi.values())
        graph = {"positive": [e for e, p in pi.items() if p]}
    else:
        graph = {"probabilities": [(j, i, r.pure.rational_text(p))
                                   for (i, j), p in pi.items() if p]}
    result = r.round_cover(n, [r.pure.rational_text(w) for w in weights], cover, **graph)
    stats.update(result["stats"])
    parts = result["partition"]
    assert all(parts) and sorted(i for s in parts for i in s) == list(range(n))
    F = D = rho = cost = lower = Q(0)
    for i, j in combinations(range(n), 2):
        p = pi.get((i, j), Q(0))
        W = weights[i]*weights[j]
        y = sum((m for s, m in cover if i in s and j in s), Q(0))
        F += W*(p+(1-2*p)*y)
        D += W*(p*(1-y)*(2*y-1)**2/4+(1-p)*y)
        rho += W*(p*min(abs(y-Q(1, 2)), 1-y)+(1-p)*y)
        cost += W*(1-p if any(i in s and j in s for s in parts) else p)
        lower += W*min(p, 1-p)
    assert (cost, F, D, rho) == tuple(r.pure.parse_mass(result[k]) for k in ("cost", "F", "D", "rho"))
    if n >= 2:
        assert cost <= (Q(4, 3)-Q(1, 2*10**7*comb(n, 2)**3))*F
    bad = any(sum(2*pi.get(e, 0) >= 1 for e in combinations(t, 2)) == 2
              for t in combinations(range(n), 3))
    if bad:
        mu = min(a*b for a, b in combinations(weights, 2))
        assert cost <= 4*F/3-mu/500000
    else:
        assert cost == lower <= F
    return result


def census():
    stats = Counter()
    count = 0
    for n, expected in enumerate((1, 1, 3, 16)):
        covers = set()
        for rows in product(tuple(combinations(range(2*n), 2)), repeat=n):
            labels = [tuple(i for i, row in enumerate(rows) if j in row) for j in range(2*n)]
            covers.add(tuple(sorted(s for s in labels if s)))
        assert len(covers) == expected
        pairs = list(combinations(range(n), 2))
        for values in product(map(Q, ("0", "1/3", "1/2", "2/3", "1")), repeat=len(pairs)):
            pi = dict(zip(pairs, values))
            signed = all(v in (0, 1) for v in values)
            for columns in sorted(covers):
                z = [(s, Q(1, 2)) for s in columns]
                for w in ([Q(2, 3), Q(7, 5), Q(11, 3)], [Q(2)**-120, Q(1), Q(2)**180]):
                    verify(w[:n], pi, z, stats, signed)
                    count += 1
    assert count == 4034
    print("exhaustive weighted rounds", count, dict(stats))


def extreme_weights():
    stats = Counter()
    for exponent in (120, 512, 8192):
        M = Q(2)**exponent
        # Two giant parts, a medium anchor pair in the core, an inconsistent
        # path in the core and two omitted vertices with different placements.
        w = [M, M, M/2, Q(32), Q(16), Q(1), Q(2), Q(1), 1/M, 1/M**2]
        pi = {(0, 1): 1-1/M**2, (0, 2): 1/M**2, (3, 4): Q(1),
              (5, 6): Q(2, 3), (6, 7): Q(3, 4), (5, 7): Q(1, 10),
              (0, 8): Q(4, 5), (1, 8): Q(1), (2, 8): Q(1), (3, 9): Q(1), (4, 9): Q(1)}
        z = [((0, 1, 8), Q(1, 3)), ((0, 1), Q(2, 3)), ((2, 8), Q(2, 3)),
             ((2,), Q(1, 3)), ((3, 4, 9), Q(1))]
        z += [(s, Q(1, 2)) for s in [(5, 6), (6, 7), (5,), (7,)]]
        result = verify(w, pi, z, stats)
        assert [0, 1, 8] in result["partition"] and [3, 4, 9] in result["partition"]
        expected = {"low_vertices": 2, "anchors": 5, "giant_vertices": 3,
                    "giant_parts": 2, "core_vertices": 5}
        assert all(result["stats"][k] == v for k, v in expected.items())
        if exponent == 120:
            for factor in (Q(2)**-500, Q(2)**500):
                scaled = verify([a*factor for a in w], pi, z, stats)
                assert scaled["partition"] == result["partition"]
                assert scaled["stats"] == result["stats"]

        # F equals the minimum pair weight. There is one omitted vertex
        # and the two anchors must stay in different parts.
        z = [(s, Q(1, 2)) for s in [(0, 1), (0, 2), (1,), (2,)]]
        result = verify([1/M, M, M], {(0, 1): Q(1), (0, 2): Q(1)}, z, stats, True)
        assert result["F"] == result["cost"] == "1"
        assert result["stats"]["low_vertices"] == 1 and result["stats"]["core_vertices"] == 0
    print("extreme and rescaled rounds", 8, dict(stats))


def near_boundary():
    stats = Counter()
    w = [Q(3, 2), Q(2), Q(7, 3), Q(5, 2), Q(1), Q(1)]
    pi = {e: Q(1) for e in [(0, 2), (0, 3), (1, 2), (1, 3)]}
    z = [(e, Q(1, 2)) for e in pi]+[((4,), Q(1)), ((5,), Q(1))]
    for d in (999, 1000, 1001):
        pi[4, 5] = Q(4, d)
        result = verify(w, pi, z, stats)
        assert Q(result["D"]) == Q(1, d)
        assert ("split" in result["stats"]) == (d >= 1000)
    # A weighted split whose cover clique has a vertex of exterior degree
    # two and easy twins. Compare the deterministic gain to its exact mean.
    w = dict(enumerate(map(Q, ("1", "3/2", "5/4", "4", "5"))))
    W, V = r.pair_weights(w), frozenset(w)
    hard = {(0, 2), (1, 2), (0, 3), (1, 3), (0, 4), (1, 4), (2, 4)}
    sign = {e: Q(e in hard or e == (0, 1)) for e in W}
    parts = r.split_round(V, w, W, sign, hard, frozenset((0, 1, 2)))
    gain = sum(W[e] for e in hard)-r.cost(W, sign, parts)
    assert gain >= (w[0]+w[1])*(w[2]+w[3]+w[4])/2+w[2]*w[4]
    print("boundary rounds", 3, "weighted split gain", gain, dict(stats))


def candidate_checks():
    # Repeated columns, a pair of easy twins and uncertain signs. Here the
    # stopping potential improves on all three relative-saving candidates.
    labels = [(0, 4, 5), (1,), (1,), (6,), (0, 2, 4), (2, 3, 5, 6), (3,)]
    positive = {e for s in labels for e in combinations(s, 2)}
    noise = Q(1, 10**7)
    pi = {e: 1-noise if e in positive else noise for e in combinations(range(7), 2)}
    result = verify(list(map(Q, [7, 8, 7, 7, 7, 8, 4])), pi,
                    [(s, Q(1, 2)) for s in labels], Counter())
    assert result["stats"]["selected_potential"] == 1

    # On these star covers the capped candidate reaches the exact line-graph
    # optimum by merging the final survivors.
    stats, costs = Counter(), []
    for m in range(4, 8):
        edges = list(combinations(range(m), 2))
        n = len(edges)
        pi = {(i, j): Q(1) for i, j in combinations(range(n), 2) if set(edges[i]) & set(edges[j])}
        cover = [([i for i, e in enumerate(edges) if x in e], Q(1, 2)) for x in range(m)]
        result = verify([Q(1)]*n, pi, cover, stats, True)
        costs.append(Q(result["cost"]))
        assert costs[-1] == 2*comb(m, 3)-5
    assert stats["selected_capped"] == stats["merge_all"] == 4
    print("potential winner", 1, "capped line graph costs", [int(c) for c in costs])


def random_rounds():
    rng, stats = Random(99135), Counter()
    for _ in range(120):
        n = rng.randint(4, 7)
        weights = [Q(rng.randint(1, 20), rng.randint(1, 10)) for _ in range(n)]
        pi = {e: Q(rng.randint(0, 11), 11) for e in combinations(range(n), 2)}
        z = Counter()
        d = rng.randint(2, 5)
        labels = range(rng.randint(d, 3*d))
        rows = [set(rng.sample(labels, d)) for _ in range(n)]
        for label in labels:
            s = frozenset(i for i in range(n) if label in rows[i])
            if s:
                z[s] += Q(1, d)
        verify(weights, pi, list(z.items()), stats)
    for k in ("selected_budget", "selected_prefix", "selected_capped",
              "merge_all", "whole_columns", "fractional_flips", "pure_flips"):
        assert stats[k] > 0
    print("random weighted rounds", 120, dict(stats))


def transfer_checks():
    """Compare the search with all ordered atom transfers using weighted gradients."""
    rng, stats, d = Random(483), Counter(), 8192
    for _ in range(100):
        V = frozenset(range(rng.randint(3, 6)))
        w = {i: Q(rng.randint(3, 15), 3) for i in V}
        W = r.pair_weights(w)
        rows = [rng.sample(range(8), 4) for i in V]
        z = Counter()
        for label in range(8):
            s = frozenset(i for i in V if label in rows[i])
            if s:
                z[s] += Q(1, 4)
        y = r.overlaps(V, z)
        pi = {e: Q(rng.randint(0, 7), 7) for e in W}
        G = {}
        for e, v in y.items():
            plus, minus = r.pure.budget(True, v), r.pure.budget(False, v)
            if abs(plus-minus) > 1:
                pi[e] = Q(plus < minus)
            G[e] = pi[e]*r.pure.at(r.pure.PGD, v)+(1-pi[e])*r.pure.at(r.pure.NGD, v)
        allowed = any(sum(w[i]*G[r.edge(i, j)]*((i in a)-(i in b)) for i in V-{j}) < -r.G1/2
                      for a in z for b in z for j in a-b)
        before = r.total_budget(W, pi, y)
        moved = r.move(V, w, W, pi, z, y, d, stats)
        assert moved == allowed
        if moved:
            assert all(sum(z[s] for s in z if i in s) == 1 for i in V)
            assert all((d*m).denominator == 1 and m > 0 for m in z.values())
            assert before-r.total_budget(W, pi, r.overlaps(V, z)) >= r.G1/(4*d)
        else:
            part = r.trial(V, W, pi, z, y)
            assert part and r.immediate(W, pi, V, part) <= sum(
                W[e]*r.budget(pi[e], y[e]) for e in W if part.intersection(e))
            stats["stable"] += 1
    assert stats["moves"] and stats["stable"]
    print("transfer checks", 100, dict(stats))


def validation():
    for bad in ({"weights": [1]}, {"weights": [0, 1]}, {"weights": [-1, 1]},
                {"weights": [1.2, 1]}, {"probabilities": [(0, 1, "4/3")]},
                {"positive": [(0, 1)], "probabilities": []}, {"positive": [(1, 0), (0, 1)]},
                {"cover": [([0, 1], "1/2")]}):
        try:
            r.round_cover(**({"n": 2, "weights": [1, 1], "cover": [([0, 1], 1)]} | bad))
        except ValueError:
            continue
        raise AssertionError("invalid input accepted")
    print("invalid inputs rejected", 8)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without optimization flags")
    validation()
    extreme_weights()
    near_boundary()
    candidate_checks()
    random_rounds()
    transfer_checks()
    census()
