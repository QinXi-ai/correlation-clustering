"""Exact replay of the deterministic rounding routine. No external packages."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
from math import comb
from random import Random
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))

import a2_gapexp_constructive as rounding


def half_covers(n):
    # Process one row at a time. It uses two old labels, one old and one
    # fresh, or two fresh ones. Canonical multiset keys remove permutations.
    partial = {()}
    for i in range(n):
        new = set()
        for labels in partial:
            m = len(labels)
            for a, b in combinations(range(m+2), 2):
                if b > m and a != m:
                    continue
                updated = list(labels)+[0, 0]
                updated[a] |= 1 << i
                updated[b] |= 1 << i
                new.add(tuple(sorted(x for x in updated if x)))
        partial = new
    for labels in sorted(partial):
        yield [(frozenset(i for i in range(n) if mask >> i & 1), Q(1, 2))
               for mask in labels]


def verify(n, positive, columns, stats):
    result = rounding.round_cover(n, positive, columns)
    stats.update(result["stats"])
    groups = result["partition"]
    assert all(groups) and sorted(i for s in groups for i in s) == list(range(n))
    cost = 0
    F = D = rho = Q(0)
    for i, j in combinations(range(n), 2):
        together = any(i in group and j in group for group in groups)
        sign = (i, j) in positive
        cost += sign != together
        y = sum((mass for s, mass in columns if i in s and j in s), Q(0))
        F += 1-y if sign else y
        D += (1-y)*(2*y-1)**2/4 if sign else y
        rho += min(abs(y-Q(1, 2)), 1-y) if sign else y
    assert cost == result["cost"] and F == rounding.parse_mass(result["F"])
    assert D == rounding.parse_mass(result["D"]) and rho == rounding.parse_mass(result["rho"])
    inconsistent = any(sum(p in positive for p in combinations(t, 2)) == 2
                       for t in combinations(range(n), 3))
    if inconsistent:
        assert cost <= 4*F/3-Q(1, 500000)
        if D <= Q(1, 1000):
            assert cost < 4*F/3-Q(1, 100)
        assert ("prefix_draws" in result["stats"]) == (D > Q(1, 1000))
    else:
        assert cost == 0
    return result


def check_search(n, positive, columns, stats):
    """Compare the compressed move search with every permissible transfer."""
    vertices = frozenset(range(n))
    z = defaultdict(Q)
    for s, mass in columns:
        z[s] += mass
    y = rounding.overlaps(vertices, z)
    positive = set(positive)
    for p, v in y.items():
        sign = p in positive
        if rounding.budget(sign, v) > 1+rounding.budget(not sign, v):
            positive.symmetric_difference_update({p})
    gradients = {p: rounding.at(rounding.PGD if p in positive else rounding.NGD, v)
                 for p, v in y.items()}
    allowed = {}
    for a in z:
        for b in z:
            for j in a-b:
                H = sum(gradients[tuple(sorted((i, j)))]*((i in a)-(i in b))
                        for i in vertices if i != j)
                if H < -rounding.G1/2:
                    allowed[j, a, b] = min(z[a], z[b])
    action = rounding.pick_move(vertices, positive, z, y)
    if allowed:
        assert allowed[action] == max(allowed.values())
        before = rounding.total_budget(y, positive)
        D = 2048
        assert D >= 2*rounding.C*n/rounding.G1
        assert rounding.move(vertices, positive, z, y, D, stats)
        assert all((D*m).denominator == 1 and m > 0 for m in z.values())
        assert all(sum(z[s] for s in z if i in s) == 1 for i in vertices)
        after = rounding.total_budget(rounding.overlaps(vertices, z), positive)
        assert before-after >= rounding.G1/(4*D)
    else:
        assert action is None
        if n:
            s = rounding.trial(vertices, positive, z, y)
            assert s
            removed = sum(rounding.budget(p in positive, v) for p, v in y.items()
                          if set(p) & s)
            assert rounding.extract_cost(vertices, s, positive) <= removed
            stats["stable_extractions"] += 1


def census():
    stats, moves = Counter(), Counter()
    total = 0
    for n, expected in enumerate((1, 1, 3, 16, 139)):
        covers = list(half_covers(n))
        assert len(covers) == expected
        pairs = list(combinations(range(n), 2))
        for mask in range(1 << len(pairs)):
            positive = {p for k, p in enumerate(pairs) if mask >> k & 1}
            for columns in covers:
                verify(n, positive, columns, stats)
                check_search(n, positive, columns, moves)
                total += 1
        print("n", n, "covers", len(covers), "signings", 1 << len(pairs))
    assert total == 9032
    assert moves["moves"]+moves["stable_extractions"] == total-1
    print("complete rounds", total, dict(stats))
    print("move checks", dict(moves))


def perturbed():
    # Vary the four hard overlaps. Then use an isolated negative pair
    # with known overlap to test the exact D=1/1000 boundary.
    stats = Counter()
    positive = {(0, 2), (0, 3), (1, 2), (1, 3)}
    for noise in (Q(0), Q(1, 10**80+7), Q(1, 201), Q(1, 25), Q(1, 20)):
        z = [(p, (1-noise)/2) for p in sorted(positive)]
        z += [((i,), noise) for i in range(4)]+[((4,), Q(1))]
        result = verify(5, positive, z, stats)
        assert Q(result["rho"]) == 2*noise
        assert Q(result["D"]) == (1+noise)*noise**2/2
        if noise <= Q(1, 25):
            assert result["stats"]["phi_draws"] == result["stats"]["split"] == 1
    for d in (999, 1000, 1001):
        z = [(p, Q(1, 2)) for p in sorted(positive)]
        z += [((4, 5), Q(1, d)), ((4,), 1-Q(1, d)), ((5,), 1-Q(1, d))]
        result = verify(6, positive, z, stats)
        assert Q(result["D"]) == Q(1, d)
        assert ("split" in result["stats"]) == (d >= 1000)

    rng = Random(82097)
    residual_stats = Counter()
    for t in range(160):
        n = rng.randint(5, 8)
        vertices = frozenset(range(n))
        positive = {p for p in combinations(range(n), 2) if rng.random() < .55}
        mix = (Q(1, 3), Q(1, 101), Q(1, 10**36+7), Q(7, 1000))[t % 4]
        z = defaultdict(Q)
        for weight in [mix, 1-mix]:
            d = rng.randint(2, 6)
            labels = range(rng.randint(d, 3*d))
            rows = [set(rng.sample(labels, d)) for _ in range(n)]
            for label in labels:
                s = frozenset(i for i in vertices if label in rows[i])
                if s:
                    z[s] += weight/d
        verify(n, positive, list(z.items()), stats)
        eps = Q(1, 10**9)
        parts = rounding.residual(n, vertices, positive, z, eps, residual_stats)
        assert sorted(i for s in parts for i in s) == list(range(n))
        assert rounding.errors(parts, positive) <= (
            rounding.total_budget(rounding.overlaps(vertices, z), positive)+eps)
    print("perturbed rounds", 168, dict(stats))
    print("direct residual rounds", 160, dict(residual_stats))


def check_splits():
    """Independent expected gain on split graphs with and without easy twins."""
    options = [set(s) for d in range(3) for s in combinations(range(3), d)]
    checks = 0
    for n in range(1, 5):
        for neighbors in combinations_with_replacement(options, n):
            if any(len(a) == 2 and not a & b for a in neighbors for b in neighbors):
                continue
            for weights, outside in [([1]*n, [1]*3), ([2, 1, 3, 2][:n], [3, 2, 4])]:
                groups = []
                count = 0
                for w in weights+outside:
                    groups.append(frozenset(range(count, count+w)))
                    count += w
                cover = frozenset(range(sum(weights)))
                easy = {e for g in groups for e in combinations(sorted(g), 2)}
                positive = easy | set(combinations(sorted(cover), 2))
                for i, choices in enumerate(neighbors):
                    for j in choices:
                        positive.update((x, y) for x in groups[i] for y in groups[n+j])
                hard = positive-easy
                parts = rounding.split_round(frozenset(range(count)), positive, hard, cover)
                assert sorted(x for s in parts for x in s) == list(range(count))
                A = sum(x*y for x, y in combinations(weights, 2))
                expected = sum(Q(weights[i]*sum(outside[j] for j in s), len(s))
                               for i, s in enumerate(neighbors) if s)
                for i, j in combinations(range(n), 2):
                    a, b = neighbors[i], neighbors[j]
                    if a and b:
                        expected += Q(weights[i]*weights[j]*len(a & b), len(a)*len(b))
                gain = len(hard)-rounding.errors(parts, positive)
                assert gain >= max(A, expected) >= Q(2*len(hard), 5)
                checks += 1
    stats = Counter()
    for m in (4, 5, 6):
        edges = tuple(combinations(range(m), 2))
        positive = {(i, j) for i, j in combinations(range(len(edges)), 2)
                    if set(edges[i]) & set(edges[j])}
        z = [([i for i, e in enumerate(edges) if x in e], Q(1, 2)) for x in range(m)]
        result = verify(len(edges), positive, z, stats)
        assert result["cost"] == 2*comb(m, 3)-2
        assert result["stats"]["phi_draws"] == m-3
    print("split checks", checks, "line graph rounds", 3, dict(stats))

    # The two policies can give different answers even at D=0.
    labels = [(2,), (1, 2, 4), (0, 6), (3, 5), (0, 4, 5), (1, 3, 6)]
    positive = {e for s in labels for e in combinations(s, 2)}
    z = {frozenset(s): Q(1, 2) for s in labels}
    V = frozenset(range(7))
    phi = rounding.potential_round(V, positive, z, rounding.overlaps(V, z), Counter())
    result = verify(7, positive, list(z.items()), Counter())
    assert result["stats"]["selected_budget"] == 1 and result["cost"] == 5
    assert rounding.errors(phi, positive) > result["cost"]
    print("near budget comparison", rounding.errors(phi, positive), result["cost"])


def check_row_averages():
    """Compare each variation with its literal average of atom transfers."""
    eta = Q(1, 10**40+1)
    a, b, d = frozenset((0, 1)), frozenset((2, 3, 4)), frozenset((5,))
    sign = {p for p in combinations(range(6), 2) if not (set(p) & b and set(p) & d)}
    near_one = {a | b: Q(1, 2), a | b | d: Q(1, 2)-eta,
                a | d: eta, b: eta, d: Q(1, 2)}
    near_zero = {frozenset((0, 1)): eta, frozenset((0,)): 1-eta,
                 frozenset((1,)): 1-eta}
    checks = 0
    for n, z, positive in ((6, near_one, sign), (2, near_zero, set())):
        vertices = frozenset(range(n))
        y = rounding.overlaps(vertices, z)
        assert rounding.pick_move(vertices, positive, z, y) is None
        for p, v in y.items():
            assert (rounding.budget(p in positive, v)
                    <= 1+rounding.budget(p not in positive, v))
        assert rounding.trial(vertices, positive, z, y)
        y.update({(i, i): Q(1) for i in vertices})
        for j in vertices:
            G = {i: rounding.at(rounding.PGD if (i == j or
                 rounding.edge(i, j) in positive) else rounding.NGD, y[rounding.edge(i, j)])
                 for i in vertices}
            for k in vertices-{j}:
                c = y[rounding.edge(j, k)]
                if c == 1:
                    continue
                for reset in (False, True):
                    right = [s for s in z if k in s and j not in s]
                    left = [s for s in z if j in s and (k in s) == reset]
                    factor = (1-c)*(c if reset else 1)
                    mass = sum(z[s] for s in left)*sum(z[s] for s in right)
                    assert mass == (c if reset else 1-c)*(1-c)
                    expected = sum(z[s]*z[r]*sum(G[i]*((i in s)-(i in r))
                                                  for i in vertices-{j})
                                   for s in left for r in right)/mass
                    raw = expected*factor
                    full = Q(0)
                    for i in vertices:
                        x, v = y[rounding.edge(i, j)], y[rounding.edge(i, k)]
                        t = sum(z[s] for s in z if {i, j, k} <= s)
                        full += G[i]*(t-c*v if reset else x-v)
                    assert raw >= -rounding.G1*factor/2
                    assert full == raw+rounding.G1*factor >= rounding.G1*factor/2
                    checks += 1
    assert checks == 48
    print("row identities with small denominators", checks)


def long_rationals():
    # The reduced output denominator may be longer than any input integer.
    for length in (2200, 4500):
        a, b = 10**length+1, 10**length+3
        z = [((0, 1), Q(a-1, 2*a)), ((1, 2), Q(1, 2)),
             ((0,), Q(a+1, 2*a)), ((1,), Q(1, 2*a)), ((2,), Q(1, 2)),
             ((3, 4), Q(b-1, 2*b)), ((3,), Q(b+1, 2*b)), ((4,), Q(b+1, 2*b))]
        positive = {(0, 1), (1, 2), (3, 4)}
        data = [(s, rounding.rational_text(q)) for s, q in z]
        result = rounding.round_cover(5, positive, data)
        assert result == verify(5, positive, z, Counter())
        assert len(result["F"].split('/')[1]) > 4300
        assert rounding.parse_mass(result["rho"]) == Q(1, 2*a)+Q(1, 2*b)
    print("long rational round trips", 2)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without optimization flags")
    census()
    perturbed()
    check_splits()
    check_row_averages()
    long_rationals()
