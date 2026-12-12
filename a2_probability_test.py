"""Exact regression tests. Run python -I -S a2_probability_test.py."""

import sys
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import prod
from random import Random

if __name__ == "__main__":
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parent))

import a2_probability_round as r


def verify(n, pi, cover, stats):
    data = [(j, i, str(p)) for (i, j), p in pi.items() if p]
    result = r.round_cover(n, data, cover)
    stats.update(result["stats"])
    parts = result["partition"]
    assert all(parts) and sorted(i for s in parts for i in s) == list(range(n))
    F = cost = rho = lower = D = Q(0)
    for (i, j), p in pi.items():
        y = sum((m for s, m in cover if i in s and j in s), Q(0))
        F += p + (1-2*p)*y
        rho += p*min(1-y, abs(y-Q(1, 2))) + (1-p)*y
        D += p*(1-y)*(2*y-1)**2/4+(1-p)*y
        cost += 1-p if any(i in s and j in s for s in parts) else p
        lower += min(p, 1-p)
    assert (cost, F, rho, D) == tuple(Q(result[k]) for k in ("cost", "F", "rho", "D"))
    cluster = all(sum(2*pi[e] >= 1 for e in combinations(t, 2)) != 2
                  for t in combinations(range(n), 3))
    assert (cost == lower <= F if cluster else cost <= 4*F/3-Q(1, 500000))
    assert ("prefix_draws" in result["stats"]) == (not cluster and D > Q(1, 1000))
    return result


def census():
    """Every cover on the half grid up to three vertices, with five edge probabilities."""
    stats, count = Counter(), 0
    for n, expected in enumerate((1, 1, 3, 16)):
        covers = set()
        for rows in product(tuple(combinations(range(2*n), 2)), repeat=n):
            columns = [tuple(i for i, row in enumerate(rows) if j in row) for j in range(2*n)]
            covers.add(tuple(sorted(s for s in columns if s)))
        assert len(covers) == expected
        pairs = list(combinations(range(n), 2))
        for values in product(map(Q, ("0", "1/3", "1/2", "2/3", "1")), repeat=len(pairs)):
            for columns in sorted(covers):
                verify(n, dict(zip(pairs, values)), [(s, Q(1, 2)) for s in columns], stats)
                count += 1
    assert count == 2017
    print("exhaustive rounds", count, dict(stats))


def mixed_slots():
    """Compare independent edge slots, including repeated indices, to the pivot law."""
    V = frozenset(range(4))
    rows = (range(8), (0, 1, 8, 9, 10, 11, 12, 13),
            (0, 1, 2, 3, 8, 9, 14, 15), (0, 1, 2, 3, 4, 8, 12, 16))
    z = Counter()
    for h in range(17):
        z[frozenset(i for i in V if h in rows[i])] += Q(1, 8)
    pi = dict(zip(r.pairs(V), map(Q, ("1/3", "1/2", "4/5", "2/3", "1/7", "3/4"))))
    y = r.overlaps(V, z)
    for i in V:
        pi[i, i] = y[i, i] = Q(1)

    def arm(sign, v):
        if sign:
            u = r.pure.arm(True, v, False)
            return u, v+u*((2*v > 1)-v), 1-u
        hit, miss = (r.pure.arm(False, v, h) for h in (True, False))
        return Q(0), v*hit+(1-v)*miss, hit-miss

    count = strict = 0
    for i in V:
        law = Counter()
        for mass, probs in r.selections(i, V, pi, z, y):
            assert probs[i] == 1
            for bits in product((0, 1), repeat=len(V)):
                s = frozenset(j for j in V if bits[j])
                law[s] += mass*prod(probs[j] if j in s else 1-probs[j] for j in V)
        assert sum(law.values()) == 1
        for j, k in product(V, repeat=2):
            edges = r.edge(i, j), r.edge(i, k), r.edge(j, k)
            a, b, c = (y[e] for e in edges)
            t = sum(m for s, m in z.items() if {i, j, k} <= s)
            score = Q(0)
            for sa, sb, sc in product((0, 1), repeat=3):
                mass = prod(pi[e] if s else 1-pi[e] for e, s in zip(edges, (sa, sb, sc)))
                if not mass:
                    continue
                ra, ma, da = arm(sa, a)
                rb, mb, db = arm(sb, b)
                K = t-a*b
                E = min(ra, rb)-ra*rb
                A = ((2*a > 1)-a)*((2*b > 1)-b)
                J = ma*mb+da*db*K+E*(K+A)
                assert 0 <= J <= min(ma, mb)
                B = r.pure.budget(sc, c)
                score += mass*((B-sc)*(ma+mb)+(3*sc-1-B)*J)
            if j == k:
                assert score <= 0
                strict += score < 0
            else:
                p = pi[edges[2]]
                B = p*r.pure.budget(True, c)+(1-p)*r.pure.budget(False, c)
                actual = sum(m*(B-(1-p if j in s and k in s else p))
                             for s, m in law.items() if j in s or k in s)
                assert score == actual
            count += 1
    assert (count, strict) == (64, 12)
    print("ordered triples", count, "strict artificial diagonals", strict)


def special_cases():
    stats = Counter()
    for bad in ([(1, 0, 0), (0, 1, 1)], [(0, 0, 1)], [(0, 2, 0)],
                [(0, 1, "4/3")], [(0, 1, "-1/3")], [(0, 1, 0.5)]):
        try:
            r.round_cover(2, bad, [([0, 1], 1)])
        except ValueError:
            continue
        raise AssertionError("invalid pair or probability accepted")

    # A perturbed four-cycle and an isolated vertex. Both input and output
    # exercise integer text beyond the default 4,300-decimal-digit limit.
    p = "9"*4401 + "/1" + "0"*4401
    data = [(0, 2, p), (0, 3, 1), (1, 2, 1), (1, 3, 1)]
    result = r.round_cover(5, data, [([i, j], "1/2") for i, j, _ in data]+[([4], 1)])
    assert result["stats"]["phi_draws"] == result["stats"]["split"] == 1
    assert abs(r.pure.parse_mass(result["cost"])-2) == Q(1, 10**4401)
    assert r.pure.parse_mass(result["rho"]) == Q(1, 2*10**4401)
    assert result["D"] == result["rho"]
    stats.update(result["stats"])

    for d in (499, 500, 501):
        pi = {(0, 1): 1-Q(1, d), (1, 2): Q(1), (0, 2): Q(0)}
        result = verify(3, pi, [(s, Q(1, 2)) for s in [(0, 1), (1, 2), (0,), (2,)]], stats)
        assert Q(result["D"]) == Q(1, 2*d)
        assert ("split" in result["stats"]) == (d >= 500)
    for v in (Q(3, 5), Q(3, 4)):
        pi = {e: Q(2, 5) if e == (0, 1) else Q(999, 1000) for e in r.pairs(range(5))}
        result = verify(5, pi, [(range(5), v)]+[([i], 1-v) for i in range(5)], stats)
        assert result["stats"]["trials"] == 1
        assert result["stats"].get("fractional_flips", 0) == (0 if v == Q(3, 5) else 10)
    V = frozenset(range(2))
    z = {frozenset(s): Q(1, 2) for s in [(0,), (1,), (0, 1)]}
    assert r.move(V, {(0, 1): Q(97, 100)}, z, r.overlaps(V, z), 1024, stats)
    assert z == {V: Q(1)}
    print("boundary and transfer cases", dict(stats))

    rng, stats = Random(22078), Counter()
    tiny = Q(1, 10**40+7)
    for _ in range(80):
        n, d = rng.randint(4, 7), rng.randint(2, 7)
        V, z = frozenset(range(n)), Counter()
        rows = [rng.sample(range(2*d), d) for i in V]
        for h in range(2*d):
            s = frozenset(i for i in V if h in rows[i])
            if s:
                z[s] += Q(1, d)
        pi = {e: rng.choice([Q(0), tiny, Q(1, 3), Q(1, 2), 1-tiny, Q(1)]) for e in r.pairs(V)}
        eps = Q(1, 10**9)
        bound = r.total_budget(pi, r.overlaps(V, z))+eps
        parts = r.residual(n, V, pi, z, eps, stats)
        assert all(parts) and sorted(j for s in parts for j in s) == list(range(n))
        assert r.errors(pi, parts) <= bound
    print("direct residual rounds", 80, dict(stats))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without optimization flags")
    mixed_slots()
    special_cases()
    census()
