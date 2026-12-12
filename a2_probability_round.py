"""Deterministic rounding for rational cut costs p and join costs 1-p.

Run python -I -S a2_probability_round.py - with this example on stdin:
{"n":3,"probabilities":[[0,1,"2/3"],[1,2,"3/4"]],"cover":[[[0,1],"1/2"],[[1,2],"1/2"],[[0],"1/2"],[[2],"1/2"]]}

Omitted pairs have p=0. Ties at 1/2 are positive in the majority graph.
Cost, objective F, distance sum rho and sign-averaged defect D are exact strings.
"""

import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, pairwise
from math import ceil, comb

if __name__ == "__main__":
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parent))

import a2_gapexp_constructive as pure
from a2_gapexp_constructive import C, G1, HALF, edge, overlaps, pairs, restrict


def mix(p, plus, minus):
    return p*plus + (1-p)*minus


def loss(p, y):
    return mix(p, 1-y, y)


def budget(p, y):
    return mix(p, pure.budget(True, y), pure.budget(False, y))


def total_budget(pi, y):
    return sum((budget(pi[e], v) for e, v in y.items()), Q(0))


def errors(pi, parts):
    group = {j: k for k, part in enumerate(parts) for j in part}
    return sum((loss(pi[i, j], group[i] == group[j]) for i, j in pairs(group)), Q(0))


def prefix(vertices, pi, z, y, eps, stats):
    """Fix the draw count, then each draw, with the original distribution."""
    Z = sum(z.values())
    K = len(vertices) + (ceil(2*C*len(y)/eps)-1).bit_length()
    base = {e: 1-(2-v)/Z for e, v in y.items()}
    hit = {e: mix(pi[e], pure.kappa(True, v), pure.kappa(False, v)) for e, v in y.items()}
    tail = {e: budget(pi[e], v)-hit[e] for e, v in y.items()}

    def charge(e, q):
        return hit[e] + tail[e]*base[e]**q

    bound, q = min((sum(charge(e, t) for e in y), t) for t in range(K+1))
    stats["prefix_draws"] += q
    parts = []
    for t in reversed(range(q)):
        if not vertices:
            break
        future = {e: charge(e, t) for e in pairs(vertices)}

        def value(s):
            return sum(loss(pi[i, j], i in s and j in s) if i in s or j in s else v
                       for (i, j), v in future.items())

        part = min((s & vertices for s in z), key=value)
        if part:
            parts.append(part)
            vertices -= part
    rest = restrict(z, vertices)
    assert (errors(pi, parts+[vertices])-errors(pi, [vertices])
            + total_budget(pi, overlaps(vertices, rest)) <= bound)
    return parts, vertices, rest


def move(vertices, pi, z, y, D, stats):
    """Transfer grid atoms along an improving row direction."""
    G = {e: mix(pi[e], pure.at(pure.PGD, v), pure.at(pure.NGD, v)) for e, v in y.items()}
    for j in sorted(vertices):
        def score(s):
            return sum(G[edge(i, j)] for i in s if i != j)

        a = min((s for s in z if j in s), key=score)
        b = max((s for s in z if j not in s), key=score, default=None)
        if b is None or score(a)-score(b) >= -G1/2:
            continue
        changes = {edge(i, j): 1 if i in b else -1 for i in (a ^ b)-{j}}
        units = int(D*min(z[a], z[b]))
        while units:
            step = Q(units, D)
            delta = sum(budget(pi[e], y[e]+step*d)-budget(pi[e], y[e])
                        for e, d in changes.items())
            if delta <= -step*G1/4:
                break
            units //= 2
        else:
            raise ArithmeticError("one-atom budget drop failed")
        for old, new in ((a, a-{j}), (b, b | {j})):
            z[old] -= step
            if not z[old]:
                del z[old]
            if new:
                z[new] = z.get(new, Q(0))+step
        stats["moves"] += 1
        assert total_budget(pi, overlaps(vertices, z)) == total_budget(pi, y)+delta
        return True
    return False


def selections(i, vertices, pi, z, y):
    """Condition on the pivot column and shared threshold, integrating arm signs."""
    arms = {j: edge(i, j) for j in sorted(vertices-{i})}
    r = {j: pure.arm(True, y[e], False) for j, e in arms.items() if pi[e]}
    cuts = sorted({Q(0), Q(1), *r.values()})
    for s, mass in z.items():
        if i not in s:
            continue
        for left, right in pairwise(cuts):
            prob = {i: Q(1)}
            for j, e in arms.items():
                p, v, hit = pi[e], y[e], j in s
                plus = v > HALF if p and left < r[j] else hit
                minus = pure.arm(False, v, hit) if p < 1 else Q(0)
                prob[j] = mix(p, plus, minus)
            yield mass*(right-left), prob


def trial(vertices, pi, z, y):
    coefficients = {}
    for e, v in y.items():
        p, B = pi[e], budget(pi[e], v)
        coefficients[e] = B-p, 3*p-1-B

    def surplus(prob):
        return sum(d*(prob[i]+prob[j])+h*prob[i]*prob[j]
                   for (i, j), (d, h) in coefficients.items())

    best = max((prob for i in sorted(vertices) for _, prob in selections(i, vertices, pi, z, y)),
               key=surplus)
    for j in sorted(vertices):
        if 0 < best[j] < 1:
            best[j] = Q(0)
            zero = surplus(best)
            best[j] = Q(1)
            if surplus(best) < zero:
                best[j] = Q(0)
    return frozenset(j for j in vertices if best[j]) if surplus(best) >= 0 else None


def residual(n, vertices, original, z, eps, stats):
    if not vertices:
        return []
    pi = original.copy()
    bound = total_budget(pi, overlaps(vertices, z))+eps
    D = ceil(max(1, C*comb(n, 2)*len(z)/eps, 2*C*n/G1))
    z = pure.grid(vertices, z, D)
    assert total_budget(pi, overlaps(vertices, z)) <= bound
    parts = []
    while vertices:
        y = overlaps(vertices, z)
        for e, v in y.items():
            plus, minus = pure.budget(True, v), pure.budget(False, v)
            if pi[e] and plus > 1+minus:
                new = Q(0)
            elif pi[e] < 1 and minus > 1+plus:
                new = Q(1)
            else:
                continue
            stats["fractional_flips" if 0 < pi[e] < 1 else "pure_flips"] += 1
            pi[e] = new
        # A successful extraction is valid even before row stability.
        part = trial(vertices, pi, z, y)
        if part is None:
            if not move(vertices, pi, z, y, D, stats):
                raise ArithmeticError("no valid extraction or improving transfer")
            continue
        stats["trials"] += 1
        parts.append(part)
        vertices -= part
        z = restrict(z, vertices)
    assert errors(original, parts) <= bound
    return parts


def round_cover(n, probabilities, cover):
    if type(n) is not int or n < 0:
        raise ValueError("nonnegative integer n required")
    vertices = frozenset(range(n))
    pi = {}
    for i, j, value in probabilities:
        if type(i) is not int or type(j) is not int or i not in vertices or j not in vertices or i == j:
            raise ValueError("invalid probability pair")
        e, p = edge(i, j), pure.parse_mass(value)
        if e in pi or not 0 <= p <= 1:
            raise ValueError("duplicate pair or invalid probability")
        pi[e] = p
    z = defaultdict(Q)
    for column, value in cover:
        s, mass = frozenset(column), pure.parse_mass(value)
        if not s or not s <= vertices or any(type(i) is not int for i in s) or mass < 0:
            raise ValueError("invalid column or mass")
        if mass:
            z[s] += mass
    if any(sum(m for s, m in z.items() if i in s) != 1 for i in vertices):
        raise ValueError("each vertex must have unit total mass")
    y = overlaps(vertices, z)
    for e in y:
        pi.setdefault(e, Q(0))
    F = sum((loss(pi[e], v) for e, v in y.items()), Q(0))
    rho = sum((mix(pi[e], min(abs(v-HALF), 1-v), v) for e, v in y.items()), Q(0))
    D = sum((mix(pi[e], (1-v)*(v-HALF)**2, v) for e, v in y.items()), Q(0))
    majority = {e for e, p in pi.items() if p >= HALF}
    cluster = not any(sum(e in majority for e in pairs(t)) == 2
                      for t in combinations(range(n), 3))
    stats = Counter()
    if cluster or D <= pure.NEAR:
        result = pure.round_cover(n, majority, z.items())
        assert cluster or pure.parse_mass(result["D"]) <= D
        parts = result["partition"]
        stats.update(result["stats"])
    else:
        parts, rest, remaining = prefix(vertices, pi, z, y, pure.EPS, stats)
        parts += residual(n, rest, pi, remaining, pure.EPS, stats)
    assert all(parts) and sorted(i for s in parts for i in s) == list(range(n))
    cost = errors(pi, parts)
    if cluster:
        assert cost == sum(min(p, 1-p) for p in pi.values()) <= F
    else:
        assert cost <= 4*F/3-pure.SAVING
    return {"partition": [sorted(s) for s in parts], "cost": pure.rational_text(cost),
            "F": pure.rational_text(F), "rho": pure.rational_text(rho),
            "D": pure.rational_text(D), "stats": dict(stats)}


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: python a2_probability_round.py COVER.json|-")
    if sys.argv[1] == "-":
        data = json.load(sys.stdin)
    else:
        with open(sys.argv[1], encoding="utf-8-sig") as f:
            data = json.load(f)
    print(json.dumps(round_cover(**data), sort_keys=True))
