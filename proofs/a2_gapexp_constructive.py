"""Exact deterministic rounding of an explicit unweighted Cluster LP cover.

Run with a JSON file or '-' for stdin. The API round_cover(n, positive, cover)
uses vertices 0,...,n-1, positive pairs and [vertices, rational_mass] entries.
The result includes the partition, exact original objective, distance sum
rho and the defect D used to choose the rounding rule.
"""

import json
import re
import sys
from collections import Counter, defaultdict
from decimal import Decimal
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import ceil, comb, floor

if __name__ == '__main__':
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parent))

from a2_gapexp_multi import CAP, HI, HIT, LOW, NB, NGD, PB, PGD, POLYS, at, deriv


C = 50
G1 = at(PGD, Q(1))
HALF = Q(1, 2)
EPS = Q(1, 10**9)
NEAR = Q(1, 1000)
GAMMA = Q(1, 45)
SAVING = Q(1, 500000)
assert G1 == Q(123038094083, 144000000000)
assert sum(abs(c) for p in (PB, NB, PGD, NGD, deriv(PGD), deriv(NGD))
           for c in p) == Q(6922113139133, 144000000000) < C


def rational_text(value):
    """Decimal(int) is exact, including beyond Python's int-to-text limit."""
    numerator = str(Decimal(value.numerator))
    if value.denominator == 1:
        return numerator
    return numerator + "/" + str(Decimal(value.denominator))


def parse_mass(value):
    """Accept rational strings without changing the process-wide digit limit."""
    if isinstance(value, (int, Q)):
        return Q(value)
    if isinstance(value, str):
        s = value.strip()
        if re.fullmatch(r"[+-]?[0-9]+\s*/\s*[0-9]+", s):
            a, b = s.split('/')
            return Q(int(Decimal(a)), int(Decimal(b)))
        if re.fullmatch(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)", s):
            return Q(Decimal(s))
        return Q(s)
    raise ValueError("use an integer, Fraction or rational string for each mass")


def pairs(vertices):
    return combinations(sorted(vertices), 2)


def edge(i, j):
    return (i, j) if i < j else (j, i)


def restrict(z, vertices):
    new = defaultdict(Q)
    for s, mass in z.items():
        retained = s & vertices
        if retained:
            new[retained] += mass
    return dict(new)


def overlaps(vertices, z):
    y = {p: Q(0) for p in pairs(vertices)}
    for s, mass in z.items():
        for p in pairs(s):
            y[p] += mass
    return y


def errors(parts, positive):
    group = {i: k for k, part in enumerate(parts) for i in part}
    return sum(((i, j) in positive) != (group[i] == group[j])
               for i, j in pairs(group))


def extract_cost(vertices, s, positive):
    return sum(((i, j) in positive) != (i in s and j in s)
               for i, j in pairs(vertices) if i in s or j in s)


@lru_cache(maxsize=32768)
def budget(sign, y):
    return at(PB if sign else NB, y)


def total_budget(y, positive):
    return sum((budget(p in positive, v) for p, v in y.items()), Q(0))


def kappa(sign, y):
    return (2*(1-y) if sign else y) / (2-y)


def best_draw(vertices, positive, z, next_charge):
    def value(s):
        return extract_cost(vertices, s, positive) + sum(
            next_charge[p] for p in pairs(vertices-s))
    return min((s & vertices for s in z), key=value)


def clique_classes(vertices, edges):
    """Return the classes when the specified edges form a union of cliques."""
    groups = []
    while vertices:
        i = min(vertices)
        group = frozenset(j for j in vertices if i == j or edge(i, j) in edges)
        groups.append(group)
        vertices -= group
    return groups


def split_round(vertices, positive, hard, s):
    """Compare keeping the cover clique with assigning its classes to neighbors."""
    easy = positive-hard
    inside = clique_classes(s, easy)
    outside = clique_classes(vertices-s, easy)
    keep = [s]+outside
    groups = {x: set(x) for x in outside}
    load = {x: Q(len(x)) for x in outside}
    choices, isolated = {}, []
    for c in inside:
        neighbors = [x for x in outside if edge(min(c), min(x)) in positive]
        assert len(neighbors) <= 2
        if not neighbors:
            isolated.append(c)
            continue
        choices[c] = neighbors
        for x in neighbors:
            load[x] += Q(len(c), len(neighbors))
    # The conditional gain from choosing x is |c| times the expected
    # number of other vertices in x's group. Remove c's own contribution.
    for c, neighbors in choices.items():
        for x in neighbors:
            load[x] -= Q(len(c), len(neighbors))
        x = max(neighbors, key=load.get)
        groups[x].update(c)
        load[x] += len(c)
    assign = isolated+[frozenset(group) for group in groups.values()]
    best = min((keep, assign), key=lambda parts: errors(parts, positive))
    assert 5*errors(best, positive) <= 3*len(hard)
    return best


def potential_round(vertices, positive, z, y, stats):
    """Choose a column by conditional expectation until a split is available."""
    hard = {e for e, v in y.items() if e in positive and v <= Q(3, 4)}
    charge = {e: kappa(e in positive, v)*(1 if e in hard else 1+GAMMA)
              for e, v in y.items()}

    def phi(active):
        K = sum((charge[e] for e in pairs(active)), Q(0))
        return K-GAMMA*any(e in hard for e in pairs(active))

    def good_cover(s):
        for i, j in pairs(vertices):
            if (i, j) in hard:
                if i not in s and j not in s:
                    return False
            elif (i, j) in positive:
                if (i in s) != (j in s):
                    return False
            elif i in s and j in s:
                return False
        return True

    bound = phi(vertices)
    parts = []
    while vertices:
        active_hard = {e for e in pairs(vertices) if e in hard}
        if not active_hard:
            stats["no_hard"] += 1
            parts += clique_classes(vertices, positive)
            break
        cover = next((s for s in z if good_cover(s)), None)
        if cover is not None:
            stats["split"] += 1
            parts += split_round(vertices, positive, active_hard, cover)
            break
        values = {s: extract_cost(vertices, s, positive)+phi(vertices-s) for s in z}
        assert sum(z[s]*v for s, v in values.items()) <= sum(z.values())*phi(vertices)
        s = min(values, key=values.get)
        stats["phi_draws"] += 1
        parts.append(s)
        vertices -= s
        z = restrict(z, vertices)
    assert errors(parts, positive) <= bound
    return parts


def prefix(vertices, positive, z, y, eps, stats):
    count = len(y)
    Z = sum(z.values())
    # Smallest integer k with 2**k >= 2*C*count/eps.
    K = len(vertices) + (ceil(2*C*count/eps)-1).bit_length()
    base = {p: 1-(2-v)/Z for p, v in y.items()}
    hit = {p: kappa(p in positive, v) for p, v in y.items()}
    tail = {p: budget(p in positive, v)-hit[p] for p, v in y.items()}

    def charge(p, q):
        return hit[p]+tail[p]*base[p]**q

    bound, q = min((sum(charge(p, t) for p in y), t) for t in range(K+1))
    stats["prefix_draws"] += q
    parts = []
    while q and vertices:
        q -= 1
        future = {p: charge(p, q) for p in pairs(vertices)}
        s = best_draw(vertices, positive, z, future)
        if s:
            parts.append(s)
            vertices -= s
    residual = restrict(z, vertices)
    assert (errors(parts+[vertices], positive) - errors([vertices], positive)
            + total_budget(overlaps(vertices, residual), positive) <= bound)
    return parts, vertices, residual


def grid(vertices, z, D):
    result = defaultdict(Q)
    for s, mass in z.items():
        units = floor(D*mass)
        if units:
            result[s] += Q(units, D)
    for i in sorted(vertices):
        missing = 1-sum(mass for s, mass in result.items() if i in s)
        if missing:
            result[frozenset([i])] += missing
    return dict(result)


def pick_move(vertices, positive, z, y):
    """Maximize transferable mass using the extreme scores at each threshold."""
    gradient = {p: at(PGD if p in positive else NGD, v) for p, v in y.items()}
    low, high = {}, {}
    for s in sorted(z, key=z.get, reverse=True):
        for j in sorted(vertices):
            score = sum(gradient[edge(i, j)] for i in s if i != j)
            if j in s:
                if j not in low or score < low[j][0]:
                    low[j] = score, s
            elif j not in high or score > high[j][0]:
                high[j] = score, s
            if j in low and j in high and low[j][0]-high[j][0] < -G1/2:
                return j, low[j][1], high[j][1]
    return None


def move(vertices, positive, z, y, D, stats):
    action = pick_move(vertices, positive, z, y)
    if action is None:
        return False
    j, a, b = action
    # Batch identical transfers only if the certified decrease still holds.
    units = D*min(z[a], z[b])
    assert units.denominator == 1
    units = int(units)
    changes = {edge(i, j): int(i in b)-int(i in a) for i in (a ^ b)-{j}}
    while True:
        step = Q(units, D)
        delta = sum(budget(p in positive, y[p]+step*d)-budget(p in positive, y[p])
                    for p, d in changes.items())
        if delta <= -step*G1/4:
            break
        if units <= 1:
            raise ArithmeticError("one-atom budget drop failed")
        units //= 2
        stats["batch_halvings"] += 1
    for old, new in ((a, a-{j}), (b, b | {j})):
        z[old] -= step
        if not z[old]:
            del z[old]
        if new:
            z[new] = z.get(new, Q(0))+step
    stats["moves"] += 1
    assert total_budget(overlaps(vertices, z), positive) == total_budget(y, positive)+delta
    return True


def arm(sign, y, hit):
    """Return the positive threshold or the negative selection probability."""
    if sign:
        assert LOW <= y <= 1
        branch = 'l' if y <= HALF else 'p' if y < HI else 'h'
        return 1-at(POLYS[branch][1], y)
    assert 0 <= y <= CAP
    if hit:
        return Q(1) if y >= HIT else Q('.727')+y*(Q('1.027724')-Q('.1883')*y)
    return y*y*(Q('.2925')+Q('.4092')*y)


def trial(vertices, positive, z, y):
    coeffs = {}
    for p, v in y.items():
        pos = int(p in positive)
        B = budget(bool(pos), v)
        coeffs[p] = B-pos, 3*pos-1-B

    def surplus(probs):
        return sum(d*(probs[i]+probs[j])+e*probs[i]*probs[j]
                   for (i, j), (d, e) in coeffs.items())

    best_value = None
    for i in sorted(vertices):
        arms = {j: edge(i, j) for j in sorted(vertices-{i})}
        r = {j: arm(True, y[p], False) for j, p in arms.items() if p in positive}
        thresholds = sorted({Q(0), Q(1), *r.values()})
        for s in z:
            if i not in s:
                continue
            for u in thresholds[:-1]:
                probs = {i: Q(1)}
                for j, p in arms.items():
                    if p in positive:
                        probs[j] = Q(y[p] > HALF if u < r[j] else j in s)
                    else:
                        probs[j] = arm(False, y[p], j in s)
                value = surplus(probs)
                if best_value is None or value > best_value:
                    best, best_value = probs, value
    for j in sorted(vertices):
        if 0 < best[j] < 1:
            best[j] = Q(0)
            zero = surplus(best)
            best[j] = Q(1)
            if surplus(best) < zero:
                best[j] = Q(0)
    part = frozenset(i for i in vertices if best[i])
    assert part and surplus(best) >= best_value
    return part if surplus(best) >= 0 else None


def residual(n, vertices, positive, z, eps, stats):
    if not vertices:
        return []
    old_signs = positive
    positive = set(positive)
    bound = total_budget(overlaps(vertices, z), positive)+eps
    D = ceil(max(1, C*comb(n, 2)*len(z)/eps, 2*C*n/G1))
    z = grid(vertices, z, D)
    assert total_budget(overlaps(vertices, z), positive) <= bound
    parts = []
    while vertices:
        y = overlaps(vertices, z)
        for p, v in y.items():
            sign = p in positive
            if budget(sign, v) > 1+budget(not sign, v):
                positive.symmetric_difference_update({p})
                stats["flips"] += 1
        # A verified nonnegative extraction is valid even before move stability.
        s = trial(vertices, positive, z, y)
        if s is None:
            if not move(vertices, positive, z, y, D, stats):
                raise ArithmeticError("no valid extraction or improving transfer")
            continue
        assert extract_cost(vertices, s, positive) <= sum(
            budget(p in positive, v) for p, v in y.items() if set(p) & s)
        stats["trials"] += 1
        parts.append(s)
        vertices -= s
        z = restrict(z, vertices)
    assert errors(parts, old_signs) <= bound
    return parts


def round_cover(n, positive, cover):
    """Return exact costs, a deterministic partition, and operation counts."""
    if not isinstance(n, int) or n < 0:
        raise ValueError("nonnegative integer n required")
    vertices = frozenset(range(n))
    positive = {edge(i, j) for i, j in positive}
    if any(i == j or i not in vertices or j not in vertices for i, j in positive):
        raise ValueError("invalid positive pair")
    z = defaultdict(Q)
    for column, mass in cover:
        s = frozenset(column)
        mass = parse_mass(mass)
        if not s or not s <= vertices or mass < 0:
            raise ValueError("invalid column or nonrational mass")
        if mass:
            z[s] += mass
    if any(sum(mass for s, mass in z.items() if i in s) != 1 for i in vertices):
        raise ValueError("each vertex must have unit total mass")
    y = overlaps(vertices, z)
    F = sum((1-v if p in positive else v for p, v in y.items()), Q(0))
    rho = sum((min(abs(v-HALF), 1-v) if p in positive else v for p, v in y.items()), Q(0))
    D = sum(((1-v)*(v-HALF)**2 if p in positive else v for p, v in y.items()), Q(0))
    cluster = not any(sum(p in positive for p in pairs(t)) == 2
                      for t in combinations(range(n), 3))
    stats = Counter()
    if cluster:
        stats["cluster_graph"] += 1
        parts = clique_classes(vertices, positive)
    elif D <= NEAR:
        candidate = potential_round(vertices, positive, z, y, stats)
        direct = residual(n, vertices, positive, z, EPS, stats)
        parts = min((candidate, direct), key=lambda part: errors(part, positive))
        stats["selected_phi" if parts is candidate else "selected_budget"] += 1
        assert errors(parts, positive) < 4*F/3-Q(1, 100)
    else:
        parts, rest, z = prefix(vertices, positive, z, y, EPS, stats)
        parts += residual(n, rest, positive, z, EPS, stats)
    assert all(parts) and sorted(i for s in parts for i in s) == list(range(n))
    cost = errors(parts, positive)
    if cluster:
        assert cost == 0
    else:
        assert cost <= 4*F/3-SAVING
    return {"partition": [sorted(s) for s in parts], "cost": cost, "F": rational_text(F),
            "rho": rational_text(rho), "D": rational_text(D), "stats": dict(stats)}


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: python a2_gapexp_constructive.py COVER.json|-")
    if sys.argv[1] == "-":
        data = json.load(sys.stdin)
    else:
        with open(sys.argv[1], encoding="utf-8-sig") as f:
            data = json.load(f)
    print(json.dumps(round_cover(**data), sort_keys=True))
