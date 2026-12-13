"""Exact rounding with positive rational vertex weights. See a2_weighted_cover.md.

Run python -I -S a2_weighted_round.py - and supply a JSON object on stdin:
{"n":3,"weights":["3/2",1,2],"positive":[[0,1],[1,2]],"cover":[[[0,1],"1/2"],[[1,2],"1/2"],[[0],"1/2"],[[2],"1/2"]]}

Use either 'positive' pairs or 'probabilities' triples [i,j,p]. Missing pairs
have p=0. Rational quantities can be integers, fractions or decimal strings.
"""

import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations
from math import ceil, comb, isqrt

if __name__ == "__main__":
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parent))

import a2_gapexp_constructive as pure
from a2_gapexp_constructive import C, G1, HALF, edge, overlaps, pairs, restrict
from a2_probability_round import budget, loss, mix, selections
from a2_weighted_survivors import candidate as survivor_candidate


FOUR_THIRDS = Q(4, 3)


def pair_weights(w):
    return {(i, j): w[i]*w[j] for i, j in pairs(w)}


def objective(W, pi, y):
    return sum((W[e]*loss(pi[e], v) for e, v in y.items()), Q(0))


def defect(W, pi, y):
    return sum((W[e]*mix(pi[e], (1-v)*(v-HALF)**2, v) for e, v in y.items()), Q(0))


def cost(W, pi, parts):
    group = {i: k for k, part in enumerate(parts) for i in part}
    return sum((W[e]*loss(pi[e], group[e[0]] == group[e[1]]) for e in pairs(group)), Q(0))


def immediate(W, pi, V, s):
    return sum((W[i, j]*loss(pi[i, j], i in s and j in s)
                for i, j in pairs(V) if i in s or j in s), Q(0))


def majority_clusters(V, pi):
    positive = {e for e in pairs(V) if pi[e] >= HALF}
    if any(sum(e in positive for e in pairs(t)) == 2 for t in combinations(sorted(V), 3)):
        return None
    return pure.clique_classes(V, positive)


def total_budget(W, pi, y):
    return sum((W[e]*budget(pi[e], v) for e, v in y.items()), Q(0))


def trial(V, W, pi, z, y):
    """Maximize conditional surplus, then fix the remaining selection bits."""
    coefficients = {}
    for e, v in y.items():
        p, B = pi[e], budget(pi[e], v)
        coefficients[e] = W[e]*(B-p), W[e]*(3*p-1-B)

    def score(prob):
        return sum(a*(prob[i]+prob[j])+b*prob[i]*prob[j]
                   for (i, j), (a, b) in coefficients.items())

    best = max((p for i in sorted(V) for _, p in selections(i, V, pi, z, y)), key=score)
    for j in sorted(V):
        if 0 < best[j] < 1:
            best[j] = Q(0)
            zero = score(best)
            best[j] = Q(1)
            if score(best) < zero:
                best[j] = Q(0)
    return frozenset(i for i in V if best[i]) if score(best) >= 0 else None


def move(V, w, W, pi, z, y, d, stats):
    """Batch a transfer only if the resulting budget drop is certified."""
    G = {e: mix(pi[e], pure.at(pure.PGD, v), pure.at(pure.NGD, v)) for e, v in y.items()}
    for j in sorted(V):
        def score(s):
            return sum(w[i]*G[edge(i, j)] for i in s if i != j)

        a = min((s for s in z if j in s), key=score)
        b = max((s for s in z if j not in s), key=score, default=None)
        if b is None or score(a)-score(b) >= -G1/2:
            continue
        changes = {edge(j, i): 1 if i in b else -1 for i in (a ^ b)-{j}}
        units = int(d*min(z[a], z[b]))
        while units:
            step = Q(units, d)
            change = sum(W[e]*(budget(pi[e], y[e]+step*sign)-budget(pi[e], y[e]))
                         for e, sign in changes.items())
            if change <= -step*G1*w[j]/4:
                break
            units //= 2
            stats["halvings"] += 1
        else:
            raise ArithmeticError("one-atom budget drop failed")
        for old, new in ((a, a-{j}), (b, b | {j})):
            z[old] -= step
            if not z[old]:
                del z[old]
            if new:
                z[new] = z.get(new, Q(0))+step
        stats["moves"] += 1
        assert total_budget(W, pi, overlaps(V, z)) == total_budget(W, pi, y)+change
        return True
    return False


def residual(V, w, W, original, z, eps, stats):
    """All vertex weights are at least one in this routine."""
    if not V:
        return []
    pi = original.copy()
    bound = total_budget(W, pi, overlaps(V, z))+eps
    R = max(w.values())
    d = ceil(max(1, C*len(W)*R**2*len(z)/eps, 2*C*len(w)*R/G1))
    z = pure.grid(V, z, d)
    assert total_budget(W, pi, overlaps(V, z)) <= bound
    stats["grids"] += 1
    parts = []
    while V:
        y = overlaps(V, z)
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
        # A nonnegative extraction is valid even before row stability.
        s = trial(V, W, pi, z, y)
        if s is None:
            if not move(V, w, W, pi, z, y, d, stats):
                raise ArithmeticError("no extraction or improving row transfer")
            continue
        assert s and immediate(W, pi, V, s) <= sum(
            W[e]*budget(pi[e], v) for e, v in y.items() if s.intersection(e))
        stats["extractions"] += 1
        parts.append(s)
        V -= s
        z = restrict(z, V)
    assert cost(W, original, parts) <= bound
    return parts


def best_draw(V, W, pi, z, future):
    def value(s):
        return immediate(W, pi, V, s)+sum(future[e] for e in pairs(V-s))
    return min((s & V for s in z), key=value)


def prefix(V, w, W, pi, z, y, hit, terminal, r, eps):
    """Enumerate truncated counts and fix the original column labels."""
    Z = sum(z.values())
    limit = 2*C*len(W)*max(w.values())**2*r**len(V)/eps
    cutoff = (ceil(limit)-1).bit_length()
    base = {e: 1-(2-v)/Z for e, v in y.items()}
    tail = {e: terminal[e]-hit[e] for e in y}

    def charge(e, q):
        return hit[e]+tail[e]*base[e]**q

    bound, q = min((sum(charge(e, k) for e in y), k) for k in range(cutoff+1))
    parts = []
    for k in reversed(range(q)):
        if not V:
            break
        s = best_draw(V, W, pi, z, {e: charge(e, k) for e in pairs(V)})
        if s:
            parts.append(s)
            V -= s
    assert cost(W, pi, parts+[V])-cost(W, pi, [V])+sum(terminal[e] for e in pairs(V)) <= bound
    return parts, V, restrict(z, V), q


def finish(V, W, pi, z, hit, terminal, stats):
    """Realize the capped terminal charge by the cheaper of two completions."""
    if not V:
        return []
    remaining, parts = V, []
    while remaining:
        s = best_draw(remaining, W, pi, z, hit)
        parts.append(s)
        remaining -= s
        z = restrict(z, remaining)
    best = min((parts, [V]), key=lambda p: cost(W, pi, p))
    stats["whole_columns" if best is parts else "merge_all"] += 1
    assert cost(W, pi, best) <= sum(terminal[e] for e in pairs(V))
    return best


def split_round(V, w, W, sign, hard, s):
    """Each contracted class has weight equal to its total vertex weight."""
    positive = {e for e in pairs(V) if sign[e]}
    easy = positive-hard
    inside = pure.clique_classes(s, easy)
    outside = pure.clique_classes(V-s, easy)
    load = {x: sum(w[i] for i in x) for x in outside}
    groups = {x: set(x) for x in outside}
    choices, assign = {}, []
    for c in inside:
        options = [x for x in outside if sign[edge(min(c), min(x))]]
        assert len(options) <= 2
        if not options:
            assign.append(c)
            continue
        mass = sum(w[i] for i in c)
        choices[c] = mass, options
        for x in options:
            load[x] += mass/len(options)
    for c, (mass, options) in choices.items():
        for x in options:
            load[x] -= mass/len(options)
        x = max(options, key=load.get)
        groups[x].update(c)
        load[x] += mass
    assign += [frozenset(group) for group in groups.values()]
    best = min(([s]+outside, assign), key=lambda p: cost(W, sign, p))
    assert 5*cost(W, sign, best) <= 3*sum(W[e] for e in hard)
    return best


def potential_round(V, w, W, sign, z, y, stats):
    """Use the majority signing and keep the potential in unscaled pair units."""
    hard = {e for e, v in y.items() if sign[e] and v <= Q(3, 4)}
    mu = min(W.values())
    charges = {e: W[e]*pure.kappa(sign[e], v)*(1 if e in hard else 1+pure.GAMMA)
               for e, v in y.items()}

    def potential(active):
        total = sum((charges[e] for e in pairs(active)), Q(0))
        return total-pure.GAMMA*mu*any(e in hard for e in pairs(active))

    def good(s):
        for i, j in pairs(V):
            if (i, j) in hard:
                if i not in s and j not in s:
                    return False
            elif sign[i, j]:
                if (i in s) != (j in s):
                    return False
            elif i in s and j in s:
                return False
        return True

    bound, parts = potential(V), []
    while V:
        active_hard = {e for e in pairs(V) if e in hard}
        if not active_hard:
            parts += pure.clique_classes(V, {e for e in pairs(V) if sign[e]})
            break
        cover = next((s for s in z if good(s)), None)
        if cover is not None:
            stats["split"] += 1
            parts += split_round(V, w, W, sign, active_hard, cover)
            break
        values = {s: immediate(W, sign, V, s)+potential(V-s) for s in z}
        assert sum(z[s]*v for s, v in values.items()) <= sum(z.values())*potential(V)
        s = min(values, key=values.get)
        stats["potential_draws"] += 1
        parts.append(s)
        V -= s
        z = restrict(z, V)
    assert cost(W, sign, parts) <= bound
    return parts


def bounded(V, original_w, pi, z, delta, stats):
    """Normalize only the core. Accuracy uses the core cover cost."""
    exact = majority_clusters(V, pi)
    if exact is not None:
        stats["cluster_core"] += 1
        return exact
    scale = min(original_w[i] for i in V)
    w = {i: original_w[i]/scale for i in V}
    W, y = pair_weights(w), overlaps(V, z)
    mu, F = min(W.values()), objective(W, pi, y)
    assert F >= mu/2 >= HALF
    eps = min(pure.EPS, delta*F/8)
    candidates = {"budget": residual(V, w, W, pi, z, eps, stats)}

    hit = {e: W[e]*mix(pi[e], pure.kappa(True, v), pure.kappa(False, v))
           for e, v in y.items()}
    B = {e: W[e]*budget(pi[e], v) for e, v in y.items()}
    early, rest, tail, q = prefix(V, w, W, pi, z, y, hit, B, Q(131, 100)**2, eps)
    stats["budget_draws"] += q
    if q:
        candidates["prefix"] = early+residual(rest, w, W, pi, tail, eps, stats)

    P = sum(min(weight, 2*F) for weight in W.values())
    s = (2*P/F)**2
    terminal = {}
    for e, v in y.items():
        negative = W[e]*(1-pi[e])
        k = pure.kappa(False, v)
        terminal[e] = negative*k+min(2*F, negative*(1-k))
    early, rest, tail, q = prefix(V, w, W, pi, z, y, hit, terminal, s, eps)
    stats["capped_draws"] += q
    candidates["capped"] = early+finish(rest, W, pi, tail, hit, terminal, stats)

    early, suffix, terminal_bound, cap = survivor_candidate(V, w, W, pi, z, y, hit, eps, stats)
    assert cost(W, pi, suffix) <= terminal_bound
    assert cost(W, pi, early+suffix) <= cap
    candidates["survivors"] = early+suffix

    if defect(W, pi, y) <= pure.NEAR*mu:
        sign = {e: Q(pi[e] >= HALF) for e in y}
        assert defect(W, sign, y) <= defect(W, pi, y)
        candidates["potential"] = potential_round(V, w, W, sign, z, y, stats)
        if any(pi[e] != sign[e] for e in y):
            candidates["majority_budget"] = residual(V, w, W, sign, z, eps, stats)

    winner = min(candidates, key=lambda k: cost(W, pi, candidates[k]))
    stats["selected_"+winner] += 1
    best = candidates[winner]
    actual = cost(W, pi, best)
    assert actual <= (FOUR_THIRDS-3*delta/4)*F
    assert actual <= FOUR_THIRDS*F-pure.SAVING*mu
    return best


def dyadic_scale(F):
    exponent = (F.numerator.bit_length()-F.denominator.bit_length())//2
    b = Q(2)**exponent
    if b*b < F:
        b *= 2
    assert F <= b*b < 4*F
    return b


def reduce_weights(V, w, W, pi, z, y, F, delta, stats):
    b, t = dyadic_scale(F), delta/(100*len(V)**2)
    low = frozenset(i for i in V if w[i] < t*b)
    anchors = frozenset(i for i in V if w[i] >= 2*b)
    giants = frozenset(i for i in V if w[i] >= 16*b/t)
    stats.update(low_vertices=len(low), anchors=len(anchors), giant_vertices=len(giants))
    active, parts = V-low, []
    while active & giants:
        r = min(active & giants)
        s = frozenset(i for i in active if i == r or y[edge(i, r)] > HALF)
        stats["giant_parts"] += 1
        parts.append(s)
        active -= s
    stats["core_vertices"] = len(active)
    parts += bounded(active, w, pi, restrict(z, active), delta, stats)
    assert cost(W, pi, parts) <= (FOUR_THIRDS-3*delta/4)*F

    group = {i: k for k, s in enumerate(parts) for i in s & anchors}
    assert all((group[i] == group[j]) == (pi[i, j] >= HALF) for i, j in pairs(anchors))
    choices = [None]+sorted(set(group.values()))
    parts = [set(s) for s in parts]
    for l in sorted(low):
        def anchor_cost(k):
            return sum(W[edge(l, i)]*loss(pi[edge(l, i)], group[i] == k) for i in anchors)

        k = min(choices, key=anchor_cost)
        assert anchor_cost(k) <= 2*t*F+sum(
            W[e]*loss(pi[e], y[e]) for e in (edge(l, i) for i in anchors))
        if k is None:
            parts.append({l})
        else:
            parts[k].add(l)
    return parts


def round_cover(n, weights, cover, probabilities=None, positive=None):
    """Return the partition and exact costs on the original, unscaled input."""
    if type(n) is not int or n < 0 or len(weights) != n:
        raise ValueError("n must equal the number of weights")
    V = frozenset(range(n))
    w = {i: pure.parse_mass(v) for i, v in enumerate(weights)}
    if any(v <= 0 for v in w.values()):
        raise ValueError("positive weights required")
    if positive is not None and probabilities is not None:
        raise ValueError("specify positive or probabilities")
    if probabilities is None:
        probabilities = [(i, j, 1) for i, j in (positive or [])]
    pi = {}
    for i, j, value in probabilities:
        if type(i) is not int or type(j) is not int or i not in V or j not in V or i == j:
            raise ValueError("invalid pair")
        e, p = edge(i, j), pure.parse_mass(value)
        if e in pi or not 0 <= p <= 1:
            raise ValueError("duplicate pair or invalid probability")
        pi[e] = p
    z = defaultdict(Q)
    for column, value in cover:
        s, mass = frozenset(column), pure.parse_mass(value)
        if not s or not s <= V or any(type(i) is not int for i in s) or mass < 0:
            raise ValueError("invalid column or mass")
        if mass:
            z[s] += mass
    if any(sum(m for s, m in z.items() if i in s) != 1 for i in V):
        raise ValueError("each vertex must have unit total mass")
    W, y = pair_weights(w), overlaps(V, z)
    for e in W:
        pi.setdefault(e, Q(0))
    F = objective(W, pi, y)
    delta = max(Q(1, 10**7*max(1, comb(n, 2))**3),
                Q(1, 10**10*(1+isqrt(max(0, n**3-1)))))
    stats = Counter()
    parts = majority_clusters(V, pi)
    if parts is None:
        parts = reduce_weights(V, w, W, pi, z, y, F, delta, stats)
        cap = min((FOUR_THIRDS-delta/2)*F, FOUR_THIRDS*F-pure.SAVING*min(W.values()))
    else:
        stats["cluster_graph"] += 1
        cap = sum(W[e]*min(p, 1-p) for e, p in pi.items())
    actual = cost(W, pi, parts)
    if not all(parts) or sorted(i for s in parts for i in s) != list(range(n)) or actual > cap:
        raise ArithmeticError("invalid partition or cost above the certified bound")
    rho = sum((W[e]*mix(pi[e], min(abs(v-HALF), 1-v), v) for e, v in y.items()), Q(0))
    return {"partition": [sorted(s) for s in parts], "cost": pure.rational_text(actual),
            "F": pure.rational_text(F), "D": pure.rational_text(defect(W, pi, y)),
            "rho": pure.rational_text(rho), "stats": dict(stats)}


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: python a2_weighted_round.py COVER.json|-")
    if sys.argv[1] == "-":
        data = json.load(sys.stdin, parse_int=lambda x: int(pure.parse_mass(x)))
    else:
        with open(sys.argv[1], encoding="utf-8-sig") as f:
            data = json.load(f, parse_int=lambda x: int(pure.parse_mass(x)))
    print(json.dumps(round_cover(**data), sort_keys=True))
