"""Exact regression checks for Appendix A of the pair-moment paper.

Run python -B -I -S a2_moment_lifts_check.py. All arithmetic is integral
or rational. The finite examples supplement the general proofs in lifts.tex.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb


def check(ok, *context):
    if not ok:
        raise ArithmeticError(context)


def identities():
    # Testing the entire Boolean cube checks identities modulo u^2=u.
    # Include the three assignments forbidden by the triangle rows.
    for a, b, c in product(range(2), repeat=3):
        row = 1 - a - b + c
        check(a*a*row == a*c - a*b, "first localizer")
        check((1-c)**2*row == 1-a-b-c+a*c+b*c, "last localizer")
        for q in (a*b, a*(1-b)):
            check(q*q == q, "Boolean square")
        check((2*a-1)*(2*b-1) == 1-2*(a+b-2*a*b), "signed product")
        u, v, j = a, b, c
        slack = u+v-u*v-u*j-v*(1-j)
        check(slack == u-u*v-u*j+v*j and slack == slack**2, "edge inequality")
        check(slack == (v*(1-u) if j else u*(1-v)), "slot assignments")

    # Check each coefficient of the Gram identity separately. The basis
    # variables are normalization, three first moments and the common p.
    for unit, a, b, c, p in product(range(2), repeat=5):
        if unit + a + b + c + p != 1:
            continue
        gram = ((unit, a, b, c, p), (a, a, p, p, p), (b, p, b, p, p),
                (c, p, p, c, p), (p, p, p, p, p))
        q = (1, -1, -1, -1, 2)
        value = sum(q[i]*x*q[j] for i, row in enumerate(gram)
                    for j, x in enumerate(row))
        check(value == unit-a-b-c+2*p, "column norm")
    print("Boolean assignments 8, Gram coefficients 5")


def partitions(n):
    """Each set partition once, with blocks encoded as bit masks."""
    if not n:
        yield ()
        return
    v = 1 << (n-1)
    for blocks in partitions(n-1):
        yield blocks + (v,)
        for i, block in enumerate(blocks):
            yield blocks[:i] + (block | v,) + blocks[i+1:]


def partition_moments():
    # Use unequal positive integer masses and leave the measure unnormalized.
    # Compute the signed Gram matrix directly and through the column matrix.
    counts = []
    for n in range(1, 7):
        vertices = [1 << i for i in range(n)]
        pairs = [i | j for i, j in combinations(vertices, 2)]
        columns = range(1, 1 << n)
        z, matrix, signed = Counter(), Counter(), Counter()
        total = 0
        for mass, blocks in enumerate(partitions(n), 1):
            total += mass
            for s in blocks:
                z[s] += mass
                for t in blocks:
                    matrix[s, t] += mass
            signs = {0: 1}
            for f in pairs:
                signs[f] = 1 if any(f & s == f for s in blocks) else -1
            for f, x in signs.items():
                for g, y in signs.items():
                    signed[f, g] += mass*x*y
        counts.append(mass)
        for i in vertices:
            check(sum(z[s] for s in columns if s & i) == total, "cover")
            for t in columns:
                check(sum(matrix[s, t] for s in columns if s & i) == z[t],
                      "lifted cover", i, t)
        for s in columns:
            check(matrix[s, s] == z[s], "diagonal")
            for t in columns:
                if s != t and s & t:
                    check(matrix[s, t] == 0, "overlapping columns")
        containers = {f: [s for s in columns if s & f == f] for f in pairs}
        y = {f: sum(z[s] for s in containers[f]) for f in pairs}
        check(signed[0, 0] == total, "constant vector")
        for f in pairs:
            check(signed[0, f] == 2*y[f]-total, "first moment")
            for g in pairs:
                joint = sum(matrix[s, t] for s in containers[f] for t in containers[g])
                check(signed[f, g] == total-2*(y[f]+y[g]-2*joint), "pair matrix")
                if f != g and f & g:
                    h = f ^ g
                    p = sum(z[s] for s in columns if (f | g) & s == (f | g))
                    check(joint == p and 0 <= p <= min(y[f], y[g], y[h]),
                          "triangle moments")
                    check(total-y[f]-y[g]-y[h]+2*p >= 0, "last probability")
    check(counts == [1, 2, 5, 15, 52, 203], "partition counts")
    print("partitions of 1 through 6 objects", counts)


def regular_example(n, edges, expanded):
    """Verify the degree-two witness directly on a simple regular graph.

    Store a vector as (x,i,c), meaning (x*h+c*sqrt(4k^2-1)*e_i)/(4k^2).
    Every inner product then has the same integer denominator (4k^2)^2.
    """
    stars = [tuple(j for j, e in enumerate(edges) if i in e) for i in range(n)]
    d = len(stars[0])
    check(d >= 4 and all(len(s) == d for s in stars), "regularity")
    k = 2**(d-1)-2 if expanded else d-1
    denom = 4*k*k
    vectors = {}
    for i, star in enumerate(stars):
        vectors[star] = (2*k*k-k, i, k)
        for size in range(2, d if expanded else 3):
            for s in combinations(star, size):
                check(s not in vectors, "column collision")
                vectors[s] = (1, i, -1)
    for x, i, c in vectors.values():
        check(x*x+(denom-1)*c*c == denom*x, "Boolean diagonal", k)

    pair_mass = Counter()
    rows = [[] for _ in edges]
    for s, vec in vectors.items():
        for e in s:
            rows[e].append(vec)
        for f in combinations(s, 2):
            pair_mass[f] += vec[0]
    for row in rows:
        check(len(row) == 2*(1+k), "row size")
        check(sum(v[0] for v in row) == denom, "first moments")
        # Test every nonzero column multiplier. Zero columns give 0=0.
        for y, j, b in vectors.values():
            value = sum(x*y+(denom-1)*c*b*(i == j) for x, i, c in row)
            check(value == denom*y, "multiplied cover", n, d, k)

    positive = n*comb(d, 2)
    check(len(pair_mass) == positive, "positive pair count")
    target = Q(1, 2)-Q(1, 8*k) if expanded else Q(1, 2)-Q(1, 4*k)+Q(1, 4*k*k)
    for f, g in combinations(range(len(edges)), 2):
        meet = bool(set(edges[f]) & set(edges[g]))
        check(Q(pair_mass[f, g], denom) == target*meet, "pair mass", f, g)
    cost = positive - Q(sum(pair_mass.values()), denom)
    check(cost == positive*(1-target), "objective")
    if expanded:
        check(cost-Q(positive, 2) == Q(positive, 8*k), "excess over half")
    return cost


def line_graphs():
    for d in range(4, 501):
        for k in (d-1, 2**(d-1)-2):
            a, b = Q(1, 2)-Q(1, 4*k), Q(1, 4*k*k)
            check(a*(1-a) == k*k*b*(1-b) and a+k*b == Q(1, 2), "scalars", d)
    graphs = {f"K{n}": (n, list(combinations(range(n), 2))) for n in (5, 6, 7, 9)}
    graphs["K4,4"] = (8, list(product(range(4), range(4, 8))))
    graphs["circulant"] = (9, [(i, j) for i, j in combinations(range(9), 2)
                               if j-i in (1, 2, 7, 8)])
    for name, (n, edges) in graphs.items():
        small, large = (regular_example(n, edges, flag) for flag in (False, True))
        check(large < small, "expanded witness", name)
        print(name, "two-edge and expanded costs", small, large)

    # Independently find the integral optimum of the line graph of K5.
    _, edges = graphs["K5"]
    gain = {}
    for mask in range(1, 1 << len(edges)):
        part = [e for j, e in enumerate(edges) if mask >> j & 1]
        gain[mask] = sum(1 if set(e) & set(f) else -1 for e, f in combinations(part, 2))
    best = 0
    for count, blocks in enumerate(partitions(len(edges)), 1):
        best = max(best, sum(gain[s] for s in blocks))
    positive = sum(bool(set(e) & set(f)) for e, f in combinations(edges, 2))
    optimum = positive - best
    check(count == 115975 and optimum == 2*comb(5, 3)-5, "K5 optimum")
    print("K5 line graph partitions", count, "optimum", optimum)


if __name__ == "__main__":
    identities()
    partition_moments()
    line_graphs()
    print("MOMENT_LIFTS_CHECKS_PASSED")
