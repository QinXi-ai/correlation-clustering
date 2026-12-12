"""Exact boundary checks for triangle laws and the approximate Gram matrix.

Run with python -I -S -B a2_moment_triangle_check.py. Standard library only.

The checks concern an ambiguous hard triangle T=(0,1,2) and up to two
other vertices. They certify the following implications at the parameters
below, for all real-valued marginals in the specified good-pair intervals.

* A vertex good to T cannot have just one positive neighbor in T.
* A member of C cannot have a good positive pair to a vertex good negative
  to all of T.
* On a good negative pair x,w in C, the squared normalized distance from
  the vector for X_0x to the NEGATIVE of the vector for X_0w is at most
  (2t + 2 tau + eps/2)/(1 + eps). A repeated endpoint 00 means the
  constant bit. The positive-pair bound follows on a single triple.

Only three-vertex partitions are enumerated. The four- and five-vertex
cases enumerate pair TYPES, without assuming any joint law there. Each
propagation step is an upper bound on a whole interval, not a grid test.
The procedure can fail to prove an implication, in which case it raises
an error. A surviving case does not assert feasibility of the full SDP.
The last checks concern the numerical distance bounds and the separation
of the contracted block types.
The graph counting and the final rounding are outside this certificate.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product


# All probability endpoints are integers divided by S. Since eps=10^-28,
# the numerator of d^2=(delta+eps/2)/(1+eps) is S*delta+1 over D=S+2.
S = 2 * 10**28
D = S + 2
TOL = S // 10**7
TAU = TOL // 100
GAMMA = 48 * TOL
OPPOSITE = 2 * TOL + 2 * TAU + 1
INTERVALS = {"H": (S // 2 - TOL, S // 2 + TOL),
             "E": (S - TAU, S), "N": (0, TAU)}
TRI = (0, 1, 2)
EDGES = tuple(combinations(TRI, 2))
CONTACTS = tuple(c for c in product("HNE", repeat=3) if c.count("N") < 3)


def check(ok, *context):
    if not ok:
        raise AssertionError(context)


def triangle_identities():
    """Check the initial inequalities on all five atoms of one triangle."""
    patterns = {(int(a == b), int(a == c), int(b == c))
                for a, b, c in product(TRI, repeat=3)}
    check(len(patterns) == 5)
    for f, g, h in patterns:
        check(f + g <= 1 + h)
        check(int(f != g) <= 1 - h)
        check(int(f == g) <= 1 - f - g + 2 * h)
        check(int(f != g) - int(f != h) == g - h)
    # For good positive xw, transitivity gives the second inequality above
    # with f=0x, g=0w and h=xw. If x=0 it holds with equality.
    check(S - 2 * TAU > S // 2 + TOL)
    check((S - TAU) + (S // 2 - TOL) > S + TAU)


def certify(n, types, target=None):
    """Index zero of the matrix is the constant vector, not vertex zero."""
    check(set(types) == set(combinations(range(n), 2)))
    idx = {edge: i for i, edge in enumerate(types, 1)}
    vertices = range(len(idx) + 1)
    # up[i][j][s]/D bounds ||u_i - (-1)^s u_j||^2 / 4.
    # No initial value for two disjoint pairs uses any triangle law.
    up = [[[D, D] for _ in vertices] for _ in vertices]

    def tighten(i, j, sign, bound):
        if bound < up[i][j][sign]:
            up[i][j][sign] = up[j][i][sign] = bound

    for i in vertices:
        tighten(i, i, 0, 0)
    for edge, i in idx.items():
        lo, hi = INTERVALS[types[edge]]
        tighten(0, i, 0, S - lo + 1)
        tighten(0, i, 1, hi + 1)

    hard_triangles = []
    for triple in combinations(range(n), 3):
        edges = list(combinations(triple, 2))
        for k, h in enumerate(edges):
            f, g = edges[k - 1], edges[k - 2]
            low_f = INTERVALS[types[f]][0]
            low_g = INTERVALS[types[g]][0]
            low_h, high_h = INTERVALS[types[h]]
            if low_f + low_g > S + high_h:
                return "triangle"
            i, j = idx[f], idx[g]
            tighten(i, j, 0, S - low_h + 1)
            tighten(i, j, 1, S - low_f - low_g + 2 * high_h + 1)
        if all(types[e] == "H" for e in edges):
            hard_triangles.append(tuple(combinations([idx[e] for e in edges], 2)))

    if target is not None:
        x, w = target
        check(types[x, w] == "N")
        label_x = 0 if x == 0 else idx[0, x]
        label_w = 0 if w == 0 else idx[0, w]

    # No fixed-point assumption. Every individual update is valid. Eight
    # sweeps give a finite search budget, and an unresolved pattern fails.
    for _ in range(8):
        for pairs in hard_triangles:
            # On one triple, delta(f,g)-delta(f,h)=y_g-y_h.
            least = min(up[i][j][0] for i, j in pairs)
            for i, j in pairs:
                tighten(i, j, 0, least + 2 * TOL)
        for k in vertices:
            for i, j in combinations(vertices, 2):
                # Either sign of the intermediate vector is allowed.
                # Squared triangle bound (a+b)^2 <= 2(a^2+b^2).
                a, b = up[i][k]
                c, d = up[k][j]
                tighten(i, j, 0, 2 * min(a + c, b + d))
                tighten(i, j, 1, 2 * min(a + d, b + c))
        # Squared distances to a vector and its negative sum to one.
        if any(sum(up[i][j]) < D for i, j in combinations(vertices, 2)):
            return "vector"
        maximum = max(up[idx[f]][idx[g]][0] for f, g in combinations(EDGES, 2))
        if maximum * S < GAMMA * D:
            return "unambiguous"
        if target is not None and up[label_x][label_w][1] <= OPPOSITE:
            return "opposite"
    raise AssertionError(("unresolved", types, target))


def boundary_patterns():
    counts = {name: Counter() for name in ("private", "boundary", "inside4", "inside5")}
    for cx in CONTACTS:
        base = dict.fromkeys(EDGES, "H") | {(i, 3): cx[i] for i in TRI}
        if cx.count("N") == 2:
            counts["private"][certify(4, base)] += 1
        # When x belongs to T the boundary claim holds by definition.
        # Inside C, a negative pair can have at most one endpoint in T.
        for i in TRI:
            if cx[i] == "N":
                counts["inside4"][certify(4, base, (i, 3))] += 1
        for kind in "HE":
            types = base | {(i, 4): "N" for i in TRI} | {(3, 4): kind}
            counts["boundary"][certify(5, types)] += 1
        for cw in CONTACTS:
            types = base | {(i, 4): cw[i] for i in TRI} | {(3, 4): "N"}
            counts["inside5"][certify(5, types, (3, 4))] += 1
    total = Counter()
    for name, expected in (("private", 6), ("boundary", 52),
                           ("inside4", 24), ("inside5", 676)):
        check(sum(counts[name].values()) == expected, name, counts[name])
        print(name, expected, dict(sorted(counts[name].items())))
        total.update(counts[name])
    check(total == {"triangle": 672, "vector": 35, "unambiguous": 23, "opposite": 28},
          total)
    print("contact patterns", sum(total.values()), dict(sorted(total.items())))


def distance_bounds():
    """Check the manuscript's rounded constants without evaluating roots."""
    t, tau, gamma = (Fraction(k, S) for k in (TOL, TAU, GAMMA))
    easy, neg, pos = map(Fraction, (".11", "1.43", ".71"))
    # The easy and negative constants multiply sqrt(t).
    check(TAU + 1 < D * easy**2 * t)
    check(OPPOSITE < D * neg**2 * t)
    check(S // 2 + TOL + 1 < D * pos**2)
    check(Fraction(".5") + 5 * t + Fraction(1, S) < Fraction(".51"))
    check(tau * (Fraction(".5") - tau)**2 > (Fraction(".5") - t) * t**2)
    check((2 * neg)**2 < Fraction("8.18"))
    check((4 * Fraction("10.18") + 2) * t < gamma)
    check((2 * neg + Fraction("3.9"))**2 * t < gamma - 2 * t)
    check(Fraction("3.9")**2 > 11)
    check((3 * neg)**2 * t + Fraction(".51") < 1)
    # Passing from a cross pair to representatives adds at most four
    # block radii. Opposite drift after three steps is below 6 sqrt(t).
    check(neg + 4 * easy < 2)
    check((4 * easy)**2 * t < (Fraction(".72") - pos)**2)
    check(Fraction(".72")**2 + 36 * t < 1)
    print("distance and contracted block bounds verified")


if __name__ == "__main__":
    triangle_identities()
    boundary_patterns()
    distance_bounds()
    print("MOMENT_TRIANGLE_CHECKS_PASSED")
