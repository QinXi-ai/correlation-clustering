"""Exact checks of L_triangle on line graphs of K_8, K_9 and K_10.

Run with python -I -S -B a2_line_moment_check.py (Python 3.10+).
No input files, floating-point arithmetic, numerical SDP solver or third-party
packages are used. These finite checks do not establish the theorem for all m.
"""

from collections import Counter
from fractions import Fraction as Q
from functools import cache, total_ordering
from itertools import combinations, combinations_with_replacement
from math import comb, isqrt


def check(ok, *context):
    if not ok:
        raise AssertionError(context)


def radical(D):
    """Return sqrt(D) in the positive real embedding of Q(sqrt(D))."""
    check(D > 0 and isqrt(D)**2 != D, "expected a positive nonsquare", D)

    @total_ordering
    class Number:
        __slots__ = ("a", "b")

        def __init__(self, a, b=0):
            self.a, self.b = Q(a), Q(b)

        def __repr__(self):
            return f"({self.a} + ({self.b}) sqrt({D}))"

        def __eq__(self, other):
            if isinstance(other, Number):
                return self.a == other.a and self.b == other.b
            return self.b == 0 and self.a == other

        def __lt__(self, other):
            diff = self - other
            a, b = diff.a, diff.b
            # Compare magnitudes by squaring only when signs differ.
            if b < 0:
                return a < 0 or a*a < D*b*b
            return a < 0 and a*a > D*b*b

        def __neg__(self):
            return Number(-self.a, -self.b)

        def __add__(self, other):
            if isinstance(other, Number):
                return Number(self.a + other.a, self.b + other.b)
            return Number(self.a + other, self.b)

        __radd__ = __add__

        def __sub__(self, other):
            return self + (-other)

        def __rsub__(self, other):
            return -self + other

        def __mul__(self, other):
            if isinstance(other, Number):
                return Number(self.a*other.a + D*self.b*other.b,
                              self.a*other.b + self.b*other.a)
            return Number(self.a*other, self.b*other)

        __rmul__ = __mul__

        def __truediv__(self, rational):
            return self * Q(1, rational)

    root = Number(0, 1)
    check(root * root == D and isqrt(D) < root < isqrt(D) + 1, "radical", D)
    return root


def psd_slack(d, y, p, q):
    cross = (p + (d - 1) * q) / d - y*y
    return y * (1 - y) - (p - y*y) + 2 * cross


def check_variance_identity(d):
    """Verify the sum of squares for arbitrary left and right vectors L_k, R_k.

    Multiply the slack by 2*d^3. The square terms are the d vectors
    d*(L_k - R_k) - sum_j(L_j - R_j), plus d copies of sum_j(L_j + R_j).
    Form the coefficient matrix in order L_0,...,L_{d-1},R_0,...,R_{d-1}.
    """
    columns = [tuple(sign * (d * (j == k) - 1) for k in range(d))
               for sign in (1, -1) for j in range(d)]
    for a, b in combinations_with_replacement(range(2*d), 2):
        coeff = dot(columns[a], columns[b]) + d
        if a // d == b // d:
            expected = d*d if a == b else 0
        else:
            # Off-diagonal entries occur twice. The matching third vertices
            # have cross inner product p-y^2, and the others have q-y^2.
            expected = 2*d - d*d * (a % d == b % d)
        check(coeff == expected, "variance identity", d, a, b)


def check_lower_bound(d, z, mu):
    """Check a nonnegative decomposition of slope * (z - y + mu*r).

    S = psd_slack is half the sum of the variance of W_i - W_j over
    the third vertex and the squared norm of A_ij + A_ji. The remaining
    linear slacks come from a host triangle and a three-edge path.
    """
    check_variance_identity(d)
    slope = 8 * z + 1 - Q(6, d)
    path_weight = 4 * (1 - Q(1, d))
    triangle_weight = 2 * (1 - Q(2, d))
    r_weight = mu * slope - path_weight
    check(slope > 0 and min(path_weight, triangle_weight, r_weight) >= 0,
          "lower bound multipliers", d)

    # Both sides belong to span{1, y, y^2, p, q, r}. These six evaluations
    # determine all coefficients, even though the test points need not be feasible.
    probes = [(0, 0, 0, 0), (1, 0, 0, 0), (2, 0, 0, 0),
              (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
    for probe in probes:
        y, p, q, r = map(Q, probe)
        rhs = (4 * (y - z) * (y - z) + r_weight * r + 2 * psd_slack(d, y, p, q)
               + triangle_weight * (p - (3 * y - 1) / 2) + path_weight * (r - q))
        check(slope * (z - y + mu * r) == rhs, "lower bound identity", d, probe)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def residual_block(items, triples, d):
    """Integer rows for the kernel of pair-versus-triple incidence.

    Row T at coordinate U depends only on |T intersect U|. The Gram
    computation below also verifies H H^T = scale * H for the symmetric
    row matrix H. Thus H/scale is an orthogonal projection.
    """
    coeff = (-6, 2 * (d - 3), -(d - 2) * (d - 3), (d - 1) * (d - 2) * (d - 3))
    rows = {T: tuple(coeff[len(T & U)] for U in triples) for T in triples}
    for e in items:
        incident = [rows[T] for T in triples if e <= T]
        check(len(incident) == d and all(sum(col) == 0 for col in zip(*incident, strict=True)),
              "residual zero sum", e)
    scale = d * (d - 1) * (d - 2)
    check(len(triples) * coeff[3] == scale * (len(triples) - len(items)),
          "projection trace")
    inner = {}
    for T, U in combinations_with_replacement(triples, 2):
        value = dot(rows[T], rows[U])
        check(value == scale * coeff[len(T & U)], "projection identity", T, U)
        inner[T, U] = inner[U, T] = value
    return inner, scale * coeff[3]


def check_cover(m, items, pairs, y):
    columns = [(y, {i for i, e in enumerate(items) if v in e}) for v in range(m)]
    columns += [(1 - 2 * y, {i}) for i in range(len(items))]
    check(all(mass >= 0 and S for mass, S in columns), "cover columns")
    for i in range(len(items)):
        check(sum(mass for mass, S in columns if i in S) == 1, "cover row", i)
    marginals = {}
    for i, j in pairs:
        value = sum(mass for mass, S in columns if i in S and j in S)
        check(value == (y if items[i] & items[j] else 0), "cover pair", i, j)
        marginals[i, j] = value
    return marginals


def make_gram(m, items, pairs, triples, y, u):
    """Give the signed Gram matrix as a sum of three explicit Gram blocks.

    The blocks are the constant direction, a centered simplex and a residual.
    Only squared scale factors are needed, so all entries stay in Q(sqrt(D)).
    """
    d = m - 2
    residual, norm = residual_block(items, triples, d)
    simplex = [tuple(m * (i == j) - 1 for j in range(m)) for i in range(m)]
    denom = 2 * (d - 1) * m
    main_norm = u * Q(3 * d - 2, 4 * (d - 1))
    sigma = y * (1 - y) - main_norm
    check(u > 0 and sigma >= 0 and norm > 0, "Gram block weights", m, sigma)
    main_weight = u / (denom * denom)
    residual_weight = sigma / norm

    # For a positive pair f, (a,T) encodes W_f as the direct sum of a
    # and residual row T with the square roots of the two weights above.
    # The constant has index (). A negative pair has zero indicator vector.
    rows = {(): ("unit", (), None)}
    for f in pairs:
        e, g = (items[k] for k in f)
        if e.isdisjoint(g):
            rows[f] = ("negative", (), None)
            continue
        i, = e & g
        T = e | g
        a = tuple(2 * (d - 1) * simplex[i][k] - d * sum(simplex[j][k] for j in T)
                  for k in range(m))
        check(main_weight * dot(a, a) == main_norm, "simplex norm", f)
        rows[f] = ("positive", a, T)

    # The signed event is (2*y_f - 1) h + 2 W_f. Cache by integer inner
    # products independently of the classification of item triangles.
    height = {"unit": 1, "negative": -1, "positive": 2 * y - 1}

    @cache
    def combine(s, t, main_dot, residual_dot):
        value = (height[s] * height[t]
                 + 4 * (main_weight * main_dot + residual_weight * residual_dot))
        check(-1 <= value <= 1, "Gram range", s, t, value)
        return value

    def gram(f, g):
        s, a, T = rows[f]
        t, b, U = rows[g]
        if T is None or U is None:
            return combine(s, t, 0, 0)
        return combine(s, t, dot(a, b), residual[T, U])

    return gram, rows


def check_triangles(m, items, marginals, gram, y, p, u):
    # The coordinates are (constant, ab, ac, bc). List the five actual
    # partitions as signed outcomes, then compute their moments directly.
    outcomes = ((1, 1, 1, 1), (1, 1, -1, -1), (1, -1, 1, -1),
                (1, -1, -1, 1), (1, -1, -1, -1))
    positions = tuple(combinations_with_replacement(range(4), 2))

    @cache
    def law(kind, positive):
        rates = tuple(y if pos else 0 for pos in positive)
        joined = p if kind == "cycle" else u if kind == "star" else 0
        weights = (joined, *(rate - joined for rate in rates), 1 - sum(rates) + 2 * joined)
        check(min(weights) >= 0 and sum(weights) == 1, "partition law", kind, rates)
        for j, rate in enumerate(rates, 1):
            recovered = sum(w for w, row in zip(weights, outcomes, strict=True) if row[j] == 1)
            check(recovered == rate, "restricted law", kind, j)
        return tuple(sum(w * row[i] * row[j] for w, row in zip(weights, outcomes, strict=True))
                     for i, j in positions)

    counts = Counter()
    for a, b, c in combinations(range(len(items)), 3):
        e, f, g = items[a], items[b], items[c]
        indices = ((), (a, b), (a, c), (b, c))
        positive = (bool(e & f), bool(e & g), bool(f & g))
        if len(e | f | g) == 3:
            kind = "cycle"
        elif e & f & g:
            kind = "star"
        else:
            kind = ("matching", "one", "path")[sum(positive)]
        counts[kind] += 1
        target = law(kind, positive)
        for k, pos in enumerate(positive, 1):
            check(marginals[indices[k]] == (y if pos else 0), "triangle overlap", a, b, c)
        for (i, j), expected in zip(positions, target, strict=True):
            value = gram(indices[i], indices[j])
            check(value == expected, "triangle Gram mismatch", a, b, c, i, j, value, expected)

    check(counts == Counter(cycle=comb(m, 3), star=m * comb(m - 1, 3),
                            path=12 * comb(m, 4), one=3 * comb(m, 3) * comb(m - 3, 2),
                            matching=15 * comb(m, 6)), "host types", m, counts)
    return counts


def check_equality(m, items, gram, rows, y, p):
    """Test equality in the symmetrized PSD bound at every host edge ij."""
    d = m - 2
    item_id = {e: i for i, e in enumerate(items)}
    for h, edge in enumerate(items):
        i, j = sorted(edge)
        other = [k for k in range(m) if k not in edge]

        def arms(v):
            return [tuple(sorted((h, item_id[frozenset((v, k))]))) for k in other]

        left, right = arms(i), arms(j)
        differences = set()
        sums = [0] * m
        for third, a, b in zip(other, left, right, strict=True):
            _, x, T = rows[a]
            _, w, U = rows[b]
            check(T == U == edge | {third}, "common residual", edge, a, b)
            differences.add(tuple(s - t for s, t in zip(x, w, strict=True)))
            for k in range(m):
                sums[k] += x[k] + w[k]
        # The residual differences cancel pointwise. The residual sum vanishes
        # by the incidence check. These two tests cover the simplex coordinates.
        check(len(differences) == 1 and not any(sums), "zero PSD slack", edge)
        mean_signed = sum(gram(a, b) for a in left for b in right) / (d*d)
        mean_centered = (mean_signed - (2*y - 1) * (2*y - 1)) / 4
        check(mean_centered == p / d - y*y, "cross mean at q = 0", edge)
        check(p - y*y - 2 * mean_centered == y * (1 - y), "tight PSD bound", edge)


def run(m):
    d = m - 2
    items = tuple(map(frozenset, combinations(range(m), 2)))
    triples = tuple(map(frozenset, combinations(range(m), 3)))
    pairs = tuple(combinations(range(len(items)), 2))
    P = sum(bool(items[i] & items[j]) for i, j in pairs)
    negatives = len(pairs) - P
    mu = Q(negatives, P)
    check(P == 3 * comb(m, 3) and mu == Q(d - 1, 4), "pair counts", m)

    D = (d - 6)**2 + 16 * d * (d - 2)
    y = (6 - d + radical(D)) / (8 * d)
    check(4 * y*y + (1 - Q(6, d)) * y - (1 - Q(2, d)) == 0, "root equation", m)
    check(Q(1, 3) < y < Q(1, 2), "root range", m)
    check_lower_bound(d, y, mu)
    p, u = (3 * y - 1) / 2, (1 - y) / 2
    check(psd_slack(d, y, p, 0) == 0, "PSD slack at candidate", m)
    marginals = check_cover(m, items, pairs, y)
    cost = sum(1 - marginals[i, j] if items[i] & items[j] else marginals[i, j]
               for i, j in pairs)
    check(cost == P * (1 - y), "cover objective", m)
    gram, rows = make_gram(m, items, pairs, triples, y, u)
    entries = 0
    for a, b in combinations_with_replacement(rows, 2):
        value = gram(a, b)  # range tested for every distinct block product
        entries += 1
        if a == b:
            check(value == 1, "Gram diagonal", a)
        elif not a:
            check(value == 2 * marginals[b] - 1, "constant index", b)
    check(entries == comb(len(pairs) + 2, 2), "upper triangle size", m)
    counts = check_triangles(m, items, marginals, gram, y, p, u)
    check_equality(m, items, gram, rows, y, p)
    print(f"K_{m}  P={P}  Q={negatives}  L_triangle/P=({9*d-6}-sqrt({D}))/{8*d}")
    print(f"  {sum(counts.values())} item triples, {entries} upper-triangular Gram entries, "
          f"{len(items)} tight edge inequalities")


if __name__ == "__main__":
    for size in (8, 9, 10):
        run(size)
    print("Exact checks of the lower bound, cover, triangle laws and PSD construction "
          "for these three instances only.")
    print("LINE_MOMENT_CHECKS_PASSED")
