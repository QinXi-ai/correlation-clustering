"""Third check for the signed-triple lemma. Uses only the Python standard library.

Run from the project directory:
    python -I -S -O a2_prefix_manuscript_check.py
Add --mesh a1_search_results/a2_prefix_mesh.json to compare the JSON witness.

Read the bisections and reported counts from the paper's TeX files. Reconstruct
the full set of initial tetrahedra by successive exact convex clipping, then
substitute the leaf vertices into the rational formulas before multiplying out
the homogeneous polynomials. This check uses neither Bernstein transformations
nor finite differences. It verifies both sets of counts by exact division and
degree elevation. No output of any other checker is needed.
"""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
import json
from math import comb, factorial, lcm, prod
from pathlib import Path
import re

PAPER = Path(__file__).resolve().parent / "a2_four_thirds_paper"


def require(value, message):
    if not value:
        raise ValueError(message)


# Encode a monomial by four six-bit exponents. Products just add indices,
# since each resulting total degree is below 64.
X = (1 << 18, 1 << 12, 1 << 6, 1)


def times(a, b):
    ans = {}
    for i, u in a.items():
        for j, v in b.items():
            ans[i + j] = ans.get(i + j, 0) + u * v
    return {k: v for k, v in ans.items() if v}


@cache
def one(k):
    if not k:
        return {0: 1}
    return times(one(k - 1), {x: 1 for x in X})


class P:
    """Exact barycentric homogeneous polynomials with degree elevation."""

    def __init__(self, d, coeffs, den=1):
        self.d, self.p, self.den = d, coeffs, den
        require(0 <= d < 64 and den > 0, "polynomial degree or denominator")

    def up(self, d):
        require(d >= self.d, "degree cannot be lowered in an elevation")
        return self.p if d == self.d else times(self.p, one(d - self.d))

    def __neg__(self):
        return P(self.d, {k: -v for k, v in self.p.items()}, self.den)

    def __add__(self, b):
        b = conv(b)
        d, D = max(self.d, b.d), lcm(self.den, b.den)
        A, B = D // self.den, D // b.den
        p = {k: v * A for k, v in self.up(d).items()}
        for k, v in b.up(d).items():
            p[k] = p.get(k, 0) + v * B
        return P(d, {k: v for k, v in p.items() if v}, D)

    __radd__ = __add__

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return b + (-self)

    def __mul__(self, b):
        b = conv(b)
        return P(self.d + b.d, times(self.p, b.p), self.den * b.den)

    __rmul__ = __mul__

    def __truediv__(self, b):
        return self * Q(1, b)

    def __pow__(self, k):
        require(k >= 0, "negative exponent")
        if k == 0:
            return conv(1)
        if k == 1:
            return self
        if k % 2:
            return self * self ** (k - 1)
        h = self ** (k // 2)
        return h * h


def conv(b):
    if isinstance(b, P):
        return b
    require(isinstance(b, (int, Q)), "nonrational input")
    b = Q(b)
    return P(0, {0: b.numerator} if b else {}, b.denominator)


@cache
def keys(d):
    return sorted(one(d), reverse=True)


def strip(d, p):
    """Recover the exact affine degree by monic division by the sum of X."""
    if not p:
        return 0, {}
    while d:
        q = {}
        r = p.copy()
        for k in keys(d):
            if k < X[0]:
                break
            if v := r.pop(k, 0):
                e = k - X[0]
                q[e] = v
                for j in X[1:]:
                    r[e + j] = r.get(e + j, 0) - v
        if any(r.values()):
            break
        p = q
        d -= 1
    return d, p


beta = Q("2.248091")
require(beta == Q(131, 100) ** 3, "beta")
coeff = [540054274, 145829309, 26251914, 3544364, 382829, 34458, 2658]
z = Q(31, 231)
lo = 4 * sum(z**k / k for k in range(1, 16, 2))
hi = lo + 4 * z**17 / 17 / (1 - z * z)
for f in lo, hi:
    require([10**9 * f**k // factorial(k) for k in range(1, 8)] == coeff, "logarithm floors")
shift = Q(324541, 96000000000)
defect = Q(3, 500)
require(
    shift + sum(Q(v, 10**9) * Q(3, 2) ** k for k, v in enumerate(coeff)) == (beta - 1) * Q(2, 3),
    "offset",
)
b3 = Q(50979989, 50009400)


def L(x):
    return beta * x / 2 - Q("1.1368") * x**2 - Q(".1061") * x**3


def R(x):
    return beta * x / 2 + Q(".0931") * x**2 + b3 * x**3


def hit(x):
    return Q(".727") + Q("1.027724") * x - Q(".1883") * x**2


require(R(Q(".63")) == hit(Q(".28")) == 1, "threshold or hit junction")
require(
    beta / 2 - Q("1.2736") * Q(".67") - 3 * Q(".1061") * Q(".67") ** 2 == Q(".12784863"),
    "minimum bound",
)


def budget(y, plus):
    """Shifted budget and its negative derivative, by the product rule."""
    s = 2 - y
    p = sum(Q(v, 10**9) * s**k for k, v in enumerate(coeff))
    ps = sum(Q(k * v, 10**9) * s ** (k - 1) for k, v in enumerate(coeff) if k)
    if plus:
        p += shift
        offset = y - Q(1, 2)
        factor = (4 + 2 * (1 - 2 * y) * p) / 3 - defect * offset**2
        slope = (4 * p + 2 * (1 - 2 * y) * ps) / 3 + 2 * defect * offset
        return (1 - y) * factor, factor + (1 - y) * slope
    factor = (4 + (5 - 4 * y) * p) / 3 - defect
    return y * factor, -factor + y * (4 * p + (5 - 4 * y) * ps) / 3


def check_budgets():
    """Verify the derivative identities and the bound used for discretization."""

    def ordinary(p):
        # Restrict to (X0,X1,X2,X3)=(y,1-y,0,0) and expand in powers of y.
        out = [Q(0)] * (p.d + 1)
        for i in range(p.d + 1):
            v = Q(p.p.get(i * X[0] + (p.d - i) * X[1], 0), p.den)
            for j in range(p.d - i + 1):
                out[i + j] += v * comb(p.d - i, j) * (-1) ** j
        return out

    def derivative(values):
        return [i * values[i] for i in range(1, len(values))]

    total = 0
    for plus in (False, True):
        B, G = budget(P(1, {X[0]: 1}), plus)
        values = ordinary(B)
        first = derivative(values)
        require(ordinary(G) == [-x for x in first], "negative derivative coefficients")
        total += sum(map(abs, values + first + derivative(first)))
    require(total == Q(6922113139133, 144000000000) < 50, "budget coefficient bound")
    require(budget(Q(1), True) == (0, Q(123038094083, 144000000000)), "positive endpoint")
    require(budget(Q(1, 2), True) == (Q(2, 3), (8 + 4 * beta) / 9), "critical overlap")
    require(defect * Q(100, 131) ** 4 > Q(1, 500), "prefix saving")


check_budgets()


def params(y, k):
    if k in "ND":
        p = hit(y) if k == "N" else 1
        q = y**2 * (Q(".2925") + Q(".4092") * y)
        m = y * p + (1 - y) * q
        H = -Q(".7149") + Q(".7442") * y - Q(".5095") * y**2
        V = Q(".4114") - Q(".0677") * y - Q(".73") * y**2
        return p, q, 0, 0, m, H, 0, 0, 0, V
    x = 2 * y - 1
    q = -x if k == "L" else x
    if k == "L":
        r, eta = L(q), 0
        tail = Q(".2338") + Q(".5784") * q
        M, F = 1 - Q(".3269") * q, 1 + Q("1.2169") * q
    else:
        r, eta = (R(q) if k == "R" else 1), 1
        tail = Q(".1142") + Q(".0616") * q + Q(".0743") * q**2
        M, F = 1 + Q(".4142") * q, 1 - Q(".1936") * q
    H = (1 - r) * (1 + (2 + beta) * x / 12) + q * q * tail
    v = (y - Q(".815")) / Q(".185") if k == "T" else 0
    u = v * (Q(".1106") + Q(".0659") * v)
    return 1, 0, r, eta, y + r * (eta - y), H, M, F, u, 0


def evaluate(tags, tet, den, upper, choice):
    """Cyclic score times the product of copy denominators. No division by 1-y occurs."""
    y = [P(1, dict(zip(X, coord)), den) for coord in zip(*tet)]
    t = y[0] if upper else (y[1] + y[2] - 1 if all(b + c >= den for a, b, c in tet) else 0)
    positive = [k in "LRT" for k in tags]
    B, G = zip(*(budget(a, b) for a, b in zip(y, positive)))
    p, q, r, eta, m, H, M, F, u, V = zip(*(params(a, k) for a, k in zip(y, tags)))
    phi = [1 - a if k == "T" else 1 for a, k in zip(y, tags)]
    total = 0
    for i, j in combinations(range(3), 2):
        k = 3 - i - j
        a, b, c = y[i], y[j], y[k]
        K = t - a * b
        E = 0
        if positive[i] and positive[j]:
            if choice[i, j] == "i":
                least = r[i]
            elif choice[i, j] == "j":
                least = r[j]
            else:
                x = 1 - 2 * a
                v = 1 - 2 * b if tags[j] == "L" else 2 * b - 1
                least = L(v) - v * (x - v)
            J = (
                least * eta[i] * eta[j]
                + (r[i] - least) * eta[i] * b
                + (r[j] - least) * eta[j] * a
                + (1 - r[i] - r[j] + least) * t
            )
            E = least - r[i] * r[j]
        elif not positive[i] and not positive[j]:
            J = (
                t * p[i] * p[j]
                + (a - t) * p[i] * q[j]
                + (b - t) * q[i] * p[j]
                + (1 - a - b + t) * q[i] * q[j]
            )
        else:
            h, n = (i, j) if positive[i] else (j, i)
            J = r[h] * eta[h] * m[n] + (1 - r[h]) * (t * p[n] + (y[h] - t) * q[n])
        D = B[k] * (m[i] + m[j] - J) - (m[i] + m[j] - 2 * J if positive[k] else J)
        Qgram = Q(4, 3) * (
            H[i] * H[j] * K + M[i] * M[j] * E * K + F[i] * F[j] * E * (eta[i] - a) * (eta[j] - b)
        )
        Z = V[k] * (G[i] * (t - c * b) + G[j] * (t - c * a)) / 2 if tags[k] in "ND" else 0
        total += D - Qgram - Z
    total *= prod(phi)
    for i, j in combinations(range(3), 2):
        k = 3 - i - j
        if tags[k] == "T":
            total -= phi[i] * phi[j] * u[k] * (G[i] - G[j]) * (y[i] - y[j])
    d = 15 + tags.count("T")
    require(total.d <= d, "degree exceeded")
    elevated = total.up(d)
    require(min(elevated.values(), default=0) >= 0, "negative elevated coefficient")
    exact, lower = strip(total.d, total.p)
    require(min(lower.values(), default=0) >= 0, "negative actual-degree coefficient")
    return (
        exact,
        comb(exact + 3, 3),
        comb(exact + 3, 3) - len(lower),
        comb(d + 3, 3),
        comb(d + 3, 3) - len(elevated),
    )


def subtrees(token, tet, den=1200, depth=0):
    c = next(token, None)
    require(c is not None, "missing child")
    if c == ".":
        yield tet, den, depth
        return
    i, j = divmod(int(c, 16), 4)
    require(i < j < 4, "invalid split edge")
    for v in [j, i]:
        child = [tuple(2 * x for x in p) for p in tet]
        child[v] = tuple(x + y for x, y in zip(tet[i], tet[j]))
        yield from subtrees(token, child, 2 * den, depth + 1)


grid = 1200
pieces = {"L": (198, 600), "R": (600, 978), "T": (978, 1200), "N": (0, 336), "D": (336, 846)}
full = {"+": (198, 1200), "-": (0, 846)}
phases = [(-1, 1, 0, 0), (0, -1, 1, 0), (1, -1, -1, -grid)]
axes = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def f(p, v):
    return dot(p, v) - p[3]


def cross(u, v):
    return tuple(u[i - 2] * v[i - 1] - u[i - 1] * v[i - 2] for i in range(3))


def delta(u, v):
    return tuple(a - b for a, b in zip(u, v))


def volume6(a, b, c, d):
    return abs(dot(delta(a, d), cross(delta(b, d), delta(c, d))))


def mean(vs):
    return tuple(Q(sum(x), len(vs)) for x in zip(*vs))


def negate(x):
    return tuple(-t for t in x)


def edge(u, v, bounds):
    active = [p for p in bounds if f(p, u) == f(p, v) == 0]
    return any(any(cross(x[:3], y[:3])) for x, y in combinations(active, 2))


def clip(vs, h, bounds):
    """Keep every surviving vertex and every edge intersection with h=0.

    An edge is the intersection of two supporting planes with independent normals.
    The incoming solid is full-dimensional, so no strictly retained vertex means
    the next cell is lower-dimensional or empty.
    """
    retained = {v for v in vs if f(h, v) >= 0}
    if not any(f(h, v) > 0 for v in retained):
        return set()
    for a in retained.copy():
        av = f(h, a)
        if not av:
            continue
        for b in vs:
            bv = f(h, b)
            if bv >= 0 or not edge(a, b, bounds):
                continue
            retained.add(tuple(Q(av * y - bv * x, av - bv) for x, y in zip(a, b)))
    return retained


def poly(ranges, extra):
    vs = set(product(*ranges))
    bounds = []
    for axis, (lo, hi) in zip(axes, ranges):
        bounds.extend([axis + (lo,), negate(axis + (hi,))])
    for h in phases + extra:
        vs = clip(vs, h, bounds)
        if not vs:
            return None
        bounds.append(h)
    faces = {frozenset(v for v in vs if f(h, v) == 0) for h in bounds}
    faces = {s for s in faces if len(s) >= 3}
    return vs, bounds, faces


def area_fan(proof):
    # Use barycenters of both the full solid and each face.
    vs, bounds, faces = proof
    b = mean(vs)
    return sum(
        volume6(b, mean(F), u, v)
        for F in faces
        for u, v in combinations(F, 2)
        if edge(u, v, bounds)
    )


def stated(proof):
    """Coning rule in the appendix. The bisection table supplies vertex order."""
    vs, bounds, faces = proof
    apex = min(vs, key=lambda v: (-sum(len(F) - 2 for F in faces if v in F), v))
    for F in faces:
        if apex in F:
            continue
        q = min(F)
        for r, s in combinations(sorted(F - {q}), 2):
            if edge(r, s, bounds):
                require(volume6(apex, q, r, s), "flat initial tetrahedron")
                yield tuple(sorted((apex, q, r, s)))


def initial_mesh():
    expected = set()
    totals = Counter()
    npoly = 0
    for tags in map("".join, product(pieces, repeat=3)):
        cuts = {(0, 1, 1, grid)}
        for i, j in combinations(range(3), 2):
            if {tags[i], tags[j]} == {"L", "R"}:
                cuts.add(tuple(int(k in (i, j)) for k in range(3)) + (grid,))
        for signs in product((False, True), repeat=len(cuts)):
            extra = [h if keep else negate(h) for h, keep in zip(sorted(cuts), signs)]
            cell = poly([pieces[t] for t in tags], extra)
            if cell is None:
                continue
            npoly += 1
            v = 0
            for tet in stated(cell):
                require((tags, tet) not in expected, "repeated tetrahedron")
                expected.add((tags, tet))
                v += volume6(*tet)
            require(v == area_fan(cell), "incorrect coning volume")
            sign = "".join("-" if t in "DN" else "+" for t in tags)
            totals[sign] += v
    print(npoly, "cells", len(expected), "tetrahedra verified using clipping")
    for sign in map("".join, product("+-", repeat=3)):
        target = area_fan(poly([full[s] for s in sign], []))
        require(target == totals[sign], ("sign volume", sign))
        print(sign, target / (6 * grid**3))
    return expected


def table():
    src = (PAPER / "reproduction.tex").read_text(encoding="utf8")
    pts = {
        k: tuple(map(int, v.split(","))) for k, v in re.findall(r"([A-M])=\((\d+,\d+,\d+)\)", src)
    }
    rows = re.findall(r"([LRT]{3})\s*&\s*([A-M]{4})\s*&\s*([0-9b.]+)\s*&\s*([0-9b.]+)", src)
    require(len(pts) == 13 and len(rows) == 10, "bisection table dimensions")
    records = {}
    for tags, s, hi, lo in rows:
        order = tuple(pts[c] for c in s)
        key = (tags, tuple(sorted(order)))
        require(key not in records, "duplicate bisection row")
        records[key] = (order, (hi, lo))
    return records


def tests():
    records = table()
    for tags, vertices in sorted(initial_mesh()):
        # Clipping uses fractions. After verifying the printed lattice, do the
        # much larger polynomial convolutions with integer numerators only.
        require(all(x.denominator == 1 for v in vertices for x in v), "off-grid vertex")
        vertices = tuple(tuple(x.numerator for x in v) for v in vertices)
        tet, code = records.pop((tags, vertices), (vertices, (".", ".")))
        require(
            all(b + c >= grid for a, b, c in tet) or all(b + c <= grid for a, b, c in tet),
            "lower endpoint changes within a tetrahedron",
        )
        alts = {}
        for i, j in combinations(range(3), 2):
            if tags[i] in "ND" or tags[j] in "ND":
                continue
            if tags[j] == "T" or tags[i] == "R":
                alts[i, j] = ["i"]
            elif tags[j] == "R" and all(v[i] + v[j] >= grid for v in tet):
                alts[i, j] = ["i"]
            else:
                require(tags[i] == "L" and all(v[i] + v[j] <= grid for v in tet), "minimum branch")
                alts[i, j] = ["lo", "j"]
        choices = [dict(zip(alts, row)) for row in product(*alts.values())]
        yield tags, tet, choices, code
    require(not records, "unused printed bisections")


def compare_mesh(path, jobs):
    stored = {}
    for tags, vertices, his, los in json.loads(path.read_text("ascii")):
        tet = tuple(map(tuple, vertices))
        key = (tags, tuple(sorted(tet)))
        require(key not in stored, "duplicate JSON root")
        stored[key] = (tet, his, los)
    for tags, tet, choices, code in jobs:
        actual, his, los = stored.pop((tags, tuple(sorted(tet))))
        if code != (".", "."):
            require(tet == actual, "bisection vertex order")
        require(
            his == [code[0]] * len(choices) and los == [code[1]] * len(choices),
            "bisection mismatch",
        )
    require(not stored, "unused JSON roots")
    print("All JSON vertices and trees agree with the manuscript.")


def compare_counts(stats, maxd, maxdepth):
    src = (PAPER / "certificate.tex").read_text(encoding="utf8")
    lines = re.findall(r"^(0|1|2|3|Total)\s*&\s*([0-9,\s&]+)\\\\", src, flags=re.MULTILINE)
    counts = {n: tuple(int(x.strip().replace(",", "")) for x in s.split("&")) for n, s in lines}
    require(len(lines) == len(counts) == 5, "certificate table dimensions")
    total = sum(stats.values(), Counter())
    for n, row in [*sorted(stats.items()), ("Total", total)]:
        measured = (
            row["tetrahedra"],
            row["tests"],
            row["leaves"] - row["tests"],
            row["leaves"],
            row["expanded"],
            row["elevated"],
        )
        require(counts[str(n)] == measured, ("printed counts", n, measured))
        print(n, dict(row))
    zeros = [
        int(z.replace(",", "")) for z in re.findall(r"with\s+([\d,]+)\s+zero coefficients", src)
    ]
    require(zeros == [total["zeros"], total["zeros2"]], "printed zero counts")
    require(f"actual degree, at most {maxd}," in src, "printed maximum degree")
    require(maxdepth == 9 and "maximum subdivision depth is nine" in src, "printed maximum depth")
    print(
        "Verified both coefficient counts, all signs, maximum degree",
        maxd,
        "and maximum depth",
        maxdepth,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mesh", type=Path, help="Optional comparison with the JSON witness")
    args = parser.parse_args()
    jobs = list(tests())
    if args.mesh:
        compare_mesh(args.mesh, jobs)
    stats = defaultdict(Counter)
    maxd = maxdepth = 0
    for tags, tet, choices, code in jobs:
        row = stats[sum(k in "ND" for k in tags)]
        row["tetrahedra"] += 1
        for upper, tree in zip([True, False], code):
            for choice in choices:
                row["tests"] += 1
                it = iter(tree)
                for v, den, depth in subtrees(it, tet):
                    try:
                        d, n, z0, n2, z2 = evaluate(tags, v, den, upper, choice)
                    except ValueError as err:
                        raise ValueError((tags, v, den, upper, choice)) from err
                    maxd, maxdepth = max(maxd, d), max(maxdepth, depth)
                    row.update(leaves=1, expanded=n, zeros=z0, elevated=n2, zeros2=z2)
                require(next(it, None) is None, "trailing bisections")
    compare_counts(stats, maxd, maxdepth)


if __name__ == "__main__":
    main()
