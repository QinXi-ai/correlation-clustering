"""Integer Bernstein coordinates on a rational tetrahedron.

The vector entry at k is the coefficient of x^k multiplied by k!
in the homogenized polynomial. A common positive factor is irrelevant.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import factorial, gcd, lcm, prod


@lru_cache(None)
def indices(d):
    return tuple((a, b, c, d-a-b-c)
                 for a in range(d+1)
                 for b in range(d+1-a)
                 for c in range(d+1-a-b))


@lru_cache(None)
def positions(d):
    return {k: i for i, k in enumerate(indices(d))}


@lru_cache(None)
def lines(d, i, j):
    """Index all lines parallel to edge ij, in order of increasing k_j."""
    pos = positions(d)
    out = []
    for k in indices(d):
        if k[j]:
            continue
        z = list(k)
        line = []
        for a in range(k[i]+1):
            z[i], z[j] = k[i]-a, a
            line.append(pos[tuple(z)])
        out.append(tuple(line))
    return tuple(out)


def homogeneous(poly, degree=None):
    d = max(map(sum, poly), default=0) if degree is None else degree
    pos = positions(d)
    scale = lcm(*(v.denominator for v in poly.values()))
    coeff = [0]*len(pos)
    for a, v in poly.items():
        k = a+(d-sum(a),)
        coeff[pos[k]] = v.numerator*(scale//v.denominator)*prod(map(factorial, k))
    return d, coeff


@lru_cache(None)
def transform(tet):
    """Factor the matrix with columns (vertex,1) by row elimination.

    A <- L A is paired with P(x) <- P(L^{-1} x). The final diagonal
    substitution can use integer entries after common positive scaling.
    """
    rows = [list(x) for x in zip(*tet)]+[[F(1)]*4]
    ops = []
    for j in range(4):
        pivot = next(i for i in range(j, 4) if rows[i][j])
        if pivot != j:
            rows[pivot], rows[j] = rows[j], rows[pivot]
            ops.append((pivot, j, None))
        for i in range(4):
            if i == j or not rows[i][j]:
                continue
            r = F(rows[i][j], rows[j][j])
            rows[i] = [a-r*b for a, b in zip(rows[i], rows[j])]
            ops.append((i, j, r))
    denom = lcm(*(rows[i][i].denominator for i in range(4)))
    diag = tuple(int(rows[i][i]*denom) for i in range(4))
    if not all(diag):
        raise ValueError("degenerate tetrahedron")
    return tuple(ops), diag


def localize(data, tet):
    d, coords = data
    v = coords.copy()
    ops, diag = transform(tet)
    for i, j, r in ops:
        if r is None:
            for line in lines(d, i, j):
                for u, w in zip(line[:len(line)//2], reversed(line)):
                    v[u], v[w] = v[w], v[u]
            continue
        # For x_i <- x_i + r x_j the kth transformed entry on a line is
        # sum_l binom(k,l) r^(k-l) v_l. This is Pascal's recursion.
        p, q = r.numerator, r.denominator
        scales = [q**k for k in range(d+1)]
        for line in lines(d, i, j):
            a = [v[u]*scales[k] for k, u in enumerate(line)]
            for h in range(1, len(a)):
                for k in range(len(a)-1, h-1, -1):
                    a[k] += p*a[k-1]
            for k, u in enumerate(line):
                v[u] = a[k]*scales[d-k]
    powers = [[n**j for j in range(d+1)] for n in diag]
    for j, (x, y, z, w) in enumerate(indices(d)):
        v[j] *= powers[0][x]*powers[1][y]*powers[2][z]*powers[3][w]
    scale = gcd(*v) or 1
    return d, [x//scale for x in v]


def split(data, i, j, ratio=F(1, 2)):
    """de Casteljau subdivision along edge ij, omitting positive divisors."""
    d, coeff = data
    p, q = ratio.numerator, ratio.denominator
    if not (0 <= i < j < 4 and 0 < p < q):
        raise ValueError((i, j, ratio))
    scales = [q**(d-k) for k in range(d+1)]
    left, right = [0]*len(coeff), [0]*len(coeff)
    for line in lines(d, i, j):
        a = [coeff[k] for k in line]
        for h in range(len(line)):
            left[line[h]] = a[0]*scales[h]
            right[line[-1-h]] = a[-1]*scales[h]
            a = [(q-p)*x+p*y for x, y in zip(a, a[1:])]
    return (d, left), (d, right)


def split_tet(tet, i, j, ratio=F(1, 2)):
    v = tuple((1-ratio)*a+ratio*b for a, b in zip(tet[i], tet[j]))
    return (tet[:j]+(v,)+tet[j+1:], tet[:i]+(v,)+tet[i+1:])


def evaluate(data, weights):
    d, v = data
    return sum(F(x, prod(map(factorial, k))) *
               prod(w**a for w, a in zip(weights, k))
               for k, x in zip(indices(d), v) if x)


def selftest():
    from a2_prefix_polys import Y, envelopes
    from a2_prefix_domain import cells
    for tags in ('LRR', 'DDT', 'DRT', 'DTT', 'LLL', 'TTT'):
        _, tet = next(cells(tags))
        for p in (Y[1]-Y[0], (Y[2]+2*Y[1]-1)**5+Y[0]**3,
                  *envelopes(tags, 'high', tet)):
            data = localize(homogeneous(p), tet)
            i, j, r = 1, 3, F(2, 5)
            for c, t in [(data, tet), *zip(split(data, i, j, r),
                                           split_tet(tet, i, j, r))]:
                pairs = []
                for q in ((1, 1, 1, 1), (2, 7, 1, 3), (5, 0, 8, 3), (1, 2, 0, 0)):
                    point = [sum(x*w for x, w in zip(row, q))/sum(q) for row in zip(*t)]
                    pairs.append((p.at(point)*sum(q)**c[0], evaluate(c, q)))
                if (any(x*b != y*a for (x, y), (a, b) in combinations(pairs, 2))
                    or any((x > 0)-(x < 0) != (y > 0)-(y < 0) for x, y in pairs)):
                    raise ValueError((tags, pairs))
    print("Bernstein transform and subdivision checks passed")


if __name__ == '__main__':
    from pathlib import Path
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    selftest()
