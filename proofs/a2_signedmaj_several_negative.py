"""Independent companion check for exactly two or three negative pairs."""
from fractions import Fraction as F
from itertools import product
from math import comb

from a2_signedmaj_one_negative import (
    V, HIGH, HIT, LOW, SWITCH, Poly, budget, check_parameters, degree,
    determinant, polynomial, positive, require, tetrahedra,
)


def profile(x, index, neg):
    cost, g = budget(x, neg)
    if neg:
        p = V[12] + F(1027724, 10**6)*x + V[13]*x*x if index == 0 else 1
        q = x*x*(V[14]+V[15]*x)
        m = x*p+(1-x)*q
        return cost, g, p, q, m, polynomial(x, V[16:19]), 0, polynomial(x, V[19:22])
    m, r, forced, h, _, _, u = positive(x, index)
    # Here the two arms are never both positive. Integrating over the
    # threshold on a positive arm gives the following hit and miss rates.
    return cost, g, 1-r+forced*r, forced*r, m, h, u, 0


def formula(values, t, pieces, number):
    signed = (number == 3, True, True)
    cols = tuple(profile(x, i, s) for x, i, s in zip(values, pieces, signed))
    result = 0
    for k, y in enumerate(values):
        a, b = values[k-2], values[k-1]
        _, ga, pa, qa, ma, ha, _, _ = cols[k-2]
        _, gb, pb, qb, mb, hb, _, _ = cols[k-1]
        budget_y, _, _, _, _, _, _, weight = cols[k]
        both = t*pa*pb + (a-t)*pa*qb + (b-t)*qa*pb + (1-a-b+t)*qa*qb
        decide = ma+mb-both
        result += budget_y*decide - (both if signed[k] else decide-both)
        result -= F(4, 3)*(t-a*b)*ha*hb
        result -= weight*(ga*(t-y*b)+gb*(t-y*a))/2
    if number == 2 and pieces[0] == 2:
        x, a, b = values
        result = result*(1-x) - cols[0][6]*(cols[1][1]-cols[2][1])*(a-b)
    return result


def geometry(number):
    neg = (F(0), HIT, HIGH)
    pos = (LOW, F(1, 2), SWITCH, F(1))
    axes = (pos if number == 2 else neg, neg, neg)
    for pieces in product(*(range(len(axis)-1) for axis in axes)):
        if pieces[1] > pieces[2] or (number == 3 and pieces[0] > pieces[1]):
            continue
        # Sort the two negative arms a <= b. The opposite overlap is x,
        # ordered x <= a in the all-negative case.
        constraints = [((0, 1, -1), 0)]
        for d, (axis, index) in enumerate(zip(axes, pieces)):
            e = tuple(int(d == i) for i in range(3))
            constraints.extend([(e, axis[index+1]), (tuple(-v for v in e), -axis[index])])
        for x_first in ((True,) if number == 3 else (True, False)):
            sign = 1 if x_first else -1
            cut = [((sign, -sign, 0), 0), ((-sign, sign, 1), 1)]
            plane = (0, 1, 1) if x_first else (1, 0, 1)
            for side in (1, -1):
                bound = (tuple(side*v for v in plane), side)
                for tet in tetrahedra(constraints + cut + [bound]):
                    yield pieces, x_first, side, tet


def run(number):
    require(number in (2, 3), number)
    cells = list(geometry(number))
    vol = sum(determinant(tet) for _, _, _, tet in cells)/6
    if number == 3:
        expected = HIGH**3/6 - (2*HIGH-1)**3/12
    else:
        expected = ((1-LOW)*HIGH**2 - (2*HIGH-1-LOW)**3/6 - HIGH**3/3)/2
    require(vol == expected, ("volume", vol, expected))
    count = nonzero = max_degree = 0
    for pieces, x_first, side, tet in cells:
        x, a, b = values = tuple(map(Poly.linear, zip(*tet)))
        small, large = (x, a) if x_first else (a, x)
        point = tuple(sum(u)/4 for u in zip(*tet))
        for upper in (False, True):
            t = small if upper else (large + b - 1 if side < 0 else 0)
            p = formula(values, t, pieces, number)
            require(all(degree(key) == p.d and val > 0 for key, val in p.coeff.items()),
                    ("invalid polynomial", pieces, x_first, side, tet, upper))
            lo = max(F(0), sum(point)-min(point)-1)
            value = formula(point, min(point) if upper else lo, pieces, number)
            require(value == F(sum(p.coeff.values()), p.q*4**p.d), "centroid")
            count += comb(p.d+3, 3)
            nonzero += len(p.coeff)
            max_degree = max(max_degree, p.d)
    print(f"negatives={number}  volume={vol}  tetrahedra={len(cells)}  "
          f"polynomials={2*len(cells)}  degree<={max_degree}  "
          f"coefficients={count}  positive={nonzero}  zero={count-nonzero}")


if __name__ == "__main__":
    check_parameters()
    run(2)
    run(3)
