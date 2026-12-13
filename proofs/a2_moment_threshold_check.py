"""Independent exact checks for the degree-2k load threshold argument.

Run python -B -I -S a2_moment_threshold_check.py. The polynomial checks
are coefficient identities for each tested k. The projection tests use
finite Boolean probability spaces and supplement the argument for general
pseudoexpectations. These regressions do not establish the asymptotic result.
"""

from fractions import Fraction as Q
from math import comb, factorial


def check(ok, *context):
    if not ok:
        raise ArithmeticError(context)


# Polynomials in the active column count, in increasing order of degree.
def trim(p):
    while p and not p[-1]:
        p.pop()
    return tuple(p)


def linear(*terms):
    out = [Q(0)] * max(len(p) for a, p in terms)
    for a, p in terms:
        for i, x in enumerate(p):
            out[i] += a*x
    return trim(out)


def mul(p, q):
    out = [Q(0)] * (len(p)+len(q)-1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            out[i+j] += x*y
    return trim(out)


def falling(order):
    p = (Q(1),)
    for j in range(order):
        p = mul(p, (-j, 1))
    return p


def lagrange(k, j):
    p = (Q(1),)
    for i in range(k+1):
        if i != j:
            p = mul(p, (Q(-i, j-i), Q(1, j-i)))
    return p


def check_polynomials(k):
    one, m = (Q(1),), (Q(0), Q(1))
    relation = falling(k+1)
    basis = [lagrange(k, j) for j in range(k+1)]
    binom = [one]
    for j in range(1, k+1):
        binom.append(mul(binom[-1], (Q(1-j, j), Q(1, j))))
    p, sign = binom[k], (-1)**k
    c = linear(*[((-1)**j, b) for j, b in enumerate(binom)])
    low = linear((1, c), (-sign, p))
    check(c == basis[0] and p == basis[k] and len(low) <= k, "indicators", k)

    def zero(poly, label, multiplier=0):
        # Each reduction modulo m(m-1)...(m-k) must stay within degree 2k,
        # including any external multiplier such as the edge indicator L.
        check(len(poly)-1+multiplier <= 2*k, "degree", k, label)
        while len(poly) >= len(relation):
            term = (Q(0),)*(len(poly)-len(relation)) + relation
            poly = linear((1, poly), (-poly[-1], term))
        check(not poly, "remainder", k, label, poly)

    # A conflict product times a monomial of degree n can be split into
    # factors (u_S u_R a) and b for two applications of Cauchy-Schwarz.
    for n in range(2*k-1):
        a = min(n, k-2)
        check(2+a <= k and n-a <= k and 2*(2+a) <= 2*k, "conflict", k, n)
    zero(linear((1, mul(c, c)), (-1, c)), "C^2=C")
    zero(linear((1, mul(p, p)), (-1, p)), "P^2=P")
    zero(mul(c, p), "CP=0")
    zero(mul(m, c), "mC=0", k-1)
    zero(linear((1, mul(m, p)), (-k, p)), "mP=kP")
    # On an owner hit the remaining count m-1 is at most k-1. Thus the
    # product of (m-j), 1<=j<=k, vanishes after multiplying by that hit.
    owner_relation = one
    for j in range(1, k+1):
        owner_relation = mul(owner_relation, (-j, 1))
    check(linear((owner_relation[0], c)) == owner_relation, "owner annihilation")
    # For each active column S, u_S P counts exactly the k-fold products
    # containing u_S. With an owner hit the product can be expanded using
    # binom(m-1,k-1), leaving only nonnegative square moments.
    rest = one
    for j in range(1, k):
        rest = mul(rest, (-1, Q(1, j)))
    check(linear((factorial(k), p), (-factorial(k), rest)) == owner_relation,
          "active slot sum", k)
    zero(linear((1, mul(low, low)), (-1, c), (-1, p)), "owner projection", 1)
    zero(linear((1, mul(low, low)), (2*sign, mul(p, low)), (-1, c), (1, p)),
         "L projection", 1)
    # Square certificate for m >= 1-C+(k-1)P, in the Lagrange basis.
    slack = linear((1, m), (-1, one), (1, c), (1-k, p))
    zero(linear((1, slack), *[(1-j, mul(basis[j], basis[j]))
                             for j in range(1, k)]), "count slack")

    target = linear((1, one), (-1, c), (1, p))
    if k == 2:
        check(target == m, "entrywise nonnegativity case")
        return
    # Construct the interpolation vectors by a rational Gram matrix.
    # One configuration uses equal interior unit vectors. The second
    # changes just positions 1 and k-1 to (a, +/-sqrt(1-a^2)). A weighted
    # direct sum makes the squared norm of the alternating sum exactly 2.
    a = Q(0) if k % 2 else Q(k-1, k)
    weight = Q(1, 2*k*k) if k % 2 else Q(1, 2)
    plain = [0] + [1]*(k-1)
    mirror = plain.copy()
    mirror[1] = mirror[k-1] = a
    opposite = [0]*k
    opposite[1], opposite[k-1] = 1, -1
    squares = []
    for scale, values in ((1-weight, plain), (weight, mirror),
                          (weight*(1-a*a), opposite)):
        check(scale > 0, "positive scale")
        final = -sign*sum((-1)**j * comb(k, j)*x for j, x in enumerate(values))
        poly = linear(*zip(values+[final], basis))
        check(len(poly) <= k, "degree of interpolation", k)
        squares.append((scale, mul(poly, poly)))
    zero(linear((1, target), *[(-a, q) for a, q in squares]),
         "nonnegative L multiplier", 1)


def projections(k, flags):
    """A nonuniform measure on one edge state and k free Boolean variables.

    On each state X the space X times polynomials of degree at most k-1
    has codimension one in that slice. Its weighted orthogonal complement
    is the parity character divided by the point mass.
    """
    size = 1 << k
    samples = [(flag, bits) for flag in flags for bits in range(size)]
    weights = [1 + (7*j + j*j) % 11 for j in range(len(samples))]

    def dot(x, y):
        return sum(w*a*b for w, a, b in zip(weights, x, y))

    def sub(x, y):
        return [a-b for a, b in zip(x, y)]

    def proj(x, flag):
        raw = [v if s == flag else 0 for v, (s, _) in zip(x, samples)]
        if flag not in flags:
            return raw
        perp = [Q((-1)**bits.bit_count(), w) if s == flag else Q(0)
                for (s, bits), w in zip(samples, weights)]
        coeff = dot(x, perp)/dot(perp, perp)
        out = sub(raw, [coeff*v for v in perp])
        # No full monomial on the slice, and orthogonality to every
        # square-free monomial of degree at most k-1 there.
        check(sum((-1)**bits.bit_count()*v for (_, bits), v in zip(samples, out)) == 0,
              "projection degree")
        residual = sub(x, out)
        for mask in range(size-1):
            basis = [int(s == flag and bits & mask == mask) for s, bits in samples]
            check(dot(residual, basis) == 0, "projection orthogonality")
        return out

    one = [1]*len(samples)
    left = [int(s == "L") for s, _ in samples]
    caps = []
    loss = Q(0)
    for side in "UV":
        # A present owner flag occupies one of the k available slots.
        # With no such flag, all k bits are free, even on a deleted edge.
        owner = [int(s == side) for s, _ in samples]
        used = k - int(side in flags)
        counts = []
        for (s, bits), hit in zip(samples, owner):
            if side == "V":
                bits ^= 1
            counts.append((bits & ((1 << used)-1)).bit_count()+hit)
        c = [int(m == 0) for m in counts]
        p = [int(m == k) for m in counts]
        low = sub(c, [(-1)**k*v for v in p])
        cp = {s: proj(c, s) for s in "UVL"}
        pp = {s: proj(p, s) for s in "UVL"}
        rem_c, rem_p = c, p
        for s in "UVL":
            flag_low = [v if state == s else 0 for (state, _), v in zip(samples, low)]
            check(proj(low, s) == flag_low, "low degree projection")
            rem_c, rem_p = sub(rem_c, cp[s]), sub(rem_p, pp[s])
        check(rem_c == [(-1)**k*v for v in rem_p], "orthogonal remainder")
        check(all(not x for x in cp[side]), "owner annihilation")
        check(dot(pp[side], pp[side]) == dot(owner, p), "owner norm")
        check(dot(cp["L"], cp["L"]) == dot(left, sub(c, p))+dot(pp["L"], pp["L"]),
              "L norm")
        check(dot(left, sub(c, p)) <= dot(left, one), "L slack")
        check(dot(p, p) == sum(dot(v, v) for v in pp.values())+dot(rem_p, rem_p),
              "projection decomposition")
        loss += dot(p, one) - dot(pp[side], pp[side])
        caps.append(c)
    check(dot(*caps) <= dot(left, one)+loss/2, "edge bound", k, flags)


def integral_identity():
    # Symbolically integrate the upper envelope (1-t)^2/2+xi. Compare
    # the constant part and the coefficient of xi as polynomials in h.
    one, h = (Q(1),), (Q(0), Q(1))
    envelope = (Q(1, 2), -1, Q(1, 2))
    primitive = (0,) + tuple(x/Q(i+1) for i, x in enumerate(envelope))
    bound = linear((Q(1, 2), h), (1, mul(h, envelope)),
                   (2*sum(primitive), one), (-2, primitive))
    check(bound == (Q(1, 3), 0, 0, Q(1, 6)), "integrated polynomial")
    check(linear((1, h), (2, one), (-2, h)) == (2, -1), "spectral error")


def integral(k):
    h = Q(1, k+1)
    # The coefficient of the top moment decreases in the threshold.
    slope = Q(3*k, 2)-1
    check(slope > 0 and Q(1, 2)-slope*h == (Q(3, 2)-k)*h < 0, "top moment")
    # Integral of (1-t)^2/2 via its polynomial antiderivative.
    def primitive(t):
        return t/2 - t*t/2 + t**3/6

    bound = h/2 + h*(1-h)**2/2 + 2*(primitive(Q(1))-primitive(h))
    check(bound == Q(1, 3)+h**3/6, "second moment")
    ratio = Q(2, 3)/(1-bound)
    check(ratio == 1/(1-h**3/4), "ratio")
    if k == 2:
        check(ratio == Q(108, 107), "degree four")


if __name__ == "__main__":
    for k in range(2, 17):
        check_polynomials(k)
    print("Polynomial identities and degree budgets: k=2..16")
    for k in range(2, 6):
        for flags in ("UVL", "UL", "VL", "L"):
            projections(k, flags)
    print("Weighted projection models: 16, including deleted edges")
    integral_identity()
    for k in range(2, 501):
        integral(k)
    print("Integrated bounds: k=2..500, degree-four ratio 108/107")
    print("MOMENT_THRESHOLD_CHECKS_PASSED")
