"""Independent exact check of the one-negative signed triangle inequality.

The overlap a belongs to the negative pair and b <= c to the positive
pairs.  The piecewise-polynomial probabilities are evaluated using the
three possible states of a common threshold.  Both choices of the smaller
cutoff are checked, even when one of those choices is physically impossible.
Only the Python standard library is required.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import comb, factorial, gcd, lcm


V = tuple(F(x, 10000) for x in (
     931, -11368, -1061, 1142, 616, 743, 2338, 5784,
     4142, -3269, -1936, 12169, 7270, -1883, 2925, 4092,
     -7149, 7442, -5095, 4114, -677, -7300, 1765, -659))
LOG = tuple(F(x, 10**9) for x in (
    540054274, 145829309, 26251914, 3544364, 382829, 34458, 2658))
H = F(131, 100) ** 3
LOW, HIT, HIGH, SWITCH = F(33, 200), F(7, 25), F(141, 200), F(163, 200)


def require(b, message):
    if not b:
        raise ValueError(message)


def polynomial(x, coefficients):
    y = coefficients[-1]
    for a in reversed(coefficients[:-1]):
        y = y * x + a
    return y


OFFSET = F(2, 3) * (H - 1) - polynomial(F(3, 2), LOG)


def check_parameters():
    # The logarithm lower bound is the first eight positive terms of
    # 2*atanh((h-1)/(h+1)), where h=(131/100)^2.
    v = F(7161, 27161)
    lower = sum(2*v**(2*k+1)/(2*k+1) for k in range(8))
    for j, coeff in enumerate(LOG, 1):
        require(0 < coeff < lower**j/factorial(j), ("log", j))
    require(OFFSET > 0, OFFSET)
    # On the lower positive piece the cutoff, as a function of
    # x=1-2y, is x*(H/2 + V[1]*x + V[2]*x**2).
    x = 1-2*LOW
    require(V[1] < 0 and V[2] < 0 and H*x/2 < 1
            and H/2+V[1]*x+V[2]*x*x > 0, "lower positive cutoff")
    # On the upper positive pieces all three coefficients are positive.
    x = 2*SWITCH-1
    require(V[0] > 0 and 1-H*x/2-V[0]*x*x > 0, "upper positive cutoff")
    require(V[23] < 0 and 0 < V[22]+V[23] < V[22] < 1, "upper transfer")
    # The unclipped hit polynomial is increasing and equals one at HIT.
    require(0 < V[12] < 1 and V[13] < 0
            and (1-V[12])/HIT+V[13]*(2*HIGH-HIT) > 0, "negative hit")
    require(V[14] > 0 and V[15] > 0 and HIGH**2*(V[14]+V[15]*HIGH) < 1,
            "negative miss")
    require(V[20] < 0 and V[21] < 0
            and 0 < polynomial(HIGH, V[19:22]) < V[19] < 5, "negative transfer")


def budget(x, negative):
    """Residual budget and minus its derivative with respect to overlap."""
    w = 2 - x
    q = polynomial(w, LOG) + (0 if negative else OFFSET)
    derivative = polynomial(w, [j * LOG[j] for j in range(1, len(LOG))])
    saving = F(3, 500)
    if negative:
        p = x * (5 - 4 * x)
        return ((4 * x + p * q) / 3 - saving*x,
                (-4 + (8*x - 5) * q + p * derivative) / 3 + saving)
    p = 2 * (1 - x) * (1 - 2 * x)
    u = x - F(1, 2)
    return ((4 * (1 - x) + p * q) / 3 - saving*(1-x)*u*u,
            (4 + (6 - 8*x) * q + p * derivative) / 3 + saving*u*(F(5,2)-3*x))


def positive(x, interval):
    """Positive marginal, cutoff, forced result, three Gram weights, transfer."""
    y = 2 * x - 1
    z = 2 * SWITCH - 1
    if interval == 0:
        r = -H * y / 2 + y*y * (V[1] - V[2]*y)
        h = V[6] - V[7]*y
        m, f = 1 - V[9]*y, 1 - V[11]*y
    else:
        cubic = (1 - H * z / 2 - V[0]*z*z) / z**3
        r = H * y / 2 + y*y * (V[0] + cubic*y) if interval == 1 else 1
        h = polynomial(y, V[3:6])
        m, f = 1 + V[8]*y, 1 + V[10]*y
    h = (1-r) * (1 + (2+H)*y / 12) + h * y*y
    forced = int(interval > 0)
    w = (x-SWITCH) / (1-SWITCH)
    u = w * (V[22] + (1-w) * V[23]) if interval == 2 else 0
    return (1-r)*x + forced*r, r, forced, h, m, f, u


def formula(a, b, c, t, parts, smaller):
    """Cyclic surplus minus the Gram and transfer terms, clearing denominators."""
    ia, ib, ic = parts
    A, ga = budget(a, True)
    B, gb = budget(b, False)
    C, gc = budget(c, False)
    hit = V[12] + (1-V[12]) * a/HIT + V[13]*a*(a-HIT) if ia == 0 else 1
    miss = a*a * (V[14] + V[15]*a)
    pa = a*hit + (1-a)*miss
    ha = polynomial(a, V[16:19])
    va = polynomial(a, V[19:22])
    pb, rb, tb, hb, mb, fb, ub = positive(b, ib)
    pc, rc, tc, hc, mc, fc, uc = positive(c, ic)
    low = rb if smaller == 0 else rc
    # For two positive arms integrate over shared-threshold states directly.
    jbc = (low*tb*tc + (rb-low)*tb*c + (rc-low)*tc*b + (1-rb-rc+low)*t)
    jab = rb*tb*pa + (1-rb)*(t*hit+(b-t)*miss)
    jac = rc*tc*pa + (1-rc)*(t*hit+(c-t)*miss)
    residual = (A*(pb+pc-jbc) - jbc
                + B*(pa+pc-jac) - (pa+pc-2*jac)
                + C*(pa+pb-jab) - (pa+pb-2*jab))
    gram = ((t-b*c)*hb*hc + (t-a*b)*ha*hb + (t-a*c)*ha*hc
            + (low-rb*rc)*((t-b*c)*mb*mc + (tb-b)*(tc-c)*fb*fc))
    residual -= F(4, 3)*gram + va*(gb*(t-a*c) + gc*(t-a*b)) / 2
    if ib == 2:
        residual = residual*(1-b) - ub*(ga-gc)*(a-c)
    if ic == 2:
        residual = residual*(1-c) - uc*(ga-gb)*(a-b)*(1-b if ib == 2 else 1)
    return residual


# The following exact geometry code represents constraints as n . x <= k.
def dot(u, v):
    return sum(x*y for x, y in zip(u, v))


def cross(u, v):
    a, b, c = u
    x, y, z = v
    return b*z-c*y, c*x-a*z, a*y-b*x


def vertex(p, q, r):
    a, x = p
    b, y = q
    c, z = r
    bc, ca, ab = cross(b, c), cross(c, a), cross(a, b)
    d = dot(a, bc)
    if not d:
        return None
    return tuple((x*i+y*j+z*k) / F(d) for i, j, k in zip(bc, ca, ab))


def determinant(tet):
    a, b, c, d = tet
    ab, ac, ad = (tuple(y-x for x, y in zip(a, p)) for p in (b, c, d))
    return abs(dot(ab, cross(ac, ad)))


def tetrahedra(planes):
    pts = set()
    for p, q, r in combinations(planes, 3):
        v = vertex(p, q, r)
        if v is not None and all(dot(n, v) <= k for n, k in planes):
            pts.add(v)
    if len(pts) < 4:
        return []
    anchor = min(pts)
    faces = [set(v for v in pts if dot(n, v) == k) for n, k in planes]
    pieces = set()
    for face in faces:
        if anchor in face or len(face) < 3:
            continue
        start = min(face)
        for other in faces:
            edge = face & other
            if len(edge) == 2 and start not in edge:
                tet = tuple(sorted((anchor, start, *edge)))
                if determinant(tet):
                    pieces.add(tet)
    return sorted(pieces)


def geometry():
    neg = [F(0), HIT, HIGH]
    pos = [LOW, F(1, 2), SWITCH, F(1)]
    for parts in product(range(2), range(3), range(3)):
        if parts[1] > parts[2]:
            continue
        cuts = [((0, 1, -1), 0)]
        for d, (axis, i) in enumerate(zip((neg, pos, pos), parts)):
            e = tuple(int(k == d) for k in range(3))
            cuts.extend([(e, axis[i+1]), (tuple(-v for v in e), -axis[i])])
        for small_a in (False, True):
            # t in [max(0,max(a,b)+c-1),min(a,b)].
            order = (1,-1,0) if small_a else (-1,1,0)
            valid = (-1,1,1) if small_a else (1,-1,1)
            side = (0,1,1) if small_a else (1,0,1)
            for positive_floor in (False, True):
                floor = (tuple(-x for x in side), -1) if positive_floor else (side, 1)
                tets = tetrahedra(cuts + [(order,0), (valid,1), floor])
                for tet in tets:
                    yield parts, small_a, positive_floor, tet


# A homogeneous polynomial on four barycentric coordinates.  Each monomial
# key packs its four exponents in base 64, so multiplication adds keys.
VAR = (1, 64, 4096, 262144)


def exponent(k, i):
    return (k // VAR[i]) % 64


def multiply(left, right):
    out = {}
    get = out.get
    for ka, a in left.items():
        for kb, b in right.items():
            k = ka + kb
            out[k] = get(k, 0) + a*b
    return out


@lru_cache(None)
def unity(power):
    if power == 0:
        return {0: 1}
    return multiply(unity(power-1), {k: 1 for k in VAR})


class Poly:
    __slots__ = ("d", "q", "coeff")

    def __init__(self, d, q, coeff):
        require(0 <= d < 64 and q > 0, (d, q))
        k = gcd(q, *coeff.values())
        self.d, self.q = d, q//k
        if k != 1:
            self.coeff = {i: v//k for i, v in coeff.items() if v}
        else:
            self.coeff = {i: v for i, v in coeff.items() if v}

    @classmethod
    def linear(cls, values):
        q = lcm(*(v.denominator for v in values))
        return cls(1, q, {i: v.numerator * (q//v.denominator) for i, v in zip(VAR, values)})

    def __mul__(self, other):
        if isinstance(other, Poly):
            return Poly(self.d+other.d, self.q*other.q, multiply(self.coeff, other.coeff))
        require(isinstance(other, (F, int)), type(other))
        return Poly(self.d, self.q*other.denominator,
                    {k: a*other.numerator for k, a in self.coeff.items()})

    __rmul__ = __mul__

    def __truediv__(self, other):
        return self * (F(1)/other)

    def __neg__(self):
        return self * (-1)

    def __add__(self, other):
        if not isinstance(other, Poly):
            require(isinstance(other, (F, int)), type(other))
            other = Poly(0, other.denominator, {0: other.numerator})
        if self.d < other.d:
            return other + self
        q = lcm(self.q, other.q)
        a, b = q//self.q, q//other.q
        out = {k: a*v for k, v in self.coeff.items()}
        src = other.coeff if self.d == other.d else multiply(other.coeff, unity(self.d-other.d))
        for k, v in src.items():
            out[k] = out.get(k, 0) + b*v
        return Poly(self.d, q, out)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)


def cell_polynomial(parts, small_a, positive_floor, tet, upper, smaller):
    a, b, c = map(Poly.linear, zip(*tet))
    if upper:
        t = a if small_a else b
    else:
        t = (b if small_a else a) + c - 1 if positive_floor else 0
    return formula(a, b, c, t, parts, smaller)


@lru_cache(None)
def degree(key):
    require(0 <= key < 64**4, key)
    return sum(exponent(key, i) for i in range(4))


def run():
    check_parameters()
    cells = list(geometry())
    vol = sum(determinant(tet) for _, _, _, tet in cells)/6
    expected = ((1+HIGH-2*LOW)**3 - (1-2*LOW)**3)/12 - (HIGH-LOW)**3/3
    require(vol == expected, ("volume", vol))
    count = nonzero = max_degree = 0
    for data in cells:
        parts, _, _, tet = data
        a, b, c = (sum(v)/4 for v in zip(*tet))
        for upper, smaller in product((False, True), (0, 1)):
            p = cell_polynomial(*data, upper, smaller)
            require(all(degree(key) == p.d and val > 0 for key, val in p.coeff.items()),
                    ("invalid polynomial", data, upper, smaller))
            # Independent exact point evaluation checks homogenization and
            # the selected expressions for both endpoints of the t interval.
            t = min(a, b) if upper else max(F(0), max(a, b) + c - 1)
            value = formula(a, b, c, t, parts, smaller)
            require(value == F(sum(p.coeff.values()), p.q*4**p.d), "centroid")
            count += comb(p.d+3, 3)
            nonzero += len(p.coeff)
            max_degree = max(max_degree, p.d)
    print(f"one negative  volume={vol}  tetrahedra={len(cells)}  "
          f"polynomials={4*len(cells)}  degree<={max_degree}  "
          f"coefficients={count}  positive={nonzero}  zero={count-nonzero}")


if __name__ == "__main__":
    run()
