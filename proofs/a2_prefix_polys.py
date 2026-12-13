"""Exact rational polynomials for the prefix rounding inequality.

Only three indeterminates are needed. The common mass is at an endpoint
of its interval. No floating point operations or external modules.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import prod


class Poly(dict):
    """Sparse polynomial in a, b, c. Keys are exponent triples."""

    def __add__(self, other):
        ans = Poly(self)
        if not isinstance(other, Poly):
            other = {(0, 0, 0): F(other)}
        for key, val in other.items():
            num = ans.get(key, 0) + val
            if num:
                ans[key] = num
            else:
                ans.pop(key, None)
        return ans

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if not isinstance(other, Poly):
            if not other:
                return Poly()
            return Poly({k: v * other for k, v in self.items()})
        d = Poly()
        for (i, j, k), p in self.items():
            for (a, b, c), q in other.items():
                m = (i+a, j+b, k+c)
                d[m] = d.get(m, 0) + p*q
        return Poly({k: v for k, v in d.items() if v})

    __rmul__ = __mul__

    def __truediv__(self, scalar):
        return self * (F(1)/scalar)

    def __pow__(self, exponent):
        if not isinstance(exponent, int) or exponent < 0:
            raise ValueError(exponent)
        return prod([self]*exponent, start=ONE)

    def derivative(self, i):
        d = Poly()
        for key, value in self.items():
            if key[i]:
                kt = list(key)
                kt[i] -= 1
                d[tuple(kt)] = value*key[i]
        return d

    def at(self, point):
        return sum(n * prod(x**k for x, k in zip(point, key))
                   for key, n in self.items())


ONE = Poly({(0, 0, 0): F(1)})
ZERO = Poly()
Y = tuple(Poly({tuple(int(i == j) for j in range(3)): F(1)})
          for i in range(3))
LOG = (540054274, 145829309, 26251914, 3544364, 382829, 34458, 2658)
H32 = F(131, 100)**3
OFFSET = (H32-1)*F(2, 3) - sum(F(c, 10**9)*F(3, 2)**j
                                  for j, c in enumerate(LOG))
BREAK = F(63, 100)
SLOPE = H32/2
CURVE = (1 - SLOPE*BREAK - F('.0931')*BREAK**2)/BREAK**3
SAVING = F(3, 500)
PIECES = {
    'N': (F(0), F('.28')), 'D': (F('.28'), F('.705')),
    'L': (F('.165'), F('.5')), 'R': (F('.5'), F('.815')),
    'T': (F('.815'), F(1))
}


@lru_cache(None)
def terms(i, tag):
    y = Y[i]
    p = sum(F(c, 10**9)*(2-y)**j for j, c in enumerate(LOG))
    if tag in 'ND':
        budget = y*(4+(5-4*y)*p)/3 - SAVING*y
        hit = F('.727')+F('1.027724')*y-F('.1883')*y**2 if tag == 'N' else ONE
        miss = y**2*(F('.2925')+F('.4092')*y)
        m, d = y*hit+(1-y)*miss, hit-miss
        h = -F('.7149')+F('.7442')*y-F('.5095')*y**2
        v = F('.4114')-F('.0677')*y-F('.73')*y**2
        return (budget, -budget.derivative(i), m, d, ZERO, ZERO, h,
                ZERO, ZERO, ZERO, v)

    budget = (1-y)*((4+2*(1-2*y)*(p+OFFSET))/3 - SAVING*(y-F(1,2))**2)
    x = 2*y-1
    low = tag == 'L'
    w = -x if low else x
    if low:
        r = SLOPE*w-F('1.1368')*w**2-F('.1061')*w**3
        extra = F('.2338')+F('.5784')*w
        mm, ff = 1-F('.3269')*w, 1+F('1.2169')*w
    else:
        r = SLOPE*w+F('.0931')*w**2+CURVE*w**3 if tag == 'R' else ONE
        extra = F('.1142')+F('.0616')*w+F('.0743')*w**2
        mm, ff = 1+F('.4142')*w, 1-F('.1936')*w
    h = (1-r)*(1+(1+SLOPE)*x/6)+x*x*extra
    shift = int(not low)-y
    m, d = y+r*shift, 1-r
    z = (y-F('.815'))/F('.185')
    u = z*(F('.1765')-F('.0659')*(1-z)) if tag == 'T' else ZERO
    return budget, -budget.derivative(i), m, d, r, shift, h, mm, ff, u, ZERO


def mass(endpoint):
    return {'high': Y[0], 'zero': ZERO, 'low': Y[1]+Y[2]-1}[endpoint]


@lru_cache(32)
def parts(tags, endpoint):
    """Write the cleared left side as base + sum coef_ij min(r_i,r_j)."""
    t = mass(endpoint)
    B, G, m, d, r, shift, H, M, F0, u, V = zip(
        *(terms(i, tag) for i, tag in enumerate(tags)))
    den = [1-Y[i] if tag == 'T' else ONE for i, tag in enumerate(tags)]
    factor = prod(den)
    base = ZERO
    coefs = {}
    for k in range(3):
        i, j = (k+1) % 3, (k+2) % 3
        a, b, c = Y[i], Y[j], Y[k]
        plus = tags[k] not in 'ND'
        q = (2 if plus else -1)-B[k]
        K = t-a*b
        joint = m[i]*m[j]+d[i]*d[j]*K
        D = (B[k]-int(plus))*(m[i]+m[j])+q*joint
        gram = F(4, 3)*H[i]*H[j]*K
        exchange = V[k]*(G[i]*(t-c*b)+G[j]*(t-c*a))/2
        base += (D-gram-exchange)*factor
        if tags[k] == 'T':
            base -= u[k]*(G[i]-G[j])*(a-b)*den[i]*den[j]
        # If either rate is 0 or 1 then E = min(r_i,r_j)-r_i r_j = 0.
        if tags[i] in 'LR' and tags[j] in 'LR':
            A = shift[i]*shift[j]
            coef = (q*(K+A)-F(4, 3)*(M[i]*M[j]*K+F0[i]*F0[j]*A))*factor
            base -= r[i]*r[j]*coef
            coefs[tuple(sorted((i, j)))] = coef
    return base, coefs


def envelopes(tags, endpoint, tet):
    """Replace each minimum by both ends of an enclosing interval.

    If the earlier arm is low and u=1-2*y_i >= v=|1-2*y_j|, both
    thresholds are at least L(v)-v*(u-v). The upper bound is r_j.
    In all other cases order alone determines the smaller threshold.
    """
    base, coefs = parts(tags, endpoint)
    r = [terms(i, tag)[4] for i, tag in enumerate(tags)]
    choices = []
    for (i, j), coef in sorted(coefs.items()):
        if tags[i] == 'R' or all(p[i]+p[j] >= 1 for p in tet):
            base += coef*r[i]
        else:
            if not all(p[i]+p[j] <= 1 for p in tet):
                raise ValueError((tags, i, j, tet))
            u = 1-2*Y[i]
            v = 1-2*Y[j] if tags[j] == 'L' else 2*Y[j]-1
            low = SLOPE*v-F('1.1368')*v**2-F('.1061')*v**3-v*(u-v)
            choices.append((coef*low, coef*r[j]))
    for branch in product(*choices):
        yield base + sum(branch)
