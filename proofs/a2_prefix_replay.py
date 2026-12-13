"""Independent proof checker for the four-thirds inequality.

Input: a list of tetrahedra and binary bisection trees, with no coefficients.
The checker uses only Python integers and fractions. It does not import the
generator or reuse its polynomials, tetrahedralization, or change of basis.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
import json
from math import factorial, lcm, prod
from pathlib import Path


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


# Coordinates of the roots are in units of 1/1200.
GRID = 1200
LIMITS = dict(N=(0, 336), D=(336, 846), L=(198, 600),
              R=(600, 978), T=(978, 1200))
PAIRS = ((0, 1), (0, 2), (1, 2))


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def dot(a, b):
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]


def cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def separated(t, u):
    # Any successful axis is an explicit certificate of disjoint interiors.
    def axis(d):
        if not any(d):
            return False
        a, b = ([dot(d, p) for p in tet] for tet in (t, u))
        return max(a) <= min(b) or max(b) <= min(a)

    for tet in (t, u):
        for x, y, z in combinations(tet, 3):
            if axis(cross(sub(y, x), sub(z, x))):
                return True
    return any(axis(cross(sub(x, y), sub(z, w)))
               for x, y in combinations(t, 2) for z, w in combinations(u, 2))


def target_volume6(signs):
    """Six times the volume with sorted coordinates in grid units.

    At fixed b the rectangle in (a,c) is cut by c-a <= GRID-b.
    Integrate the four truncated squares from inclusion-exclusion.
    """
    (la, ua), (lb, ub), (lc, uc) = [(0, 846) if neg else (198, GRID)
                                    for neg in signs]
    lo, hi = max(la, lb), min(ub, uc)
    cuts = sorted({lo, hi, max(lo, min(hi, ua)), max(lo, min(hi, lc))})
    result = 0
    for left, right in zip(cuts, cuts[1:]):
        for upper_a, lower_c in product((0, 1), repeat=2):
            def line(b):
                a = min(b, ua) if upper_a else la
                c = max(b, lc) if lower_c else uc
                return GRID-b+a-c
            x, y = line(left), line(right)
            # Three times the integral of (line(b)_+)^2.
            v = (3*max(0, x)**2 if x == y else
                 Q(max(0, y)**3-max(0, x)**3, y-x))
            result += (right-left)*v*(1 if upper_a == lower_c else -1)
    return result


def geometry(mesh):
    pieces = defaultdict(list)
    totals = Counter()
    for tags, tet, upper, lower in mesh:
        require(len(tags) == 3 and len(tet) == 4, 'wrong dimension')
        signs = tuple(k in 'ND' for k in tags)
        for p in tet:
            a, b, c = p
            require(all(type(x) is int and LIMITS[k][0] <= x <= LIMITS[k][1]
                        for x, k in zip(p, tags)), 'outside type')
            require(a <= b <= c and b+c <= GRID+a, 'outside feasible range')
        require(all(p[1]+p[2] >= GRID for p in tet) or
                all(p[1]+p[2] <= GRID for p in tet), 'lower endpoint changes')
        x, y, z, w = tet
        volume = abs(dot(sub(y, x), cross(sub(z, x), sub(w, x))))
        require(volume > 0, 'flat tetrahedron')
        require(all(separated(tet, u) for u in pieces[signs]), 'overlap')
        pieces[signs].append(tet)
        totals[signs] += volume
    for signs in product((False, True), repeat=3):
        require(totals[signs] == target_volume6(signs), ('missing volume', signs))
        print('signs', ''.join('-' if s else '+' for s in signs),
              'roots', len(pieces[signs]), 'volume', Q(totals[signs], 6*GRID**3))


def alternatives(tags, tet):
    """All Cartesian choices for the three pairwise threshold minima."""
    choices = []
    for i, j in PAIRS:
        if tags[i] not in 'LR' or tags[j] not in 'LR':
            choices.append(('fixed',))
        elif tags[i] == 'R' or all(v[i]+v[j] >= GRID for v in tet):
            choices.append(('first',))
        else:
            require(all(v[i]+v[j] <= GRID for v in tet), 'minimum branch changes')
            choices.append(('bound', 'second'))
    return tuple(product(*choices))


def leaves(root, code):
    """Decode the entire tree. Each inner node has two mandatory children."""
    todo = [(root, GRID, 0)]
    for token in code:
        require(todo, 'trailing tree data')
        v, den, depth = todo.pop()
        if token == '.':
            yield v, den, depth
            continue
        i, j = divmod(int(token, 16), 4)
        require(0 <= i < j < 4, 'bad edge')
        mid = tuple(a+b for a, b in zip(v[i], v[j]))
        for k in (i, j):
            child = [tuple(2*x for x in p) for p in v]
            child[k] = mid
            todo.append((child, 2*den, depth+1))
    require(not todo, 'missing subtree')


# Independent conversion of the simplex grid to monomial coefficients.
# Set the fourth barycentric indeterminate to one in a homogeneous form.
# For degree d the values at i+j+k <= d determine all coefficients.
@lru_cache(None)
def interpolation(d):
    pts = [(i, j, k) for i in range(d+1)
           for j in range(d+1-i) for k in range(d+1-i-j)]
    place = {p: i for i, p in enumerate(pts)}
    mult = [factorial(d)//prod(factorial(x) for x in p) for p in pts]
    paths = []
    for a in range(3):
        for p in pts:
            if p[a] == 0 and sum(p) < d:
                paths.append([place[p[:a]+(i,)+p[a+1:]] for i in range(d+1-sum(p))])
    falling = [[1]]
    for i in range(d):
        f = falling[-1]
        falling.append([u-i*v for u, v in zip([0]+f, f+[0])])
    return pts, mult, paths, falling


def recover(d, values):
    """Return d! times the coefficients after fixing the fourth variable."""
    pts, mult, paths, falling = interpolation(d)
    require(len(pts) == len(values), 'incomplete interpolation grid')
    data = list(values)
    for line in paths:
        col = [data[i] for i in line]
        for i in line:
            data[i] = col[0]
            col = [b-a for a, b in zip(col, col[1:])]
    data = [a*b for a, b in zip(data, mult)]
    for line in paths:
        col = [0]*len(line)
        for i, j in enumerate(line):
            v = data[j]
            for k, f in enumerate(falling[i]):
                col[k] += v*f
        for i, v in zip(line, col):
            data[i] = v
    return data


@lru_cache(None)
def outside_grid(d):
    return [11**i * 7**j * 5**k for i, j, k in interpolation(d)[0]]


# Rational constants and scale factors for direct probability evaluation.
def log_table():
    z = Q(31, 231)
    a = 4*sum(z**j/j for j in range(1, 17, 2))
    b = a+4*z**17/(17*(1-z*z))
    table = []
    for i in range(1, 8):
        lo, hi = (x**i*10**9//factorial(i) for x in (a, b))
        require(lo == hi, 'ambiguous log floor')
        table.append(Q(lo, 10**9))
    require(a > Q('.54') and Q('.54')**8/factorial(8) > Q(1, 10**7),
            'log remainder')
    return table


S = Q(131, 100)**3
LOG = log_table()
OFF = (S-1)*Q(2, 3)-sum(t*Q(3, 2)**i for i, t in enumerate(LOG))
DEFECT = Q(3, 500)
C0 = lcm(OFF.denominator, (DEFECT/4).denominator, *(v.denominator for v in LOG))
C = 3*C0
DEFECT_QUARTER = int(C*DEFECT/4)
PC = tuple(int(C0*x) for x in LOG)
SHIFT = int(C0*OFF)
JUNCTION = Q('.63')
CUBIC = (1-S*JUNCTION/2-Q('.0931')*JUNCTION**2)/JUNCTION**3
HIT = (1-Q('.727'))/Q('.28')+Q('.1883')*Q('.28')
A = lcm(10**6, 12*10**6, CUBIC.denominator, HIT.denominator, 10000*37**2)


def scaled(x):
    v = A*Q(x)
    require(v.denominator == 1, ('scale', x))
    return v.numerator


SLOPE = scaled(S/2)
LEAD = scaled(CUBIC)
HLINE = scaled((2+S)/12)
HITLIN = scaled(HIT)
U1 = scaled(Q('.1106')/37)
U2 = scaled(Q('.0659')/37**2)
W = A//10000


def low(x, d):
    return x*(SLOPE*d*d-W*x*(11368*d+1061*x))


def constants():
    """Endpoint, sign and probability tests, all with rational numbers."""
    require(OFF >= 0 and DEFECT*Q(100, 131)**4 > Q(1, 500), 'prefix saving')
    require(4*DEFECT_QUARTER == C*DEFECT, 'defect scale')
    require(budget('T', 1, 1, (1,)*9) == (0, C*Q(123038094083, 144000000000)),
            'positive endpoint')
    require(budget('N', 0, 1, (1,)*9) ==
            (0, C*(DEFECT-(4+5*sum(t*2**i for i, t in enumerate(LOG)))/3)),
            'negative endpoint')
    require(all(a >= b for a, b in zip(LOG, map(Q, ('.54', '.145', '.026', '.003')))),
            'polynomial lower bound')
    def minor(s):
        return (540+s*(145+s*(26+3*s)))/1000
    # The threefold difference between budgets loses at most 3*DEFECT.
    z = Q('.165')
    require(2-11*z+8*z*z > 0 and
            1-8*z+(2-11*z+8*z*z)*minor(2-z) > Q('.047') > 3*DEFECT, 'low sign')
    v = Q('.295')
    require(1-8*v+(1+5*v-8*v*v)*minor(1+v) > Q('.023') > 3*DEFECT, 'high sign')
    require(CUBIC > 0 and S*Q('.67')/2 < 1 and
            S/2-Q('1.2736')*Q('.67')-3*Q('.1061')*Q('.67')**2 > 0,
            'threshold or minimum bound')
    require(HIT > 2*Q('.1883')*Q('.28') and Q('.727')+Q('.28')*HIT
            - Q('.1883')*Q('.28')**2 == 1, 'hit probability')
    require(Q('.2925')+Q('.4092') < 1 and
            Q('.4114')-Q('.0677')*Q('.705')-Q('.73')*Q('.705')**2 > 0, 'negative law')


def budget(k, y, d, powers):
    """B and -B' at y/d, scaled by C*d^8 and C*d^7."""
    s = 2*d-y
    p, deriv = PC[-1], 0
    for i in range(5, -1, -1):
        deriv = s*deriv+p
        p = s*p+PC[i]*powers[6-i]
    four = 4*C0*powers[7]
    if k in 'ND':
        # Subtract DEFECT*y/d. The negative derivative gains DEFECT.
        four -= 4*DEFECT_QUARTER*powers[7]
        return (y*(four+(5*d-4*y)*p),
                -four-(5*d-8*y)*p+y*(5*d-4*y)*deriv)
    p += SHIFT*powers[6]
    # For x=y/d the correction to -B' is DEFECT*(x-1/2)*(5/2-3*x).
    delta = DEFECT_QUARTER*powers[5]*(2*y-d)
    return ((d-y)*(four+2*(d-2*y)*p-delta*(2*y-d)),
            four+(6*d-8*y)*p+2*(d-y)*(d-2*y)*deriv+delta*(5*d-6*y))


def profile(k, y, d, powers):
    """Threshold, forced bit, hit, miss, marginal, H, M, F, u, V.

    Scales are A*d^3, 1, A*d^3, A*d^3, A*d^4, A^2*d^4,
    A*d, A*d, A*d^2 and A*d^2 respectively.
    """
    d2, d3 = powers[2:4]
    unit = A*d3
    if k in 'ND':
        hit = (7270*W*d3+HITLIN*y*d2-1883*W*y*y*d if k == 'N' else unit)
        miss = W*y*y*(2925*d+4092*y)
        h = A*d2*W*(-7149*d2+7442*y*d-5095*y*y)
        V = W*(4114*d2-677*y*d-7300*y*y)
        return 0, 0, hit, miss, y*hit+(d-y)*miss, h, 0, 0, 0, V
    x = 2*y-d
    if k == 'L':
        r, bit = low(-x, d), 0
        extra = W*(2338*d2-5784*d*x)
        M, F = A*d+3269*W*x, A*d-12169*W*x
    else:
        r = x*(SLOPE*d2+931*W*d*x+LEAD*x*x) if k == 'R' else unit
        bit = 1
        extra = W*(1142*d2+616*d*x+743*x*x)
        M, F = A*d+4142*W*x, A*d-1936*W*x
    h = (unit-r)*(A*d+HLINE*x)+A*x*x*extra
    v = 200*y-163*d
    u = v*(U1*d+U2*v) if k == 'T' else 0
    return r, bit, unit, 0, (unit-r)*y+r*bit*d, h, M, F, u, 0


def direct(tags, choices, upper, y, d):
    """Direct joint law, with the specified minimum endpoints.

    Computes the cleared cyclic surplus at y/d times
    6*C*A^4*d^(15 + number of T coordinates).
    """
    t = y[0] if upper else max(0, y[1]+y[2]-d)
    pw = tuple(d**j for j in range(9))
    r, eta, hit, miss, m, H, M, F, u, V = zip(
        *(profile(k, a, d, pw) for k, a in zip(tags, y)))
    B, G = zip(*(budget(k, a, d, pw) for k, a in zip(tags, y)))
    neg = [k in 'ND' for k in tags]
    den = [d-a if k == 'T' else 1 for k, a in zip(tags, y)]
    unit = A*pw[3]
    one = C*pw[8]
    cost = gram = reset = copy = 0
    for (i, j), how in zip(PAIRS, choices):
        k = 3-i-j
        if neg[i] and not neg[j]:
            i, j = j, i
        a, b, c = y[i], y[j], y[k]
        E = 0
        # Joint probabilities times A^2*d^7. Partition by hit state or
        # by the three intervals formed by the two shared cutoffs.
        if neg[i]:
            joint = (t*hit[i]*hit[j]+(a-t)*hit[i]*miss[j]
                     +(b-t)*miss[i]*hit[j]+(d-a-b+t)*miss[i]*miss[j])
        elif neg[j]:
            joint = r[i]*eta[i]*m[j]+(unit-r[i])*(t*hit[j]+(a-t)*miss[j])
        else:
            if how == 'bound':
                x, z = d-2*a, abs(2*b-d)
                least = low(z, d)-A*d*z*(x-z)
            elif how == 'first':
                least = r[i]
            elif how == 'second':
                least = r[j]
            else:
                least = min(r[i], r[j])
            E = least*unit-r[i]*r[j]
            joint = unit*(least*eta[i]*eta[j]*d+(r[i]-least)*eta[i]*b
                          +(r[j]-least)*eta[j]*a+(unit-r[i]-r[j]+least)*t)
        together = unit*(m[i]+m[j])
        cost += B[k]*(together-joint)-one*(joint if neg[k] else together-2*joint)
        cov = t*d-a*b
        gram += H[i]*H[j]*cov+E*(M[i]*M[j]*cov+F[i]*F[j]*(d*eta[i]-a)*(d*eta[j]-b))
        reset += V[k]*(G[i]*(t*d-c*b)+G[j]*(t*d-c*a))
        copy += u[k]*(G[i]-G[j])*(a-b)*den[i]*den[j]
    return ((6*A**2*cost-8*C*pw[5]*gram-3*A**3*pw[4]*reset)*prod(den)
            -6*A**3*pw[6]*copy)


def coefficients(tags, choices, upper, v, den):
    degree = 15+tags.count('T')
    def evaluate(i, j, k):
        y = tuple(i*a+j*b+k*c+e for a, b, c, e in zip(*v))
        return direct(tags, choices, upper, y, den*(1+i+j+k))
    values = [evaluate(*p) for p in interpolation(degree)[0]]
    coeff = recover(degree, values)
    require(sum(c*w for c, w in zip(coeff, outside_grid(degree))) ==
            factorial(degree)*evaluate(11, 7, 5), 'interpolation mismatch')
    return coeff


def check_leaf(tags, choices, upper, v, den):
    coeff = coefficients(tags, choices, upper, v, den)
    require(min(coeff) >= 0, ('negative coefficient', tags, choices, upper, v))
    return len(coeff), coeff.count(0)


def replay(mesh):
    constants()
    geometry(mesh)
    total = Counter()
    for n in range(4):
        stats = Counter()
        for tags, tet, hi, lo in mesh:
            if sum(k in 'ND' for k in tags) != n:
                continue
            stats['tetrahedra'] += 1
            variants = alternatives(tags, tet)
            for upper, trees in ((True, hi), (False, lo)):
                require(len(variants) == len(trees), 'missing choice')
                for branch, tree in zip(variants, trees):
                    stats['tests'] += 1
                    for v, den, _ in leaves(tet, tree):
                        count, zero = check_leaf(tags, branch, upper, v, den)
                        stats['leaves'] += 1
                        stats['coefficients'] += count
                        stats['zeros'] += zero
        stats['cuts'] = stats['leaves']-stats['tests']
        total += stats
        print('negatives', n, dict(stats), flush=True)
    print('Independent certificate verified', dict(total))


if __name__ == '__main__':
    import sys
    default = Path(__file__).resolve().parent/'a1_search_results'/'a2_prefix_mesh.json'
    witness = Path(sys.argv[1]) if len(sys.argv) > 1 else default
    replay(json.loads(witness.read_text('ascii')))
