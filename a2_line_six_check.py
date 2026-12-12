"""An exact primal-dual proof of the pair-moment optimum for the line graph of K6.

Python 3.10+, standard library only. Run python -I -S -B a2_line_six_check.py.
All decimals are rational. The approximate starting point is only a locator.
The proof uses a verified contraction and positivity of an integer matrix.
See the appendix to the note on line graphs for the mathematical argument.
"""
from fractions import Fraction as Q
from itertools import combinations, product


def check(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def mv(A, v):
    return [dot(row, v) for row in A]


def mm(A, B):
    cols = list(zip(*B, strict=True))
    return [[dot(row, col) for col in cols] for row in A]


def inverse(A):
    n = len(A)
    T = [list(map(Q, row)) + [Q(i == j) for j in range(n)] for i, row in enumerate(A)]
    for i in range(n):
        k = next(k for k in range(i, n) if T[k][i])
        T[i], T[k] = T[k], T[i]
        T[i] = [a/T[i][i] for a in T[i]]
        for k in range(n):
            if k != i and T[k][i]:
                T[k] = [a-T[k][i]*b for a, b in zip(T[k], T[i], strict=True)]
    return [row[n:] for row in T]


def bareiss(A):
    """Sylvester's criterion by fraction-free elimination on the upper triangle."""
    n, prev = len(A), 1
    check(all(A[i][j] == A[j][i] for i in range(n) for j in range(i)), "symmetry")
    for k in range(n):
        pivot = A[k][k]
        check(pivot > 0, ("principal minor", k+1))
        for i in range(k+1, n):
            for j in range(i, n):
                A[i][j], rem = divmod(A[i][j]*pivot-A[k][i]*A[k][j], prev)
                check(rem == 0, "nonintegral Bareiss step")
        prev = pivot
    return len(str(prev))


HOST = frozenset(range(6))
EDGES = list(map(frozenset, combinations(sorted(HOST), 2)))
PAIRS = list(combinations(EDGES, 2))
N = len(PAIRS)
IDX = range(N)
SUP = [e | f for e, f in PAIRS]
POS = [len(u) == 3 for u in SUP]
MATCH = [frozenset((e, f, HOST-u)) if len(u) == 4 else None
         for (e, f), u in zip(PAIRS, SUP)]


def kind(i, j):
    """Classes of ordered pairs of indices that occur in a triangle or a diagonal."""
    if i == j:
        return 'Y' if POS[i] else 'R'
    edges = set(PAIRS[i]+PAIRS[j])
    if len(edges) != 3:
        return None
    m = len(SUP[i] | SUP[j])
    if m == 3:
        return 'P'
    if m == 4:
        if set.intersection(*map(set, edges)):
            return 'A'
        return 'Qx' if POS[i] and POS[j] else 'Qm'
    if m == 5:
        return 'Bm' if POS[i] or POS[j] else 'Bn'
    return 'Cn'


CLASSES = {t: [] for t in ['Y', 'R', 'P', 'A', 'Qx', 'Qm', 'Bm', 'Bn', 'Cn']}
for i, j in product(IDX, repeat=2):
    t = kind(i, j)
    if t:
        CLASSES[t].append((i, j))
check([len(x) for x in CLASSES.values()] == [60,45,120,360,360,720,720,360,90],
      "orbit counts")


def form(*terms):
    """Matrix for 720 times a linear combination of orbit averages."""
    M = [[0]*N for _ in IDX]
    for t, weight in terms:
        pairs = CLASSES[t]
        val = 720*Q(weight)/len(pairs)
        check(val.denominator == 1, "matrix scale")
        for i, j in pairs:
            M[i][j] += int(val)
    return M


S = [form(('Y', 1), ('P', -1)),
     form(('R', 1), ('Cn', -1)),
     form(('Qx', 1), ('Y', Q(1,3))),
     form(('Qm', 1)),
     form(('Bn', 1), ('R', Q(1,2)), ('Bm', -1))]
LINEAR = [[a,b]+[0]*7 for a,b in [(360,0), (0,-720), (-240,-720), (0,-720), (0,-360)]]
OFFSET = [-360,0,0,0,0]
OBJECTIVE = [720,-540]+[0]*7


def features(i):
    """Rows of the nine matrices V, multiplied by 60. Distinct spaces are orthogonal."""
    e, f = PAIRS[i]
    U = SUP[i]
    sets = [e & f, e ^ f, ()] if POS[i] else [(), (), U]
    v = [[60*int(k in s)-10*len(s) for k in sorted(HOST)] for s in sets]
    rest = [g for g in EDGES if g <= U and g not in (e, f)]
    cells = [[e,f],rest,[],[]] if POS[i] else [[],[],[e,f],rest]
    w = [[sum(60*int(g == h)-15*len(g & h)+6 for h in cell) for g in EDGES]
         for cell in cells]
    return [[60*int(POS[i])], [60*int(not POS[i])]] + v + w


V = list(zip(*(features(i) for i in IDX)))
GROUPS = (range(2), range(2,5), range(5,9))
TRIPLES = list(map(frozenset, combinations(sorted(HOST), 3)))
MATCHINGS = list(dict.fromkeys(m for m in MATCH if m))
RT = [[(-3,1,-1,3)[len(t & u)] for t in TRIPLES] for u in TRIPLES]
RM = [[(1,-2,0,4)[len(t & u)] for t in MATCHINGS] for u in MATCHINGS]
check(mm(RT, RT) == [[12*x for x in row] for row in RT], "triple Gram square")
check(mm(RM, RM) == [[12*x for x in row] for row in RM], "matching Gram square")
R = [[RT[TRIPLES.index(SUP[i])][TRIPLES.index(SUP[j])] if POS[i] and POS[j] else 0
      for j in IDX] for i in IDX]
T = [[RM[MATCHINGS.index(MATCH[i])][MATCHINGS.index(MATCH[j])]
      if not POS[i] and not POS[j] else 0 for j in IDX] for i in IDX]


def apply(M, W):
    """Matrix product skipping zeros of the first matrix."""
    result = []
    for row in M:
        rows = [(u, w) for u,w in zip(row, W, strict=True) if u]
        result.append([sum(u*w[j] for u, w in rows) for j in range(len(W[0]))])
    return result


def inner(A, B):
    return Q(sum(dot(x,y) for x,y in zip(A,B,strict=True)), 3600)


def reduced(M):
    """Compress each quadratic form and check invariance of each feature space."""
    check(not any(map(any,apply(M,R))) and not any(map(any,apply(M,T))), "residual kernel")
    Qmat = [[0]*9 for _ in range(9)]
    for group in GROUPS:
        W = [V[a] for a in group]
        images = [apply(M,A) for A in W]
        D = [[inner(A,B) for B in W] for A in W]
        H = [[inner(A,B) for B in images] for A in W]
        coeff = mm(inverse(D), H)
        for i,a in enumerate(group):
            for j,b in enumerate(group):
                check(H[i][j] == H[j][i], "reduced symmetry")
                Qmat[a][b] = H[i][j]
            for r in IDX:
                for t in range(len(W[0][0])):
                    value = sum(coeff[j][i]*B[r][t] for j,B in enumerate(W))
                    check(value == images[i][r][t], "invariance identity")
    return Qmat


MATS = [reduced(M) for M in S]


def system(point):
    """F and its exact Jacobian, in order y r A B F C D G H lambda_1 ... lambda_5."""
    x, lam = point[:9], point[9:]
    products = [mv(M, x) for M in MATS]
    constraints = [dot(x,p)+dot(x,b)+c for p,b,c in zip(products, LINEAR, OFFSET)]
    dg = [[2*a+b for a,b in zip(p,row)] for p,row in zip(products,LINEAR)]
    grad = [a+dot(col,lam) for a,col in zip(OBJECTIVE,zip(*dg))]
    jac = [[sum(l*M[i][j] for l,M in zip(lam,MATS))*2 for j in range(9)]
           + [row[i] for row in dg] for i in range(9)]
    return grad+constraints, jac+[row+[0]*5 for row in dg]


RADIUS = Q(1,10**36)


def certify_root():
    point = [Q(x,10**9) for x in (
        517877869,108272124,103713545,-387261562,-232385157,18362367,20814458,
        53867736,38475142,-315413576,-66570200,-855640788,441432985,-58600317)]
    for _ in range(4):
        f, J = system(point)
        point = [round(x-h,48) for x,h in zip(point,mv(inverse(J), f))]
    f, J = system(point)
    C = inverse(J)
    check(max(map(abs,point)) + RADIUS < 1, "unit box")
    check(max(map(abs,f)) < Q(1,10**42), "center residual")
    check(max(sum(map(abs,row)) for row in C) < 1, "inverse norm")
    J0 = system([0]*14)[1]
    lip = [0]*14
    for k in range(14):
        Jk = system([int(j == k) for j in range(14)])[1]
        for i in range(14):
            lip[i] += sum(abs(u-v) for u,v in zip(Jk[i],J0[i]))
    check(max(lip) <= 20000, "Jacobian Lipschitz bound")
    # T(x)=x-C F(x) has derivative norm <= 20000 RADIUS on the closed box.
    check(20000*RADIUS < Q(1,2) and Q(1,10**42) < RADIUS/2, "contraction")
    print("14 equations, verified contraction at radius 10^-36, Lipschitz bound",max(lip))
    return point[:9], point[9:]


def gram(z):
    """Gram entries multiplied by den^2, using the 48-place rational center."""
    den = 60*10**48
    nums = [int(x*10**48) for x in z]
    check(all(a*60 == den*x for a,x in zip(nums,z)), "decimal center")
    rows = [[sum(nums[a]*V[a][i][t] for a in group) for group in GROUPS
             for t in range(len(V[group[0]][0]))] for i in IDX]
    base = mm(rows,list(zip(*rows)))
    a = next(i for i in IDX if POS[i])
    b = next(i for i in IDX if not POS[i])
    E2 = 60*nums[0]*den-base[a][a]
    J2 = 60*nums[1]*den-base[b][b]
    check(min(E2,J2) > den**2//100, "residual masses")
    G = [[base[i][j]+R[i][j]*Q(E2,3)+T[i][j]*Q(J2,4) for j in IDX] for i in IDX]
    return [[x/den**2 for x in row] for row in G]


def verify():
    z, lam = certify_root()
    y,r = z[:2]
    G = gram(z)
    # Every matrix coordinate before the two residuals is bounded in magnitude
    # by 9*4, and varies by at most 9*4*RADIUS. There are 22 coordinates.
    check(max(abs(u) for A in V for row in A for u in row) <= 4*60, "feature scale")
    check(3*(2*22*36**2+1)*RADIUS < Q(1,10**29), "entry perturbation")
    center = {}
    for t, pairs in CLASSES.items():
        values = {G[i][j] for i,j in pairs}
        check(len(values)==1, ("orbit equality",t))
        center[t] = values.pop()
    check(center['Y']==y and center['R']==r, "unit normalization")
    check(min(r,y-r,1-2*y+r)>Q(1,1000), "cover masses")
    # The five equations give P=(3y-1)/2, Qx=Qm=r, Bm=Bn and Cn=0 exactly.
    # Check all remaining (strict) triangle inequalities well inside the box.
    p,a,b = (center[k] for k in ('P','A','Bm'))
    slacks = [p,y-p,a,y-a,1-3*y+2*a,b,r-b,1-y-2*r+2*b,1-3*r]
    check(min(slacks)>Q(1,1000), "remaining triangle probabilities")
    check(max(lam[0],lam[1],lam[2]+lam[3]) < -Q(1,1000), "multiplier signs")
    check(max(sum(abs(v) for M in S for v in M[i]) for i in IDX) <= 72, "dual scale")
    mean = [y if POS[i] else r for i in IDX]
    # The true centered Gram K and S_lambda= sum lambda_i S_i / 720 give
    # 10^6 (K-S_lambda). Rounding each entry here changes it by <1, including
    # root-box uncertainty. The operator norm of that change is <105.
    B = [[round(10**6*(G[i][j]-mean[i]*mean[j]-
          sum(l*M[i][j] for l,M in zip(lam,S))/720))-106*int(i==j)
          for j in IDX] for i in IDX]
    digits = bareiss(B)
    print("All 105 leading principal minors positive, determinant digits",digits)
    cost = 1-y+3*r/4
    lo = Q("0.5633262238194307490789163888969241")
    check(lo+2*RADIUS<cost<lo+Q(1,10**34)-2*RADIUS, "reported interval")
    print("K6: 0.5633262238194307490789163888969241 < L_triangle/P")
    print("    < 0.5633262238194307490789163888969242")
    print("LINE_SIX_CHECKS_PASSED")


if __name__ == '__main__':
    verify()
