"""Exact L_triangle certificate checks for the line graph of K_7.

Run with python -I -S -B a2_line_seven_check.py (Python 3.10+).
This is a standalone finite check using integers and fractions only.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from math import lcm


M = 7
D = M - 2
Y, R = Q(17, 40), Q(3, 256)
P_CYCLE, P_STAR, P_PATH = Q(11, 80), Q(383, 1280), R
P_ONE, P_MATCHING = Q(1, 2048), Q(0)
TARGET = Q(751, 1280)
U = (1 - Y) / 2
SIGMA = Q(69, 6400)
ALPHA, BETA, V = -Q(69, 8960), Q(23, 2240), Q(69, 35840)
DIAG, OVERLAP3, OVERLAP2 = Q(22149, 2293760), -Q(207, 458752), Q(421, 2293760)
ITEMS = tuple(map(frozenset, combinations(range(M), 2)))
PAIRS = tuple(combinations(range(len(ITEMS)), 2))
HOST = {(i, j): ITEMS[i] | ITEMS[j] for i, j in PAIRS}
POS = tuple(f for f in PAIRS if len(HOST[f]) == 3)
NEG = tuple(f for f in PAIRS if len(HOST[f]) == 4)
UNIT = ()


def check(ok, *context):
    if not ok:
        raise AssertionError(context)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def check_lower_bound():
    mu = Q(len(NEG), len(POS))
    check(len(NEG) == len(POS) == 105 and mu == Q(D - 1, 4), "pair counts")
    check(Y == (Q(22, D) - 1) / 8 and 1 - Y + mu*R == TARGET, "vertex")

    # Let L_k and R_k be the two centered vectors at a fixed host edge.
    # Twice the PSD slack is Var_k(L_k-R_k) + ||mean_k(L_k+R_k)||^2.
    # Check the matrix of this sum of squares after multiplying by D^3.
    columns = [tuple(sign * (D * (k == i) - 1) for k in range(D))
               for sign in (1, -1) for i in range(D)]
    for i, j in combinations_with_replacement(range(2*D), 2):
        coeff = dot(columns[i], columns[j]) + D
        if i // D == j // D:
            expected = D*D if i == j else 0
        else:
            expected = 2*D - D*D * (i % D == j % D)
        check(coeff == expected, "PSD coefficient", i, j)

    # Six evaluations determine the coefficients of 1, y, y^2, r, p, q.
    # The final point additionally checks equality in all three slacks.
    candidate = (Y, R, P_CYCLE, P_PATH)
    probes = ((0, 0, 0, 0), (1, 0, 0, 0), (2, 0, 0, 0), (0, 1, 0, 0),
              (0, 0, 1, 0), (0, 0, 0, 1), candidate)
    for probe in probes:
        y, r, p, q = map(Q, probe)
        psd = y*(1-y) - (p - y*y) + 2*((p + (D-1)*q)/D - y*y)
        triangle = p - (3*y - 1)/2
        path = r - q
        f = 4*y*y + (1 - Q(6, D))*y - (1 - Q(2, D))
        gap = Q(4*(D-1), D)*r - f
        check(gap == 2*psd + Q(2*(D-2), D)*triangle + Q(4*(D-1), D)*path,
              "quadratic inequality", probe)
        check(1 - y + mu*r - TARGET == Q(D, 4)*(y - Y)**2 + Q(D, 16)*gap,
              "completed square", probe)
        if probe == candidate:
            check(psd == triangle == path == 0, "lower bound equality")


def check_cover():
    columns = [(R, set(range(len(ITEMS))))]
    columns += [(Q(529, 1280), {i for i, e in enumerate(ITEMS) if v in e}) for v in range(M)]
    columns += [(Q(207, 1280), {i}) for i in range(len(ITEMS))]
    check(len(columns) == 29 and all(z > 0 and S for z, S in columns), "cover columns")
    for i in range(len(ITEMS)):
        check(sum(z for z, S in columns if i in S) == 1, "cover row", i)
    rates = {}
    for i, j in PAIRS:
        rates[i, j] = sum(z for z, S in columns if i in S and j in S)
        check(rates[i, j] == (Y if ITEMS[i] & ITEMS[j] else R), "cover pair", i, j)
    cost = sum(1 - rates[f] for f in POS) + sum(rates[f] for f in NEG)
    check(cost == len(POS) * TARGET, "objective")
    return rates


def triple_vectors():
    """One coordinate for each matching of three disjoint host edges."""
    matchings = [block for block in combinations(ITEMS, 3) if len(frozenset.union(*block)) == 6]
    check(len(matchings) == 105, "matching count")
    vectors = {frozenset(T): [0] * len(matchings) for T in combinations(range(M), 3)}
    for k, matching in enumerate(matchings):
        for bits in product((0, 1), repeat=3):
            T = frozenset(sorted(e)[b] for e, b in zip(matching, bits, strict=True))
            vectors[T][k] = (-1)**sum(bits)
    for edge in ITEMS:
        group = [v for T, v in vectors.items() if edge <= T]
        check(len(group) == D and all(sum(col) == 0 for col in zip(*group, strict=True)),
              "triple zero sum", edge)
    for T, S in combinations_with_replacement(vectors, 2):
        check(dot(vectors[T], vectors[S]) == (-6, 4, -6, 24)[len(T & S)],
              "triple inner product", T, S)
    return vectors


def simplex_rows():
    """Coefficients of the centered simplex v_i, chosen to sum to zero."""
    rows = {}
    k = Q(D, 2*(D-1))
    for f in POS:
        i, j = f
        center, = ITEMS[i] & ITEMS[j]
        rows[f] = tuple((v == center) - k*(v in HOST[f]) - (1 - 3*k)/M for v in range(M))
        main = U * dot(rows[f], rows[f])
        check(main == U * Q(3*D - 2, 4*(D-1)) and main + SIGMA == Y*(1-Y),
              "positive norm", f)
    for f in NEG:
        rows[f] = tuple((ALPHA if v in HOST[f] else BETA) / U for v in range(M))
        for i in range(M):
            basis = tuple((v == i) - Q(1, M) for v in range(M))
            check(U * dot(rows[f], basis) == (ALPHA if i in HOST[f] else BETA),
                  "projection onto v_i", f, i)
    check(all(sum(row) == 0 for row in rows.values()), "centered coefficients")
    check(U > 0 and SIGMA > 0 and V + DIAG == R*(1-R), "block weights")
    return rows


def negative_residual():
    """Symmetric residual on negative events, orthogonal to both positive blocks."""
    matrix = {}
    for f, g in combinations_with_replacement(NEG, 2):
        value = Q(0)
        if f == g:
            value = DIAG
        elif set(f) & set(g):
            overlap = len(HOST[f] & HOST[g])
            check(overlap in (2, 3), "shared item", f, g)
            value = OVERLAP3 if overlap == 3 else OVERLAP2
        matrix[f, g] = matrix[g, f] = value
    for f in NEG:
        row = [matrix[f, g] for g in NEG if g != f]
        check(Counter(row) == Counter({OVERLAP3: 12, OVERLAP2: 6, 0: 86}),
              "residual multiplicities", f)
        check(matrix[f, f] - sum(map(abs, row)) == Q(1029, 327680) > 0,
              "strict diagonal dominance", f)
    return matrix


def build_gram(rates):
    triples = triple_vectors()
    rows = simplex_rows()
    extra = negative_residual()
    gram = {(UNIT, UNIT): Q(1)}
    for f in PAIRS:
        gram[UNIT, f] = gram[f, UNIT] = 2*rates[f] - 1
    for f, g in combinations_with_replacement(PAIRS, 2):
        T, S = HOST[f], HOST[g]
        proj = U * dot(rows[f], rows[g])
        joint = rates[f]*rates[g] + proj
        if len(T) == len(S) == 3:
            joint += SIGMA * Q(dot(triples[T], triples[S]), 24)
        elif len(T) == len(S) == 4:
            check(proj == V * Q(7*len(T & S) - 16, 12), "negative projections", f, g)
            joint += extra[f, g]
        # Replace each indicator vector X by its signed version 2 X - h.
        signed = 1 - 2*(rates[f] + rates[g]) + 4*joint
        check(-1 <= signed <= 1 and (f != g or signed == 1), "Gram entry", f, g)
        gram[f, g] = gram[g, f] = signed
    return gram


def check_psd(gram):
    """Independent fraction-free symmetric elimination of the full signed matrix."""
    keys = (UNIT,) + POS + NEG
    n = len(keys)
    check(n == 211 and len(gram) == n*n, "Gram dimension")
    scale = lcm(*(v.denominator for v in gram.values()))
    scaled = {key: v.numerator * (scale // v.denominator) for key, v in gram.items()}
    a = [[scaled[f, g] for g in keys] for f in keys]
    # Each active upper triangle is a positive multiple of a Schur complement.
    # A zero diagonal can only be skipped if its entire active row vanishes.
    previous, rank = 1, 0
    for k in range(n):
        pivot = a[k][k]
        if pivot == 0:
            check(not any(a[k][k:]), "nonzero row at zero pivot", k)
            continue
        check(pivot > 0, "negative pivot", k)
        for i in range(k + 1, n):
            for j in range(i, n):
                a[i][j], remainder = divmod(pivot*a[i][j] - a[k][i]*a[k][j], previous)
                check(remainder == 0, "nonexact elimination", k, i, j)
        previous = pivot
        rank += 1
    check(rank == 1 + 6 + 14 + 105, "Gram rank", rank)
    return rank


def check_triangles(gram, rates):
    # Coordinates are (constant, ab, ac, bc) for the five partitions.
    outcomes = ((1, 1, 1, 1), (1, 1, -1, -1), (1, -1, 1, -1),
                (1, -1, -1, 1), (1, -1, -1, -1))
    counts = Counter()
    for a, b, c in combinations(range(len(ITEMS)), 3):
        e, f, g = ITEMS[a], ITEMS[b], ITEMS[c]
        keys = (UNIT, (a, b), (a, c), (b, c))
        marg = tuple(rates[key] for key in keys[1:])
        if len(e | f | g) == 3:
            kind, together = "cycle", P_CYCLE
        elif e & f & g:
            kind, together = "star", P_STAR
        else:
            positives = sum(bool(u & v) for u, v in combinations((e, f, g), 2))
            cases = (("matching", P_MATCHING), ("one", P_ONE), ("path", P_PATH))
            kind, together = cases[positives]
        counts[kind] += 1
        weights = (together, *(z - together for z in marg), 1 - sum(marg) + 2*together)
        check(min(weights) >= 0 and sum(weights) == 1, "partition law", a, b, c)
        for i, j in combinations_with_replacement(range(4), 2):
            moment = sum(w * v[i] * v[j] for w, v in zip(weights, outcomes, strict=True))
            check(gram[keys[i], keys[j]] == moment, "local Gram", a, b, c, i, j)
    check(counts == Counter(cycle=35, star=140, path=420, one=630, matching=105),
          "triangle types", counts)
    return sum(counts.values())


if __name__ == "__main__":
    check_lower_bound()
    cover = check_cover()
    matrix = build_gram(cover)
    total = check_triangles(matrix, cover)
    rank = check_psd(matrix)
    print(f"K_7  P=105  Q=105  L_triangle/P={TARGET}  completed-square lower bound tight")
    print(f"29 cover columns, 21 rows, 210 pair rates and {total} item triples checked.")
    print("Negative residual diagonal dominance margin = 1029/327680 in all 105 rows.")
    print(f"The full 211 by 211 signed Gram matrix is PSD with exact rank {rank}.")
    print("LINE_SEVEN_CHECKS_PASSED")
