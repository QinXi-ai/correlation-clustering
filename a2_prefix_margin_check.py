"""Exact checks for the finite-size bounds and the weighted reduction.

Run python -B -I -S a2_prefix_margin_check.py.  The scalar bounds below
use endpoints and monotonicity, not a sweep over finitely many orders.
The separate finite tests exercise the combinatorial arguments.  No
rounding or certificate module is imported.
"""

from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, isqrt


def check(ok, name):
    if not ok:
        raise ArithmeticError(name)


def constants():
    half, factor = Q(1, 2), Q(4, 3)
    h = Q(131, 100)**2
    alpha = Q(100, 131)**3
    defect = Q(3, 500) / h**2
    check(Q(".44") < alpha < Q(".45") and defect > Q(".00203"), "prefix")
    # log h <= 2(1.31-1).  For s>=4, sqrt(s)-log(s) is nondecreasing
    # and positive at four since exp(1)>2.  Also 1+x-3/4+x^2=(x+1/2)^2.
    check(Q("1.31") * 2 * Q(".31") < 1 and 1 + 1 + half > 2, "log bounds")
    check(1 - Q(3, 4) == half**2, "exponential minorant")

    # finite.tex: s=(2P/F)^2 >= 4.  Bound the two defect coefficients
    # separately by replacing log^2(s) by s, then taking s=4.
    check(max(half, Q(3, 4)/8 + Q(1, 4)) <= 1, "late defect")
    late = (Q(3, 4) - half) / 2**3
    check(late == Q(1, 32) and (1-alpha)*late >= Q(1, 64), "capped charge")
    check(Q(".001")*(factor + Q(".56")) < Q(".999")*Q(".00203"), "late mix")
    check(Q(".001")/64 == Q(1, 64000) and Q(1, 64000)/8 == Q(1, 512000),
          "P <= 2NF")
    check(Q(1, 64000) > Q(1, 500000), "unit threshold L=N^(3/4)")

    # rate.tex: the extrema of tau and 1/n occur at n=2.
    tau = Q(1, 64)
    lo, hi, easy = Q(".45"), Q(".55"), Q(".9")
    gap = hi-half
    check(gap == half-lo and gap**-2 == 400, "hard interval")
    # Divide exceptional positives at .6.  For y>.6, use y<.9.
    floor = min(Q(".4")*gap**2, (1-easy)*Q(".1")**2)
    check(floor**-1 <= 500*2 and 32 <= 500, "exceptional costs")
    check(1-tau >= easy and 3*tau < lo and (1-easy) <= Q(25, 4)*easy,
          "block ranges")
    charge = 2*32/(easy-half)**2
    check(charge == 400 and 4*charge == 1600, "easy cuts")
    check(3*(lo-2*tau) - 9*tau > 1, "triangle exclusion")
    # The coefficients of B_0, E_0 and J after lifting the two sides.
    lifted = half + 2*3 + 1 + 1
    check(lifted == Q("8.5") <= 10 and 10*(500 + 1600) == 21000, "terminal")
    # (256n)^6 <= 2^(32n): compare the base and the growth factors
    # for n -> n+1.  This is exactly s^(6 tau) <= 2.
    check(512**6 <= 2**64 and Q(3, 2)**6 <= 2**32, "conditional survival")
    kappa = 2*(1-hi)/(2-hi)
    check(kappa == Q(18, 29) and kappa-half-Q(20, 256) >= Q(".04"), "hard gain")
    check(Q(21000, 256) <= Q("82.04") and Q("82.04")+Q(".04") <= 83,
          "survivor defect")
    # (300+s)/(.55 s^(3/2)) decreases on [512,infinity).
    check(Q(3, 4) >= hi and (Q(3, 4)*400 + 512)**2 <= hi**2*512**3,
          "hard mass")
    check(factor + Q(".56")*83 < 29999*Q(".00203"), "rate mix")
    rate = Q(".02")/(4096*30000)
    check((1-alpha)*Q(".04") >= Q(".02") and 256**3 == 4096**2
          and rate == Q(1, 6144000000) > Q(1, 10**10), "weighted rate")
    print("Finite constants for all n >= 2 verified. Rate coefficient", rate)


def reduction():
    """Bounds uniform in the original weight ratio and in n>=2."""
    # N>=1 and ceil(sqrt(n^3))>=1.  Both candidate savings apply on
    # smaller cores and their maximum delta is bounded by delta_max.
    delta_max = Q(1, 10**7)
    check(Q(1, 512000) >= delta_max >= Q(1, 10**10), "relative tolerances")
    check(Q(1, 2)/8 == Q(1, 16) and 1-2*Q(1, 8) == Q(3, 4), "grid losses")
    # F <= b^2 < 4F.  Express t/delta=1/(100 n^2) at its maximum.
    t_max = delta_max/400
    check(t_max < 2 < 16/t_max and 1-2*Q(1, 16) == Q(7, 8), "large vertices")
    check(1 < Q(8, 7) <= Q(4, 3)-3*delta_max/4 and Q(4, 3) < Q(2**2, 2),
          "fixed anchor decisions")
    # Each ordered correction costs at most 2*(t/2) of its anchor
    # pair charge.  The other low pairs cost at most 2*4*t*F each.
    check((2*Q(1, 2)+8)/100 <= Q(1, 10) and Q(3, 4)-Q(1, 10) >= Q(1, 2),
          "insertion")
    saving = Q(1, 500000)
    check(Q(8, 400) < 1 and min(Q(1, 2), (Q(1, 3)-2*t_max)/2,
                                (Q(4, 3)-Q(8, 7))/2) > saving, "absolute margin")
    # With d>=2 C n R/g, the quadratic move penalty after dividing
    # by w_j/d is <= g/4.  A missing diagonal restores >=g.
    g = Q(123038094083, 144000000000)
    check(g > 0 and -g/2 + Q(1, 2)*g/2 <= -g/4 and g > g/2, "weighted moves")
    # D_e<=W_e and at most n-2 witnesses per pair.  After dividing
    # by n*N*R^2, the two terminal charges and their mixture are bounded.
    check(max(50, Q(1, 2)+21000+10) < 23000, "prefix truncation")
    print("Weighted reduction and tolerance inequalities verified.")


def threshold_case():
    """Hit both kinds of repair in one column, with b=1 and a giant."""
    n, size = 6, 64
    delta = max(Q(1, 10**7*comb(n, 2)**3), Q(1, 10**10*(isqrt(n**3-1)+1)))
    t = delta/(100*n**2)
    w = (Q(2), Q(3), Q(4), 16/t, t, t/3)
    # Each atom has mass 1/64.  Atom 0 meets anchors 0 and 2 but
    # misses 1.  Placing vertex 5 with anchor 0 changes both decisions.
    rows = (set(range(64)), set(range(1, 65)), {0, *range(65, 128)},
            set(range(128, 192)), set(range(129, 193)), set(range(64)))
    check(all(len(row) == size for row in rows), "cover rows")
    pi = {(0, 1): 1, (1, 2): Q(1, 64), (3, 4): 1, (0, 5): 1, (2, 5): 1}
    y = {(i, j): Q(len(rows[i] & rows[j]), size) for i, j in pairs(range(n))}
    F = sum(w[i]*w[j]*(a+pi.get((i, j), 0)*(1-2*a)) for (i, j), a in y.items())
    check(F <= 1 < 4*F and w[5] < t == w[4] and w[0] == 2 and w[3] == 16/t,
          "dyadic scale and thresholds")
    extracted = {3} | {v for v in range(5) if v != 3 and y[edge(v, 3)] > Q(1, 2)}
    check(extracted == {3, 4}, "giant extraction")
    anchors = set(range(4))
    classes = [{0, 1}, {2}, {3}]

    def placement(S):
        return sum(w[5]*w[k]*(pi.get((k, 5), 0) != (k in S)) for k in anchors)

    before = after = 0
    for atom in rows[5]:
        hit = {v for v in anchors if atom in rows[v]}
        before += placement(hit)
        after += placement(next(S for S in classes if min(hit) in S))
    best = min(placement(S) for S in classes + [set()])
    check(best*size <= after and 0 < after-before <= size*2*t*F, "anchor repair")


def pairs(vertices):
    return combinations(sorted(vertices), 2)


def edge(i, j):
    return (i, j) if i < j else (j, i)


def graph_test(n, kinds):
    """Test the pivot, discard, triangle-free split and orientation bounds."""
    vertices = set(range(n))
    m = (1, 11, 2**67, 3, 97)  # integer scale, including a dominant block
    w = {(i, j): m[i]*m[j] for i, j in pairs(vertices)}
    R, strong, weak = ({e for e, v in zip(w, kinds) if v == k} for k in range(3))
    adj = {i: {j for j in vertices-{i} if edge(i, j) in R} for i in vertices}
    def mass(E):
        return sum(w[e] for e in E)

    non = strong | weak
    fee = {e for e in non if adj[e[0]] & adj[e[1]]}
    active, groups = vertices.copy(), []
    while active:
        wedges = sum(m[i]*m[j]*m[k] for i, j, k in combinations(active, 3)
                     if sum(e in R for e in pairs((i, j, k))) == 2)
        trials = []
        cost = resolved = 0
        for v in active:
            S = (adj[v] | {v}) & active
            hit = {e for e in pairs(active) if S.intersection(e)}
            err = mass((hit & R) - set(pairs(S))) + mass(non & set(pairs(S)))
            charge = mass(hit & fee)
            cost += m[v]*err
            resolved += m[v]*charge
            trials.append((err-3*charge, v, S))
        check(cost == 3*wedges <= 3*resolved, "pivot identity")
        diff, _, S = min(trials)
        check(diff <= 0, "pivot choice")
        active -= S
        groups.append(S)
    inside = {e for S in groups for e in pairs(S)}
    ri, ro = mass(non & inside), mass(R - inside)
    check(ri + ro <= 3*mass(fee), "negative clustering")
    discarded, splits = set(), []
    for S in groups:
        choices = [{i for i in S if edge(i, x) in strong} for x in vertices-S]
        A = max(choices, key=lambda C: sum(m[i] for i in C), default=set())
        discarded |= S-A
        if not A:
            continue
        if any(set(pairs(t)) <= R for t in combinations(A, 3)):
            return False  # cannot have a common strong witness in the cover
        misses = mass(non & set(pairs(A)))
        cuts, average = [], 0
        for x in A:
            left = A & adj[x]
            right = A-left
            uncut = mass(R & (set(pairs(left)) | set(pairs(right))))
            average += m[x]*uncut
            cuts.append((uncut, x, left, right))
        check(average <= sum(m[x] for x in A)*misses, "triangle-free split")
        splits.append(min(cuts)[2:])
    lost = mass(e for e in non-inside if discarded.intersection(e))
    check(lost <= 2*(ro + mass(weak)), "discarded blocks")
    total = 0
    for bits in product((0, 1), repeat=len(splits)):
        sides = [set(), set()]
        for bit, (a, b) in zip(bits, splits):
            sides[bit].update(a)
            sides[1-bit].update(b)
        joined = set(pairs(sides[0])) | set(pairs(sides[1]))
        total += mass(joined ^ non)
    bound = 2*ri + 2*ro + Q(mass(non)-ri, 2) + mass(weak)
    check(total <= (1 << len(splits))*bound, "fair flips")
    return True


def conditional_charges():
    """Check pair and triple prefix recurrences on all 32 survivor sets."""
    rows = ({0, 1}, {1, 2}, {3, 4}, {0, 1}, {1, 4})
    m = (Q(2, 3), Q(3, 2), Q(2**120), Q(1), Q(1, 2**120))
    n, V = len(rows), frozenset(range(len(rows)))
    labels = [frozenset(i for i in V if j in rows[i]) for j in range(5)]
    y = {(i, j): Q(len(rows[i] & rows[j]), 2) for i, j in pairs(V)}
    pi = {e: (Q(0) if 2 in e else Q(2, 3)) for e in y}
    p = {(i, j): m[i]*m[j]*pi[i, j] for i, j in y}
    q = {(i, j): m[i]*m[j]*(1-pi[i, j]) for i, j in y}
    F = sum(p[e]*(1-y[e])+q[e]*y[e] for e in y)
    P = sum(min(p[e]+q[e], 2*F) for e in y)
    check(F <= P <= 2*len(y)*F, "cap range")
    K, capped, terminal = {}, {}, {}
    for e, a in y.items():
        minus = a/(2-a)
        K[e] = (1-minus)*p[e] + minus*q[e]
        capped[e] = q[e]*minus + min(2*F, q[e]*(1-minus))
        D = p[e]*(1-a)*(a-Q(1, 2))**2 + q[e]*a
        H = p[e] if Q(".45") <= a <= Q(".55") else Q(0)
        terminal[e] = H/2 + 21000*n*D
        for x in V.difference(e):
            if H and all(y[edge(x, v)] <= Q(3, 32*n) for v in e):
                triple = tuple(sorted((*e, x)))
                terminal[triple] = terminal.get(triple, 0) + 10*H
    check(any(len(e) == 3 for e in terminal) and any(capped[e] < q[e] for e in y),
          "test must exercise triples and caps")
    for terms in (capped, terminal):
        base = {e: Q(sum(S.isdisjoint(e) for S in labels), len(labels)) for e in terms}

        def value(U, k):
            return sum(K.get(e, 0) + (T-K.get(e, 0))*base[e]**k
                       for e, T in terms.items() if U.issuperset(e))

        for mask in range(1 << n):
            U = frozenset(i for i in V if mask >> i & 1)
            if terms is capped:
                check(min(sum(C[e] for e in pairs(U)) for C in (q, K)) <= value(U, 0),
                      "completion with the original cap")
            for k in range(1, 4):
                total = 0
                for S in labels:
                    total += value(U-S, k-1)
                    total += sum(q[e] if S.issuperset(e) else p[e]
                                 for e in pairs(U) if not S.isdisjoint(e))
                check(total == len(labels)*value(U, k), "conditional prefix identity")
    print("Pair and triple conditional charges verified on all 32 survivor sets.")


if __name__ == "__main__":
    constants()
    reduction()
    threshold_case()
    graphs = sides = 0
    for n in range(2, 6):
        # All R/strong/weak assignments through four vertices, then all
        # simple graphs on five vertices with every nonedge strong.
        for kinds in product(range(3 if n < 5 else 2), repeat=comb(n, 2)):
            sides += graph_test(n, kinds)
            graphs += 1
    print("Weighted pivot cases", graphs, "admissible split cases", sides)
    conditional_charges()
    print("FINITE_RATE_CHECKS_PASSED")
