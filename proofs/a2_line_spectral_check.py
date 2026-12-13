"""Finite regressions for the analytic spectral estimates in the line-graph note.

All calculations use integers or fractions. No result for unbounded graph order
is inferred from these examples. Run python -I -S -B a2_line_spectral_check.py.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import comb


def check(ok, why):
    if not ok:
        raise ArithmeticError(why)


def complete(m):
    """Build conflicts directly from item sets, independently of the slot formula."""
    d = m-2
    items = list(map(frozenset, combinations(range(m), 2)))
    wedges = [frozenset((e,f)) for e,f in combinations(items,2) if e & f]
    adj = {x: [] for x in wedges}
    for x,y in combinations(wedges,2):
        if x & y and len(frozenset.union(*(x ^ y))) == 4:
            adj[x].append(y)
            adj[y].append(x)
    check(len(wedges) == 3*comb(m,3) and all(len(v) == 2*(d-1) for v in adj.values()),
          "conflict degrees")

    def encode(x):
        e,f = x
        return next(iter(e & f)), *sorted(e ^ f)

    labels = {x: encode(x) for x in wedges}
    # Check the action on a spanning set of zero-sum coefficient fields.
    for t in range(m-1):
        v = [int(i == t)-int(i == m-1) for i in range(m)]
        for x,(i,j,k) in labels.items():
            arms = [labels[y] for y in adj[x]]
            check(sum(v[p] for p,_,_ in arms) == (d-1)*(v[j]+v[k]), "center image")
            check(sum(v[q]+v[r] for _,q,r in arms) ==
                  (2*d-4)*v[i]-2*(v[j]+v[k]), "leaf image")

    # The conflict form on the complementary space is bounded using T and
    # the skew part of the directed slot sums. Check the unprojected identity
    # by counting the coefficient of every ordered pair of basis wedges.
    slots = {x: {(i,j),(i,k)} for x,(i,j,k) in labels.items()}
    for x in wedges:
        rev = {(j,i) for i,j in slots[x]}
        for y in wedges:
            closing = x != y and frozenset.union(*x) == frozenset.union(*y)
            check(len(rev & slots[y])-closing == int(y in adj[x]), "incidence identity")
    # A circulation basis for skew slot fields with zero row sums.
    for i,j in combinations(range(1,m),2):
        pos = {(0,i),(i,j),(j,0)}
        u = {(v,w): int((v,w) in pos)-int((w,v) in pos) for v,w in permutations(range(m),2)}
        U = {x: sum(u[e] for e in slots[x]) for x in wedges}
        sums = Counter()
        for x in wedges:
            sums[frozenset.union(*x)] += U[x]
        check(not any(sums.values()), "triangle projection")
        for e in pos:
            check(sum(U[x] for x in wedges if e in slots[x]) == d-1, "circulation image")
        check(sum(a*a for a in U.values()) == (d-1)*sum(a*a for a in u.values()), "norm")
    return len(wedges)


def slots(n, edges, retained):
    """Allow deleted copies in a regular multigraph. Copy indices are distinct."""
    v = range(n)
    incident = [[e for e,F in enumerate(edges) if i in F] for i in v]
    D = len(incident[0])
    check(all(len(row) == D for row in incident), "regular host")
    check(len({edges[i] for i in retained}) == len(retained), "simple retained graph")
    wedges = [(i,e,f) for i in v for e,f in permutations(incident[i],2)]
    surviving = [w for w in wedges if set(w[1:]) <= retained]
    # A deterministic scalar field with data on surviving wedges only.
    W = {(i,e,f): ((i+2)*(e+f+1)+e*f)%17-8 if e in retained and f in retained else 0
         for i,e,f in wedges}
    m = {(i,e): Q(sum(W[i,e,f] for f in incident[i] if f != e), D-1)
         for i in v for e in incident[i]}
    a = [sum(m[i,e] for e in incident[i])/D for i in v]
    residual = sum((W[i,e,f]-m[i,e]-m[i,f]+a[i])**2 for i,e,f in wedges)/len(wedges)
    M, A = sum(u*u for u in m.values())/len(m), sum(u*u for u in a)/n
    check(residual == Q(sum(w*w for w in W.values()),len(wedges))-2*M+A-2*(M-A)/(D-1),
          "sampling without replacement")
    neg, closed = Counter(), Counter()
    direct = 0
    for e,E in enumerate(edges):
        for i,j in permutations(E):
            for f in incident[i]:
                if f == e:
                    continue
                for g in incident[j]:
                    if g == e:
                        continue
                    direct += W[i,e,f]*W[j,e,g]
                    if not {e,f,g} <= retained:
                        continue
                    if edges[f] & edges[g]:
                        closed[frozenset((e,f,g))] += 1
                    else:
                        neg[frozenset((f,g))] += 1
    paired = sum(2*m[i,e]*m[j,e] for e,(i,j) in enumerate(edges))
    check(direct == (D-1)**2*paired, "opposite slot factorization")
    check(all(x == 6 for x in closed.values()) and max(neg.values(),default=0) <= 8,
          "three-edge outcomes")
    return len(surviving)//2, len(closed), max(neg.values(),default=0)


def field(k, modulus):
    """Check the Cayley family independently by an integer Walsh transform."""
    q = 1 << k
    def mul(x,y):
        out = 0
        while y:
            if y & 1:
                out ^= x
            y >>= 1
            x <<= 1
            if x >= q:
                x ^= modulus
        return out
    check(all(len({mul(x,y) for y in range(q)}) == q for x in range(1,q)), "field")
    generators = {x+q*mul(x,mul(x,x)) for x in range(1,q)}
    check(len(generators)==q-1 and 0 not in generators, "degree")
    check(all((u ^ v) not in generators for u,v in combinations(generators,2)), "triangle")
    values = [int(x in generators) for x in range(q*q)]
    for bit in range(2*k):
        step = 1 << bit
        for start in range(0,q*q,2*step):
            for i in range(start,start+step):
                a,b = values[i],values[i+step]
                values[i],values[i+step] = a+b,a-b
    check(values[0] == q-1 and sum(values) == 0, "spectrum normalization")
    check(sum(a*a for a in values) == q*q*(q-1), "second moment")
    check(all((a+1)**2 <= 4*q for a in values[1:]), "character bound")
    return q, min(values)


if __name__ == "__main__":
    orders = list(range(4,12))
    print("Conflict graphs K4..K11:", [complete(m) for m in orders])
    cases = []
    for n in (8,9,11):
        E = list(map(frozenset, combinations(range(n),2)))
        cases.append(slots(n,E,set(range(len(E)))))
        cases.append(slots(n,E*2,{e+(e%2)*len(E) for e in range(len(E)) if e%5}))
        cases.append(slots(n,E,{e for e,(i,j) in enumerate(E) if (i-j)%2}))
    print("Slot cases (P, triangles, maximum multiplicity):", cases)
    data = [field(k,p) for k,p in enumerate((0b1011,0b10011,0b100101,0b1000011,
                                           0b10000011,0b100011011),start=3)]
    print("Cayley family (field size, least eigenvalue):", data)
    print("LINE_SPECTRAL_CHECKS_PASSED")
