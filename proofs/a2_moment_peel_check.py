"""Independent exact checks for the ambiguous-triangle peeling argument.

Run with python -I -S a2_moment_peel_check.py. Only the standard library
is used. The local-law checks cover every real 0 < t <= 10^-7, gamma = 40t.
The graph checks are finite regressions on labelled graphs, not a substitute
for the general double-counting proofs.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product


SCALE = 10**7
T = (0, 1, 2)
T_EDGES = tuple(combinations(T, 2))
CONTACTS = tuple(p for p in product("HEN", repeat=3) if p.count("N") < 3)
BOUNDS = {"H": (SCALE // 2 - 1, SCALE // 2 + 1),
          "E": (SCALE - 1, SCALE), "N": (0, 1)}


def check(ok, *context):
    if not ok:
        raise AssertionError(context)


def dot(u, v):
    return sum(a * b for a, b in zip(u, v, strict=True))


def certified_maximum(rows, rhs, objective):
    """Maximize c.x over Ax <= b, x >= 0. Return None on infeasibility.

    A two-phase simplex search finds certificates. The tableau has one common
    positive denominator and one artificial variable. All returned claims are
    rechecked against the *original* integers by weak duality or Farkas' lemma.
    """
    m, n = len(rhs), len(objective)
    art = n + m
    basic = list(range(n, n + m))
    free = list(range(n)) + [art]
    data = [list(a) + [-1, b] for a, b in zip(rows, rhs, strict=True)]
    data += [[-c for c in objective] + [0, 0], [0] * n + [1, 0]]
    den = 1

    def pivot(i, j):
        nonlocal den
        row = data[i]
        p = row[j]
        check(p != 0)
        sign = 1 if p > 0 else -1
        for k, other in enumerate(data):
            if i == k:
                continue
            factor = other[j]
            for l, entry in enumerate(row):
                value = sign * (p * other[l] - factor * entry)
                other[l], remainder = divmod(value, den)
                check(remainder == 0, "nonintegral tableau update")
            other[j] = -sign * factor
        data[i] = [sign * x for x in row]
        data[i][j] = sign * den
        den = abs(p)
        basic[i], free[j] = free[j], basic[i]

    def optimize(target):
        # Bland's rule, including the tie break on the leaving variable.
        while True:
            entering = [(var, j) for j, var in enumerate(free)
                        if var != art and data[target][j] < 0]
            if not entering:
                return
            _, j = min(entering)
            candidates = [(Fraction(data[i][-1], data[i][j]), basic[i], i)
                          for i in range(m) if data[i][j] > 0]
            check(candidates, "unexpected unbounded LP")
            pivot(min(candidates)[2], j)

    def dual(target):
        y = [0] * m
        for j, var in enumerate(free):
            if n <= var < art:
                y[var - n] = data[target][j]
        check(min(y) >= 0)
        return y

    i = min(range(m), key=lambda k: (rhs[k], basic[k]))
    if rhs[i] < 0:
        pivot(i, n)
        optimize(m + 1)
        if data[m + 1][-1] < 0:
            y = dual(m + 1)
            check(dot(y, rhs) < 0 and all(dot(y, col) >= 0 for col in zip(*rows)),
                  "invalid infeasibility certificate")
            return None
        check(data[m + 1][-1] == 0)
        if art in basic:
            i = basic.index(art)
            choices = [(var, j) for j, var in enumerate(free) if data[i][j]]
            if choices:
                pivot(i, min(choices)[1])

    optimize(m)
    x = [0] * n
    for i, var in enumerate(basic):
        if var < n:
            x[var] = data[i][-1]
    y = dual(m)
    check(min(x) >= 0 and all(dot(a, x) <= b * den for a, b in zip(rows, rhs)),
          "invalid primal witness")
    check(all(dot(y, col) >= c * den for col, c in zip(zip(*rows), objective)),
          "invalid dual witness")
    check(dot(y, rhs) == dot(objective, x), "primal-dual gap")
    return Fraction(dot(objective, x), den)


def partitions(n, prefix=(0,)):
    """Restricted growth strings, one per set partition."""
    if len(prefix) == n:
        yield prefix
        return
    for label in range(max(prefix) + 2):
        yield from partitions(n, prefix + (label,))


def pair(x, y):
    return (x, y) if x < y else (y, x)


def triangle_conflict(types, n):
    # These necessary inequalities are weakest at the largest allowed t.
    for tri in combinations(range(n), 3):
        intervals = [BOUNDS[types[e]] for e in combinations(tri, 2)]
        for i in range(3):
            if (intervals[i - 1][0] + intervals[i - 2][0]
                    > SCALE + intervals[i][1]):
                return True
    return False


def local_laws():
    """Exhaust all good incidences with an all-hard labelled triangle."""
    laws = {}
    for n, expected in enumerate((1, 2, 5, 15, 52), 1):
        atoms = list(partitions(n))
        check(len(set(atoms)) == len(atoms) == expected)
        laws[n] = atoms
        # These pointwise checks justify both the interval test and the
        # easy/hard upper bounds for disagreement of the two anchor bits.
        for p in atoms:
            for a, x, y in product(range(n), repeat=3):
                check((p[a] == p[x]) + (p[a] == p[y]) <= 1 + (p[x] == p[y]))
                check(((p[a] == p[x]) != (p[a] == p[y])) <= (p[x] != p[y]))

    counts = Counter()
    bounds = []

    def verify(name, n, types, negative=None):
        counts[name, "patterns"] += 1
        check(set(types) == set(combinations(range(n), 2)))
        if triangle_conflict(types, n):
            counts[name, "triangle"] += 1
            return
        atoms = laws[n]
        same = {e: tuple(int(p[e[0]] == p[e[1]]) for p in atoms) for e in types}
        # z_P = Pr(P)/t. Its total mass is 1/t >= SCALE. Conversely every
        # such nonzero feasible vector normalizes to one of the local laws.
        rows, rhs = [[-1] * len(atoms)], [-SCALE]
        for edge, kind in types.items():
            z = same[edge]
            if kind == "H":
                rows.extend(([2 * a - 1 for a in z], [1 - 2 * a for a in z]))
                rhs.extend((2, 2))
            else:
                rows.append([1 - a for a in z] if kind == "E" else list(z))
                rhs.append(1)
        if negative is None:
            objective = [0] * len(atoms)
        else:
            x, y = negative
            check(types[pair(x, y)] == "N")
            objective = [int((p[0] == p[x]) == (p[0] == p[y])) for p in atoms]
        # Ambiguity is a union of three closed half-spaces.
        for f, g in combinations(T_EDGES, 2):
            witness = [-int(a != b) for a, b in zip(same[f], same[g])]
            maximum = certified_maximum(rows + [witness], rhs + [-40], objective)
            if maximum is None:
                counts[name, "infeasible"] += 1
            else:
                check(negative is not None and maximum <= 4,
                      name, types, negative, f, g, maximum)
                bounds.append(maximum)
                counts[name, "bounded"] += 1

    for cx in CONTACTS:
        base = dict.fromkeys(T_EDGES, "H")
        base.update({(i, 3): cx[i] for i in T})
        if cx.count("N") == 2:
            verify("private", 4, base)
        # Exactly one endpoint belongs to T. Two such endpoints cannot be N.
        for i in T:
            if cx[i] == "N":
                verify("inside4", 4, base, (i, 3))
        for xy in "HE":
            outside = base | {(i, 4): "N" for i in T} | {(3, 4): xy}
            verify("boundary", 5, outside)
        for cy in CONTACTS:
            inside = base | {(i, 4): cy[i] for i in T} | {(3, 4): "N"}
            verify("inside5", 5, inside, (3, 4))

    for name, expected in (("private", 6), ("boundary", 52),
                           ("inside4", 24), ("inside5", 676)):
        check(counts[name, "patterns"] == expected)
        check(3 * (expected - counts[name, "triangle"]) ==
              counts[name, "infeasible"] + counts[name, "bounded"])
        print(name, "patterns", expected, "triangle contradictions", counts[name, "triangle"],
              "Farkas", counts[name, "infeasible"], "bounded", counts[name, "bounded"])
    check(bounds and max(bounds) == 4, "the wedge bound should be attained")
    print("maximum good-negative agreement / t", max(bounds))


def weight_vectors(n):
    yield (1,) * n
    yield (2, 5, 13, 61, 10**12 + 1)[:n]


def weight(edges, w):
    return sum(w[i] * w[j] for i, j in edges)


def contraction():
    """The easy graph's induced two-edge paths have bad opposite pairs."""
    tested = 0
    for n in range(1, 6):
        vertices = set(range(n))
        pairs = tuple(combinations(range(n), 2))
        for bits in product((0, 1), repeat=len(pairs)):
            easy = {e for e, bit in zip(pairs, bits) if bit}
            near = [{u for u in vertices if u == v or pair(u, v) in easy}
                    for v in vertices]
            bad = {(x, y) for x, y in pairs if (x, y) not in easy and near[x] & near[y]}
            for w in weight_vectors(n):
                left = vertices.copy()
                total_errors = 0
                while left:
                    scores = []
                    for v in sorted(left):
                        part = near[v] & left
                        hit = [(i, j) for i, j in pairs if i in left and j in left
                               and (i in part or j in part)]
                        errors = weight((e for e in hit if (e in easy) !=
                                         (e[0] in part and e[1] in part)), w)
                        paid = weight((e for e in hit if e in bad), w)
                        scores.append((errors - 3 * paid, v, errors))
                    check(sum(w[v] * score for score, v, _ in scores) <= 0)
                    score, v, errors = min(scores)
                    check(score <= 0)
                    total_errors += errors
                    left -= near[v]
                check(total_errors <= 3 * weight(bad, w))
                tested += 1

    # A contracted atom has anchor-disagreement diameter <= 2t. A cross
    # negative forces representative disagreement >= 1-8t and a good positive
    # forces <= 1/2+5t. Check every bit pattern in the parity union bound.
    check(SCALE - 2 > SCALE // 2 + 1)  # two easy edges cannot close with H or N
    check(SCALE - 8 > SCALE // 2 + 5)
    check(SCALE - 24 > SCALE // 2 + 5)
    for bits in product((0, 1), repeat=4):
        violations = sum(a == b for a, b in zip(bits, bits[1:]))
        check((bits[0] == bits[-1]) <= violations)
    print("easy contraction weighted instances", tested)


def negative_pivots(vertices, edges, unknown, w):
    """Check the full weighted identity before choosing each pivot."""
    left = set(vertices)
    adj = [{j for j in vertices if pair(i, j) in edges} for i in vertices]
    unc = [{j for j in vertices if pair(i, j) in unknown} for i in vertices]
    labels = {}
    cuts = 0
    block = 0
    while left:
        candidates = [(x, y) for x, y in edges if x in left and y in left]
        if not candidates:
            labels.update({u: (block, 0) for u in left})
            break
        d = {i: sum(w[j] for j in adj[i] & left) for i in left}
        b = {i: sum(w[j] for j in unc[i] & left) for i in left}
        upper_sum = load_sum = 0
        options = []
        for x, y in candidates:
            a, c = adj[y] & left, adj[x] & left
            hit = a | c
            check(not (a & c) and x in a and y in c)
            check(all(pair(i, j) not in edges
                      for side in (a, c) for i, j in combinations(side, 2)))
            check(all(pair(i, j) in edges or pair(i, j) in unknown
                      for i in a for j in c))
            outside = left - hit
            boundary = [(i, j) for i in hit for j in adj[i] & outside]
            check(all(pair(x if i in a else y, j) in unknown for i, j in boundary))
            cost = weight(boundary, w)
            upper = d[y] * b[x] + d[x] * b[y]
            load = sum(w[u] * b[u] for u in hit)
            paid = weight(((i, j) for i, j in unknown if i in left and j in left
                           and (i in hit or j in hit)), w)
            check(cost <= upper and paid <= load <= 2 * paid)
            upper_sum += w[x] * w[y] * upper
            load_sum += w[x] * w[y] * load
            options.append((cost - load, x, y, cost))
        expanded = sum(w[i] * b[i] * sum(w[j] * d[j] for j in adj[i] & left)
                       for i in left)
        check(upper_sum == load_sum == expanded)
        score, x, y, cost = min(options)
        check(score <= 0)
        cuts += cost
        for side, neighbors in enumerate((adj[y], adj[x])):
            labels.update({v: (block, side) for v in neighbors & left})
        left -= adj[x] | adj[y]
        block += 1

    check(cuts <= 2 * weight(unknown, w))
    # Each component orientation is independently flipped. Compute twice the
    # expected cost on the constrained pairs and the free positive pairs.
    twice = hard = cut_check = 0
    for i, j in combinations(vertices, 2):
        if (i, j) in unknown:
            continue
        negative = (i, j) in edges
        different = labels[i][0] != labels[j][0]
        if not different:
            check((labels[i][1] != labels[j][1]) == negative)
        twice += w[i] * w[j] * different
        hard += w[i] * w[j] * (not negative)
        cut_check += w[i] * w[j] * (different and negative)
    check(cut_check == cuts and twice <= hard + 2 * weight(unknown, w))


def negative_graphs():
    """All N, H, U colourings through order five, filtering the two forbidden patterns."""
    counts = Counter()
    for n in range(1, 6):
        vertices = tuple(range(n))
        pairs = tuple(combinations(vertices, 2))
        for values in product("NHU", repeat=len(pairs)):
            edges = {e for e, a in zip(pairs, values) if a == "N"}
            unknown = {e for e, a in zip(pairs, values) if a == "U"}
            adj = [{j for j in vertices if pair(i, j) in edges} for i in vertices]
            if any(adj[i] & adj[j] for i, j in edges):
                counts["triangle"] += 1
                continue
            if any(any(adj[x] & adj[j] for x in adj[i])
                   for (i, j), a in zip(pairs, values) if a == "H"):
                counts["path"] += 1
                continue
            counts["admissible"] += 1
            for w in weight_vectors(n):
                negative_pivots(vertices, edges, unknown, w)
    check(sum(counts.values()) == sum(3**(n * (n - 1) // 2) for n in range(1, 6)))
    check(counts == {"triangle": 15975, "path": 10980, "admissible": 32854})
    print("negative graph colourings", dict(sorted(counts.items())), "weight profiles", 2)


def median_loads():
    """Check the proportional bad-degree charge on small graphs and blow-ups.

    Fix one labelled hard triangle, then vary every other pair over hard,
    easy, negative, bad. Multiplicity w_i means w_i easy twins. Degrees,
    pair counts and triangle multiplicities are counts in the expanded graph.
    """
    eta = Fraction(9, 100)
    counts = Counter()
    for n in range(3, 6):
        vertices = tuple(range(n))
        other = [e for e in combinations(vertices, 2) if e not in T_EDGES]
        for colors in product("HENB", repeat=len(other)):
            kind = dict.fromkeys(T_EDGES, "H") | dict(zip(other, colors))
            hard = {e for e, z in kind.items() if z == "H"}
            bad = {e for e, z in kind.items() if z == "B"}
            near = [{j for j in vertices if i == j or kind[pair(i, j)] != "N"}
                    for i in vertices]
            triangles = []
            for tri in combinations(vertices, 3):
                if not all(e in hard for e in combinations(tri, 2)):
                    continue
                good = {x for x in vertices if all(pair(x, i) not in bad for i in tri)}
                contacts = {x: len(near[x].intersection(tri)) for x in good}
                if 1 in contacts.values():
                    continue  # the local-law test rules out ambiguity
                inside = {x for x in good if contacts[x]}
                triangles.append((tri, inside))
            for w in weight_vectors(n):
                counts["graphs"] += 1
                degree = [sum(w[j] for j in near[i]) for i in vertices]
                defect = [sum(w[j] for j in vertices if pair(i, j) in bad) for i in vertices]
                hd = [sum(w[j] for j in vertices if pair(i, j) in hard) for i in vertices]
                loads = [[] for _ in vertices]
                total = Fraction(0)
                for tri, inside in triangles:
                    _, median, d = sorted(degree[i] for i in tri)
                    b = sum(defect[i] for i in tri)
                    h = weight((e for e in hard if set(e) <= inside), w)
                    check(2 * sum(w[i] for i in inside) <= 3 * d)
                    check(d <= 2 * median + b and h > 0)
                    if b * d <= eta * h:
                        counts["peelable"] += 1
                        counts["peelable with bad pairs"] += int(b > 0)
                        continue
                    counts["residual"] += 1
                    multiplicity = w[tri[0]] * w[tri[1]] * w[tri[2]]
                    total += Fraction(multiplicity, median)
                    for v in tri:
                        local = weight((e for e in hard if set(e) <= near[v]), w)
                        check(local <= h + b * degree[v])
                        # Per fixed clone of v, each opposite pair occurs at most once.
                        loads[v].append((multiplicity // w[v], b, d, median, local))
                charged = Fraction(0)
                for v, incident in enumerate(loads):
                    if not incident:
                        continue
                    count = sum(q for q, *_ in incident)
                    minimum = min(b * d for _, b, d, _, _ in incident)
                    check(count <= incident[0][-1] <= (1 + 1 / eta) * minimum)
                    profile = sum(Fraction(q, m) for q, _, _, m, _ in incident)
                    check(2 * profile <= hd[v] <= degree[v])
                    load = sum(Fraction(q, b * m) for q, b, _, m, _ in incident)
                    check(load <= Fraction(2 * count, minimum) + profile / degree[v])
                    check(load <= 2 / eta + Fraction(5, 2))
                    charged += w[v] * defect[v] * load
                check(charged == total <= (4 / eta + 5) * weight(bad, w))
    check(counts["residual"] > 0 and counts["peelable with bad pairs"] > 0)
    print("median loads", dict(sorted(counts.items())))


if __name__ == "__main__":
    local_laws()
    contraction()
    negative_graphs()
    median_loads()
    print("MOMENT_PEEL_CHECKS_PASSED")
