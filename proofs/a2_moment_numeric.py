"""Exact arithmetic checks for the companion paper on triangle laws and a pair Gram matrix.

Run with Python 3.10+ using only the standard library. The inputs are the constants
below, transcribed from the paper. This script checks numerical implications
and small regression examples. It does not solve an LP or call a separator.
"""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, permutations, product


HALF = Q(1, 2)
EPS = Q(1, 10**28)
BETA = Q(1, 10**19)
T = Q(1, 10**7)
TAU = T / 100
GAMMA = 48 * T
ETA = Q(9, 100)
LAM = Q(7, 100)
C = Q(1, 10**22)
ALPHA = Q(4, 3) - 2 * C
RHO = C / 1000
ALPHA_P = ALPHA - 10 * RHO
ALPHA_S = ALPHA - 20 * RHO


def check(condition, label):
    if not condition:
        raise AssertionError(label)


def check_triangles():
    """Return rational distance bounds for a wedge and an easy pair, in units of sqrt(t)."""
    def shifted(delta):
        return (delta + EPS / 2) / (1 + EPS)

    # d is half the Euclidean distance. Test both signs against the constant vector.
    for y in (0, TAU, HALF - T, HALF + T, 1 - TAU, 1):
        inner = (2 * y - 1) / (1 + EPS)
        check((1 - inner) / 2 == shifted(1 - y), "constant index")
        check((1 + inner) / 2 == shifted(y), "complemented index")
        check(shifted(y) + shifted(1 - y) == 1, "opposite squared distances")

    wedge, easy = Q("1.43"), Q(".11")
    check(1 - TAU + (HALF - T) > 1 + TAU, "easy arm excluded")
    agree = 1 - 2 * (HALF - T) + 2 * TAU
    check(shifted(agree) <= 2 * T + 2 * TAU + EPS / 2 < wedge**2 * T,
          "opposite wedge arms")
    check(shifted(TAU) <= TAU + EPS / 2 < easy**2 * T, "easy pair")
    check(shifted(HALF + T) <= HALF + T + EPS / 2 < Q(".71")**2, "good positive")
    common = (3 * (HALF - T) - 1) / 2
    delta = 2 * (HALF + T) - 2 * common
    check(common == Q(1, 4) - 3 * T / 2 and shifted(delta) < Q(".51"),
          "hard triangle discrepancy")
    check(shifted(1 - delta) > Q(".49"), "hard triangle reverse discrepancy")
    check(shifted(2 * T) - shifted(0) <= 2 * T, "hard triangle squared-distance spread")

    # Use triangle inequalities for distances, then add the spread to their squares.
    two = Q("8.18")
    close = two + 2
    check((2 * wedge)**2 < two and close == Q("10.18") < 11, "private neighbor")
    check(GAMMA - 2 * T == 46 * T, "ambiguous lower bound")
    check((Q("3.9") + 2 * wedge)**2 < 46 and Q("3.9")**2 > 11,
          "ambiguity after two opposite steps")
    check((4 * close + 2) * T < GAMMA, "all-neighbor boundary and easy anchor")
    check((3 * wedge)**2 * T < Q(".49") < 1, "three opposite steps")
    check(2 * easy < wedge, "easy and negative to the anchor")

    diameter = 2 * easy
    check(1 - 2 * TAU > HALF + T and diameter == Q(".22"), "easy blocks")
    check(wedge + 2 * diameter < 2, "negative block representatives")
    check((2 * diameter)**2 * T < (Q(".72") - Q(".71"))**2,
          "positive block representatives")
    check(Q(".72")**2 + (3 * 2)**2 * T < 1, "three steps between blocks")
    return wedge, easy


def check_rounding():
    discount = Q(".00203")
    check(Q(".006") / Q("1.31")**4 > discount, "survival discount")
    # The positive derivative factors as (x - 1/2)(5/2 - 3x).
    check(max(HALF * Q(5, 2), 1) <= 2, "defect Lipschitz constant")
    check(3 * discount <= Q(4, 3) * HALF, "marginal discrepancy charge")
    check(Q(4, 3) * 10 + 2 <= 16, "two additive tolerances")
    saving = discount * BETA - 16 * EPS
    check(saving > 2 * C + 20 * RHO == Q("2.02e-22"), "far case")
    print("Cover discount > 0.00203. Far-case saving > 2.02 * 10^-22.")

    # The interior critical point 5/6 is a maximum on [1/2+t, 1-tau].
    check(HALF + T < Q(5, 6) < 1 - TAU, "bad positive interval")
    floor = min((HALF - T) * T**2, TAU * (HALF - TAU)**2)
    check(floor == (HALF - T) * T**2 <= min((HALF + T) * T**2, TAU),
          "bad pair defect at the other endpoints")
    fy = 1 + 10 * EPS + BETA / 2
    h, b = Q("2.001"), Q("2.01e-5")
    check(fy / (HALF - T) <= h and BETA / floor < b, "hard and bad counts")

    wedge, easy = check_triangles()
    print("Triangle and PSD distance thresholds passed. Hard pairs <= 2.001 B "
          "and bad pairs < 2.01e-5 B.")

    # Gamma already bounds the shifted squared distance in a nonambiguous triangle.
    squared = (4 * GAMMA, (2 * easy)**2 * T, (2 * wedge)**2 * T)
    radii = (Q(".004382"), Q(".000070"), Q(".000905"))
    for value, cap in zip(squared, radii, strict=True):
        check(value < cap**2, "rational square-root bound")
    a0, a1, a2 = radii
    # Charge a hard triangle across its three pairs and a mixed one across two.
    pos = max((3 * a0 / 4) / 3, a1 / 2)
    neg = (a2 / 2) * HALF * 2  # center bound h_v/2, sum h_v = 2 h_R
    remaining = 2 * (2 * (1 + 1 / ETA) + HALF)
    bad = 1 + remaining / 2
    check(bad == 1 + 2 / ETA + Q(5, 2), "ambiguous triangle charge")
    isolated = 2 * LAM / (1 - LAM)
    cp = Q(3, 2) * ETA + T
    cr = T + isolated / 2 + 3 * (pos + neg) / LAM
    cb = (3 + 2 + 1) + 1 + isolated + 3 * bad / LAM
    check(cp < Q(".136") and cr < Q(".142") and cb < 1110, "repair bounds")
    near = fy + max(Q(".136"), Q(".142")) * h + 1110 * b
    check(near < Q("1.31") < ALPHA_S, "near case")
    print("Signed wedge and repair bounds passed. c_P < .136, c_R < .142, "
          "c_b < 1110 and near-case cost < 1.31 B.")


def check_optimization():
    # Cancel p^2 in the inner descent and divide outer distances by p^2.
    step = EPS**2 / 16  # p^2 times the step size
    drop = step * EPS**2 / 2 - 4 * step**2
    check(0 < step <= 1 and drop == EPS**4 / 64, "inner descent")
    check(EPS**2 / drop == 64 / EPS**2, "inner iteration bound per p^2")
    net = EPS**2 - 2 * (EPS**2 / 4)
    check(net == EPS**2 / 2 and 4 / net == 8 / EPS**2, "outer descent")
    check((1 / EPS).denominator == 1, "response grid reaches both endpoints")

    # Rational rank-one coefficients, including both parts of the Gram shift.
    for value in (Q(7, 11), EPS / (1 + EPS), 1 / (1 + EPS)):
        a, b = value.as_integer_ratio()
        integer, scale, squares = a * b, 1, []
        while integer:
            integer, digit = divmod(integer, 4)
            squares.extend([Q(scale, b)] * digit)
            scale *= 2
        check(sum(x*x for x in squares) == value, "base-four squares")
    print("PSD descent constants, response grid and rational square examples passed.")


def check_price_bounds():
    check(2 * (1 - HALF) == 1 and 2 * (1 + HALF) == 3, "oracle scaling")
    check(Q(3, 2) * (1 + EPS) < 4, "starting upper endpoint")
    # Use N <= n^2/2 and n >= 1. The price norm is divided by n^3.
    check(1 + HALF**2 / 2 <= 2, "price norm")
    # (N+n)n^2 <= n^4 since N+n = n(n+1)/2. Normalize all terms by n^4.
    # The box widths are 1 and 2n, and the gradient error is at most 1/(2K).
    projected = Q(2 + 1, 8)
    quantized = (HALF + 2) / 8
    check(projected + quantized == Q(11, 16) < 1, "online price error")
    # Per unit of membership removed, a pair may change both cost and overlap.
    for pos, other_in_column in product((0, 1), repeat=2):
        before = HALF * (1 - other_in_column) if pos else other_in_column
        after = HALF * other_in_column if pos else 0
        check(after - before + HALF * other_in_column <= 1, "row removal per neighbor")
        if not other_in_column:
            check(before - after <= HALF, "singleton addition per neighbor")
    check(Q(3, 2) + 2 + 1 <= 10, "response and regret after row repair")
    print("Price bounds passed. Projected regret plus quantization <= 11 epsilon / 16.")


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def check_price_trace():
    """Exercise both price boxes using a small grid and arbitrary responses."""
    n, k = 4, 7
    edges = tuple(combinations(range(n), 2))
    N = len(edges)
    positive = tuple(j == i + 1 for i, j in edges)
    # Mix the full part and singletons (1/3 each) with the two perfect matchings
    # crossing the parity cut (1/6 each).
    y = tuple(Q(1, 3) + Q((i + j) % 2, 6) for i, j in edges)
    limits = (HALF,) * N + (Q(n),) * n
    prices = (Q(0),) * (N + n)
    columns = ({0}, {0, 1}, {0, 1, 2}, {0, 2, 3}, {0, 1, 3})
    history, clipped = [], set()
    for j in range(k**2):
        S = columns[j % len(columns)]
        mass = Q(n, len(S))
        rows = tuple(mass * (i in S) for i in range(n))
        x = tuple(mass * (u in S and v in S) for u, v in edges)
        costs = tuple(mass * HALF * ((u in S) != (v in S)) if pos else joined
                      for (u, v), pos, joined in zip(edges, positive, x))
        a, b = prices[:N], prices[N:]
        weights = tuple(1 - z if pos else 1 + z for pos, z in zip(positive, a))
        d = tuple(b[i] - HALF * sum(z for e, pos, z in zip(edges, positive, a)
                                    if pos and i in e) for i in range(n))
        pair_gap = tuple(u - v for u, v in zip(x, y))
        row_gap = tuple(1 - r for r in rows)
        g = pair_gap + row_gap
        tilted = dot(weights, costs) + dot(d, row_gap)
        check(sum(costs) + dot(prices, g) ==
              tilted + dot(positive, a) - dot(a, y), "signed price identity")
        trial = Q(5, 3)
        q = tuple(z + (trial - sum(d)) / n for z in d)
        check(sum(q) == trial and trial - tilted ==
              mass * sum(q[i] for i in S) - dot(weights, costs), "column pricing")
        approx = tuple(Q(round(k * z), k) for z in g)
        check(max(abs(u - v) for u, v in zip(approx, g)) <= HALF / k, "nearest grid")
        check(dot(approx, approx) <= n**4, "rounded gradient")
        history.append((prices, g, approx))
        updated = tuple(p + z / k for p, z in zip(prices, approx))
        prices = tuple(max(-l, min(l, p)) for p, l in zip(updated, limits))
        clipped.update(i < N for i, (u, v) in enumerate(zip(updated, prices)) if u != v)
        check(all(2 * k**2 % p.denominator == 0 for p in prices), "price denominator")
    check(clipped == {True, False}, "trace exercises both clipping rules")
    total = tuple(map(sum, zip(*(g for _, g, _ in history))))
    p = tuple(l if s >= 0 else -l for l, s in zip(limits, total))
    actual = rounded = Q(0)
    for old, g, approx in history:
        diff = tuple(u - v for u, v in zip(p, old))
        actual += dot(diff, g)
        rounded += dot(diff, approx)
    maximum = max(dot(z, z) for _, _, z in history)
    check(rounded / k**2 <= (dot(p, p) + maximum) / (2 * k), "projected regret")
    check(abs(actual - rounded) / k**2 <= Q(N + 2 * n**2, 2 * k), "quantized regret")
    print(f"Price identity, clipping, denominators and regret passed on {k**2} test rounds.")


def intervals(vectors):
    """An interval records its length, the bits it hits and their positive signs."""
    rows = []
    for column in zip(*vectors, strict=True):
        start = Q(0)
        for end in sorted({x*x for x in column if x}):
            hit = sum(1 << i for i, x in enumerate(column) if x*x >= end)
            plus = sum(1 << i for i, x in enumerate(column) if x > 0 and x*x >= end)
            rows.append((Q(end - start), hit, plus))
            start = end
    return rows


def first_hit_law(rows, pending):
    """Return the distribution of the positive-bit mask by first-hit recursion."""
    if not pending:
        return {0: Q(1)}
    law = defaultdict(Q)
    total = sum(rate for rate, hit, _ in rows if hit & pending)
    for rate, hit, plus in rows:
        if hit & pending:
            tail = first_hit_law(rows, pending & ~hit)
            for face in (plus, hit ^ plus):
                for bits, prob in tail.items():
                    law[bits | (face & pending)] += rate * prob / (2 * total)
    return law


def full_clock_law(rows):
    """Independently sum all clock permutations and all interval sign choices."""
    law = defaultdict(Q)
    for order in permutations(rows):
        remaining = sum(rate for rate, _, _ in order)
        prob = Q(1, 2**len(rows))
        for rate, _, _ in order:
            prob *= rate / remaining
            remaining -= rate
        for faces in product((0, 1), repeat=len(rows)):
            bits = 0
            # Overwrite later labels with earlier ones, even for a negative sign.
            for (_, hit, plus), face in zip(reversed(order), reversed(faces)):
                bits = (bits & ~hit) | (plus if face else hit ^ plus)
            law[bits] += prob
    return law


def check_clocks():
    x, y = Q(3, 5), Q(4, 5)
    u, v, w = (y, x, 0), (x, y, 0), (-y, 0, -x)
    examples = ((u, v, w), (u, tuple(-z for z in u), w),
                ((1, 0, 0), (0, 1, 0), (0, 0, 1)))
    for vectors in examples:
        check(all(dot(z, z) == 1 for z in vectors), "unit vectors")
        rows = intervals(vectors)
        law = full_clock_law(rows)
        check(sum(law.values()) == 1, "clock mass")
        for pending in range(1, 8):
            marginal = defaultdict(Q)
            for bits, p in law.items():
                marginal[bits & pending] += p
            check(first_hit_law(rows, pending) == marginal, "skipping irrelevant clocks")
        check(all(law.get(i, 0) == law.get(7 ^ i, 0) for i in range(8)), "sign symmetry")
        wedge = sum(p for bits, p in law.items() if bits.bit_count() == 2)
        differences = Q(0)
        for i, j in combinations(range(3), 2):
            pair = (1 << i) | (1 << j)
            both = sum(p for bits, p in law.items() if bits & pair == pair)
            disagree = sum(p for bits, p in law.items() if bits & pair not in (0, pair))
            check(2 * both == 1 - disagree, "negative-base symmetry")
            differences += disagree
            for sign, prob in ((1, disagree), (-1, 1 - disagree)):
                coords = list(zip(vectors[i], (sign * z for z in vectors[j])))
                union = sum(max(a*a, b*b) for a, b in coords)
                split = HALF * sum(abs(a*a - b*b) for a, b in coords)
                opposite = sum(min(a*a, b*b) for a, b in coords if a*b < 0)
                bound = HALF * sum(abs(a - b) * (abs(a) + abs(b)) for a, b in coords)
                check(prob * union == split + opposite <= bound, "shared-label formula")
                check(prob <= bound and bound**2 <= sum((a - b)**2 for a, b in coords),
                      "signed squared distance bound")
        check(4 * wedge == differences and wedge <= HALF, "hard triangle symmetry")
    print("Three-bit clocks passed on 3 vector triples and all 7 nonempty submasks each.")


def check_hierarchy():
    losses = 4 * EPS / (1 - 2 * EPS)
    check(0 < losses < 1 and 1 / (1 - losses) <= 1 + 5 * EPS, "singleton splitting")
    r, root = EPS**-6, EPS**-3
    check(r.denominator == 1 and root**2 == r, "conditioning depth")
    possible_per_size = (1 / (2 * EPS)) / EPS
    error = 2 * possible_per_size / root  # incident costs sum to 2 F(y)
    check(error == EPS, "anchor mass normalization")
    check((1 + (1 + HALF) * error) * (1 + 5 * EPS) <= 1 + 10 * EPS,
          "hierarchy alignment")

    # A size-conditioned law with one fixed bit and three correlated bits.
    outcomes = ((1, 0, 1, 1), (1, 1, 0, 1), (1, 1, 1, 0))
    weights = (Q(1, 5), Q(3, 10), HALF)
    columns = tuple(zip(*outcomes))
    means = tuple(dot(weights, col) for col in columns)
    variance = tuple(m * (1 - m) for m in means)
    total = sum(variance)
    drops, squared, absolute = [], Q(0), Q(0)
    for z, mean, var in zip(columns, means, variance):
        cov = [sum(w * (x - m) * (b - mean) for w, x, b in zip(weights, col, z))
               for col, m in zip(columns, means)]
        absolute += sum(map(abs, cov))
        squared += dot(cov, cov)
        if not var:
            check(not any(cov), "fixed bit covariance")
            continue
        after = Q(0)
        for bit in (0, 1):
            branch = tuple(w * (b == bit) for w, b in zip(weights, z))
            mass = sum(branch)
            conditional = (dot(branch, col) / mass for col in columns)
            after += mass * sum(m * (1 - m) for m in conditional)
        drops.append(total - after)
        check(drops[-1] == dot(cov, cov) / var, "total variance after a bit query")
    check(max(drops) * total >= squared >= absolute**2 / len(columns)**2,
          "variance-weighted query")
    print("Hierarchy passed. Conditioning example and cover error <= epsilon F(y) checked.")


def check_trace_example():
    """Compare the centered fourth-moment formula to a full 2-by-2 Bernoulli law."""
    pi, k = Q(2, 5), 2
    states = []
    for bits in product((0, 1), repeat=k*k):
        p = pi**sum(bits) * (1 - pi)**(k*k - sum(bits))
        a, b, c, d = (x - pi for x in bits)
        trace = (a*a + b*b)**2 + (c*c + d*d)**2 + 2 * (a*c + b*d)**2
        states.append((bits, p, trace))

    def average(group):
        return sum(p * trace for _, p, trace in group) / sum(p for _, p, _ in group)

    second = pi * (1 - pi)
    fourth = pi * (1 - pi)**4 + (1 - pi) * pi**4
    theory = k*k * (fourth + 2 * (k - 1) * second**2)
    check(average(states) == theory <= 2 * k**3, "centered trace")
    for index in range(k*k):
        groups = [[s for s in states if s[0][index] == bit] for bit in (0, 1)]
        best = min(groups, key=average)
        check(average(best) <= average(states), "conditional trace")
        states = best
    check(len(states) == 1 and states[0][2] <= theory, "fixed block")


def check_product():
    check_trace_example()
    # The trace bound has coefficient 2. Normalize k^(1/4) by N.
    op = 2
    check(op**4 >= 2, "operator norm")
    root_per_pair = 6 / RHO
    deviation = (1 + 2) * op / root_per_pair
    check(root_per_pair.denominator == 1 and deviation == RHO, "block error")
    check(ALPHA_S + (ALPHA_S + 1) * deviation / HALF <= ALPHA_P, "probability ratio")

    rho = RHO
    tiny = rho / 16  # ell n^3 / R_0
    # Use R_0^2/A_0 < 4 for ignored cost and A_0/R_0^2 <= 1 for clone counts.
    check(0 < tiny < 2 and 2 * 4 * tiny == rho / 2, "ignored cost per A_0/n")
    check(16 / (rho * tiny**2) == 4096 / rho**3, "clone count per n^6")
    check(1 / (1 - Q(2, 16 - 1)) == Q(15, 13) < ALPHA_P, "fixed parts")
    check(Q(4, 4 - 1) <= 2 and 2 * tiny == rho / 8, "light insertion")
    check((1 - rho)**-2 <= 1 + 3 * rho, "rounding down the weights")
    residual = ALPHA_P + 4 * rho
    check(ALPHA_P / (1 - rho)**2 <= residual < 2 < 2**2 - 1,
          "residual ratio and heavy pair consistency")
    check(residual + rho / 2 + rho / 8 <= ALPHA, "weighted product ratio")
    print("Centered trace example and clone bounds passed. Product ratio <= 4/3 - 2 * 10^-22.")


if __name__ == "__main__":
    check_rounding()
    check_optimization()
    check_price_bounds()
    check_price_trace()
    check_clocks()
    check_hierarchy()
    check_product()
    print("Exact constants and finite examples only. This is not a full algorithm "
          "or a verification of the full proof or external results.")
    print("MOMENT_NUMERIC_CHECKS_PASSED")
