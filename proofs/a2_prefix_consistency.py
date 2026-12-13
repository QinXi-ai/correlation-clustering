"""Cross-check the two representations, including every leaf coefficient.

This optional test is separate from the standalone proof checker.
It uses no graph data or external dependencies.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial, gcd, prod
from pathlib import Path
import json
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))

from a2_prefix_bernstein import homogeneous, indices, localize, split
from a2_prefix_polys import envelopes
import a2_prefix_replay as independent


@lru_cache(None)
def factors(degree):
    return [prod(map(factorial, e)) for e in indices(degree)]


def primitive(vec):
    factor = gcd(*vec) or 1
    return [v//factor for v in vec]


def expect_rejection(reason, function, *args):
    try:
        function(*args)
    except ValueError as err:
        if reason in str(err):
            return
        raise
    raise ValueError(('invalid witness unexpectedly accepted', reason))


def controls(mesh):
    # Disjointness, coverage, tree syntax and an actual coefficient failure.
    expect_rejection('overlap', independent.geometry, mesh + [mesh[0]])
    expect_rejection('missing volume', independent.geometry, mesh[1:])
    tet = mesh[0][1]
    expect_rejection('missing subtree', list, independent.leaves(tet, '3.'))
    expect_rejection('trailing tree data', list, independent.leaves(tet, '..'))
    expect_rejection('bad edge', list, independent.leaves(tet, '0..'))
    for tags, tet, hi, lo in mesh:
        for upper, trees in ((True, hi), (False, lo)):
            for choice, code in zip(independent.alternatives(tags, tet), trees, strict=True):
                if code != '.' and min(independent.coefficients(
                        tags, choice, upper, tet, independent.GRID)) < 0:
                    expect_rejection('negative coefficient', independent.check_leaf,
                                     tags, choice, upper, tet, independent.GRID)
                    print('Six invalid witnesses rejected, including an uncut', tags, 'root.')
                    return
    raise ValueError('no negative control found')


def comparison(mesh):
    stats = Counter()
    for tags, tet, hi, lo in mesh:
        v = tuple(tuple(Q(a, independent.GRID) for a in p) for p in tet)
        d = 15+tags.count('T')
        lower = 'low' if all(b+c >= 1 for a, b, c in v) else 'zero'
        for endpoint, trees in (('high', hi), (lower, lo)):
            for choice, p, code in zip(independent.alternatives(tags, tet),
                                       envelopes(tags, endpoint, v), trees, strict=True):
                stats['roots'] += 1
                if max(map(sum, p), default=0) > d:
                    raise ValueError('degree bound')
                stack = [localize(homogeneous(p, d), v)]
                leaves = independent.leaves(tet, code)
                for token in code:
                    term = stack.pop()
                    if token != '.':
                        stack.extend(reversed(split(term, *divmod(int(token, 16), 4))))
                        continue
                    pts, den, _ = next(leaves)
                    coeff = independent.coefficients(tags, choice, endpoint == 'high', pts, den)
                    normalized = [a*b for a, b in zip(coeff, factors(d), strict=True)]
                    if min(coeff) < 0 or primitive(term[1]) != primitive(normalized):
                        raise ValueError(('coefficient mismatch', tags, tet, endpoint, choice))
                    stats['leaves'] += 1
                    stats['coefficients'] += len(coeff)
                if stack or next(leaves, None) is not None:
                    raise ValueError('incomplete tree')
    print('All normalized arrays agree exactly after degree elevation.', dict(stats))


if __name__ == '__main__':
    root = Path(__file__).resolve().parent
    mesh = json.loads((root/'a1_search_results'/'a2_prefix_mesh.json').read_text('ascii'))
    controls(mesh)
    comparison(mesh)
