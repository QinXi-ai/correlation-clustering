"""Exact tetrahedra covering the sorted triple domain.

Coordinates are overlaps a <= b <= c. A plane row (p,q,r,d) denotes
p*a+q*b+r*c >= d. All operations are over the integers or rationals.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product

if __name__ == '__main__':
    from pathlib import Path
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parent))

from a2_prefix_polys import PIECES


def det(u, v, w):
    return (u[0]*(v[1]*w[2]-v[2]*w[1]) +
            u[1]*(v[2]*w[0]-v[0]*w[2]) +
            u[2]*(v[0]*w[1]-v[1]*w[0]))


def volume6(tet):
    a, b, c, d = tet
    return abs(det(*(tuple(x-y for x, y in zip(q, d)) for q in (a, b, c))))


def flip(p):
    return tuple(-x for x in p)


def total(i, j):
    return tuple(int(k in (i, j)) for k in range(3))+(1,)


def bounds(tags):
    planes = [(-1, 1, 0, 0), (0, -1, 1, 0), (1, -1, -1, -1)]
    for i, tag in enumerate(tags):
        lo, hi = PIECES[tag]
        for y, sign in ((lo, 1), (hi, -1)):
            planes.append(tuple(sign*y.denominator*int(k == i) for k in range(3))
                          +(sign*y.numerator,))
    return tuple(planes)


def vertices(planes):
    """All intersections of independent triples that satisfy every plane."""
    out = set()
    for rows in combinations(planes, 3):
        u, v, w, b = zip(*rows)
        d = det(u, v, w)
        if not d:
            continue
        x, y, z = det(b, v, w), det(u, b, w), det(u, v, b)
        if d < 0:
            x, y, z, d = -x, -y, -z, -d
        if all(p*x+q*y+r*z >= e*d for p, q, r, e in planes):
            out.add((F(x, d), F(y, d), F(z, d)))
    return tuple(sorted(out))


def facets(points, planes):
    groups = set()
    for p, q, r, d in planes:
        face = frozenset(i for i, (x, y, z) in enumerate(points) if p*x+q*y+r*z == d)
        if len(face) >= 3:
            groups.add(face)
    return sorted(groups, key=sorted)


def triangles(face, faces):
    """A polygon is a fan from one vertex to the edges not meeting it."""
    b = min(face)
    for f in faces:
        e = face & f
        if len(e) == 2 and b not in e:
            yield (b, *sorted(e))


def tetrahedra(planes):
    points = vertices(planes)
    if len(points) < 4:
        return
    faces = facets(points, planes)
    # Select a vertex that keeps the number of tetrahedra small.
    apex = max(range(len(points)),
               key=lambda i: sum(len(face)-2 for face in faces if i in face))
    for face in faces:
        if apex in face:
            continue
        for tri in triangles(face, faces):
            tet = tuple(points[k] for k in (apex, *tri))
            if volume6(tet) > 0:
                yield tet


def cells(tags):
    """Split at b+c=1, and at the other mixed-arm complement planes."""
    pairs = [(1, 2)]
    for i, j in ((0, 1), (0, 2)):
        if tags[i] == 'L' and tags[j] == 'R':
            pairs.append((i, j))
    for sides in product((0, 1), repeat=len(pairs)):
        planes = bounds(tags)+tuple(
            total(*pair) if side else flip(total(*pair))
            for side, pair in zip(sides, pairs))
        for tet in tetrahedra(planes):
            yield sides[0], tet


def all_regions():
    for s in product(PIECES, repeat=3):
        tags = ''.join(s)
        regions = list(cells(tags))
        if regions:
            yield tags, regions


def check():
    # With only the simplex constraints the volume is 1/12. Verify also
    # the volume after every subdivision by signs and by complement planes.
    ordinary = ((-1, 1, 0, 0), (0, -1, 1, 0), (1, -1, -1, -1), (1, 0, 0, 0))
    if sum(map(volume6, tetrahedra(ordinary))) != F(1, 2):
        raise ValueError("simplex volume")
    stats = defaultdict(lambda: [0, 0, F(0)])
    for tags, regions in all_regions():
        v6 = sum(volume6(t) for _, t in regions)
        if v6 != sum(map(volume6, tetrahedra(bounds(tags)))):
            raise ValueError(("volume mismatch", tags))
        entry = stats[sum(tag in 'ND' for tag in tags)]
        entry[0] += 1
        entry[1] += len(regions)
        entry[2] += v6/6
    for n in sorted(stats):
        print(n, stats[n])


if __name__ == '__main__':
    check()
