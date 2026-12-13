"""Replay the exact local inequalities for the four-thirds prefix proof."""
from collections import Counter
from functools import lru_cache
from itertools import combinations
from time import perf_counter

from pathlib import Path
import sys

if __name__ == '__main__':
    sys.path.insert(0, str(Path(__file__).resolve().parent))

from a2_prefix_polys import envelopes
from a2_prefix_domain import all_regions, check
from a2_prefix_bernstein import homogeneous, localize, indices, split, split_tet


@lru_cache(None)
def corners(d):
    return tuple(indices(d).index(tuple(d*int(i == j) for i in range(4)))
                 for j in range(4))


def edge(tet, data):
    d, v = data
    bad = indices(d)[v.index(min(v))]
    active = [i for i in range(4) if bad[i]]
    # Subdivide the cone of directions around a tight corner before
    # shrinking it radially. A homogeneous mixed term survives rescaling.
    nonzero = [i for i in active if v[corners(d)[i]]]
    def length(ij):
        return sum((a-b)**2 for a, b in zip(tet[ij[0]], tet[ij[1]]))

    if len(nonzero) >= 2 and len(nonzero) < len(active):
        best = max(combinations(nonzero, 2), key=length)
        if 16*length(best) >= max(map(length, combinations(active, 2))):
            return best
    return max(combinations(active, 2), key=length)


def prove(tet, data, stats, limit):
    """Preorder encoding. A dot is a leaf. Hex digit 4*i+j bisects ij."""
    tree = []
    stack = [(tet, data, 0)]
    while stack:
        cell, item, depth = stack.pop()
        stats['depth'] = max(stats['depth'], depth)
        d, vec = item
        if min(vec) >= 0:
            stats['proved'] += 1
            stats['coefficients'] += len(vec)
            stats['zeros'] += vec.count(0)
            tree.append('.')
            continue
        for i, index in enumerate(corners(d)):
            if vec[index] < 0:
                raise ArithmeticError(('negative vertex', cell[i], depth))
        if depth >= limit:
            raise ArithmeticError(('depth', depth, cell, indices(d)[vec.index(min(vec))]))
        i, j = edge(cell, item)
        stats['cuts'] += 1
        tree.append(format(4*i+j, 'x'))
        children = split_tet(cell, i, j)
        results = split(item, i, j)
        for k in (1, 0):
            stack.append((children[k], results[k], depth+1))
    return ''.join(tree)


def verify(negatives, verbose=False, limit=32, trees=None, mesh=None):
    stats = Counter()
    t0 = perf_counter()
    for tags, regions in all_regions():
        if sum(x in 'ND' for x in tags) != negatives:
            continue
        stats['cells'] += 1
        stats['tetrahedra'] += len(regions)
        if verbose:
            print(tags, len(regions), 'tetrahedra', flush=True)
        for k, (side, tet) in enumerate(regions):
            if mesh is not None:
                points = [[int(1200*x) for x in p] for p in tet]
                if any(1200*x != y for p, q in zip(tet, points) for x, y in zip(p, q)):
                    raise ValueError("vertex outside the 1/1200 grid")
                record = [tags, points]
                mesh.append(record)
            for name in ('high', 'low' if side else 'zero'):
                if mesh is not None:
                    record.append([])
                for branch, p in enumerate(envelopes(tags, name, tet)):
                    stats['tests'] += 1
                    code = '/'.join([tags, str(k), name, str(branch)])
                    data = homogeneous(p)
                    stats['degree'] = max(stats['degree'], data[0])
                    try:
                        tree = prove(tet, localize(data, tet), stats, limit)
                    except ArithmeticError as err:
                        print('failed', code, err, stats, flush=True)
                        raise
                    if trees is not None and tree != '.':
                        trees[code] = tree
                    if mesh is not None:
                        record[-1].append(tree)
        if verbose:
            print(dict(stats), flush=True)
    print('negatives', negatives, dict(stats), 'seconds', round(perf_counter()-t0, 2), flush=True)
    return stats


if __name__ == '__main__':
    import argparse
    import json
    parser = argparse.ArgumentParser()
    parser.add_argument('negatives', nargs='*', type=int, choices=range(4))
    parser.add_argument('--tree', type=Path)
    parser.add_argument('--mesh', type=Path)
    parser.add_argument('--verbose', action='store_true')
    parser.add_argument('--limit', type=int, default=32)
    args = parser.parse_args()
    if args.mesh and args.negatives:
        parser.error("the standalone proof requires all four sign counts")
    check()
    atlas = {} if args.tree else None
    mesh = [] if args.mesh else None
    total = Counter()
    for n in args.negatives or range(4):
        total += verify(n, args.verbose, args.limit, atlas, mesh)
    print('Verified', total['proved'], 'leaves,', total['coefficients'],
          'nonnegative coefficients, including', total['zeros'], 'zeros.')
    if atlas is not None:
        args.tree.write_text(json.dumps(atlas, sort_keys=True, indent=1)+'\n', 'ascii')
    if mesh is not None:
        args.mesh.write_text('[\n'+',\n'.join(json.dumps(row, separators=(',', ':'))
                                                   for row in mesh)+'\n]\n', 'ascii')
