"""Independently enumerate every normal-plane shape and offset at order 128.

Normalize three rays to infinity, zero and one. Neither the formula for the
unique normal planes nor the five-bit shear rank is assumed by the search.
"""
import json
from itertools import combinations, permutations, product
from pathlib import Path

from linear_arcs import Field, representatives
from quadratic_classes import Q, MUL, determinant, direction_key, divide, equivalences, power


def normalized_pairs(directions):
    pairs = set()
    for infinity, zero, one in permutations(directions, 3):
        scale = divide(determinant(one, infinity), determinant(one, zero))
        rest = [MUL[scale][divide(determinant(d, zero), determinant(d, infinity))]
                for d in directions if d not in (infinity, zero, one)]
        for s in range(7):
            pairs.add(tuple(sorted(power(z, 1 << s) for z in rest)))
    return pairs


def pencils():
    remaining = set(combinations(range(2, Q), 2))
    while remaining:
        directions = (Q, 0, 1) + min(remaining)
        orbit = normalized_pairs(directions)
        assert orbit <= remaining
        remaining -= orbit
        yield directions, len(orbit)


def minors(plane):
    x, y = plane[1:3]
    return tuple(MUL[x][power(y, t)] ^ MUL[y][power(x, t)] for t in (2, 4, 8))


def relations(directions, planes, lookup):
    # Solve the four independent two-bit equations directly on the finite rays.
    # A scale on the first ray fixes the other four by plain field elimination.
    solutions = []
    for t in (2, 4, 8):
        columns = [(1, d, power(d, t), power(d, t + 1)) for d in directions[1:]]
        rows = [list(row) + [rhs] for row, rhs in zip(zip(*columns), (0, 0, 0, 1))]
        for j in range(4):
            pivot = next(i for i in range(j, 4) if rows[i][j])
            rows[j], rows[pivot] = rows[pivot], rows[j]
            rows[j] = [divide(x, rows[j][j]) for x in rows[j]]
            for i in range(4):
                if i != j:
                    c = rows[i][j]
                    rows[i] = [x ^ MUL[c][y] for x, y in zip(rows[i], rows[j])]
        solutions.append([1] + [row[-1] for row in rows])
    for first in planes:
        ratios = minors(first)
        wanted = [tuple(MUL[r][v] for r, v in zip(ratios, column)) for column in zip(*solutions)]
        if all(key in lookup for key in wanted):
            yield [lookup[key] for key in wanted]


def placements(directions, planes, traces):
    def label(plane, x):
        return traces[MUL[plane[1]][x]] + 2 * traces[MUL[plane[2]][x]]

    fibers = [[[z for z in range(Q) if label(u, z) == k] for k in range(4)] for u in planes]
    forbidden = []
    for i, j, k in combinations(range(5), 3):
        triple = (i, j, k)
        scales = (determinant(directions[j], directions[k]), determinant(directions[i], directions[k]),
                  determinant(directions[i], directions[j]))
        # A collinear triple exists iff its three scaled cosets have a zero sum.
        # Enumerate the actual pointwise sums. No trace identity is used here.
        bad = set()
        first, second, third = [[{MUL[b][z] for z in v} for v in fibers[index]]
                                 for b, index in zip(scales, triple)]
        for a, b in product(range(4), repeat=2):
            sums = {x ^ y for x in first[a] for y in second[b]}
            bad.update((a, b, c) for c in range(4) if sums & third[c])
        forbidden.append((triple, bad))
    # The first two rows can be centered independently by translation.
    for tail in product(range(4), repeat=3):
        labels = (0, 0) + tail
        if all(tuple(labels[i] for i in triple) not in bad for triple, bad in forbidden):
            yield labels, {d: tuple(fibers[i][labels[i]]) for i, d in enumerate(directions)}


def census(directory):
    from functools import reduce
    from operator import xor
    traces = [reduce(xor, (power(z, 1 << s) for s in range(7))) for z in range(Q)]
    planes = representatives(Field(Q), 2, False)
    all_planes = {tuple(sorted(MUL[c][x] for x in u)) for u in planes for c in range(1, Q)}
    lookup = {minors(u): u for u in all_planes}
    assert len(planes) == 21 and len(all_planes) == len(lookup) == 2667
    catalog = json.loads((directory / 'quadratic-classes-128.json').read_text())
    indexed = [(g['index'], {int(d): tuple(v) for d, v in g['rows'].items()})
               for g in catalog['classes'] if g['type'] == 32]
    results = []
    for directions, orbit_size in pencils():
        key = direction_key(directions)
        targets = [(i, other) for i, other in indexed if direction_key(other) == key]
        shapes = list(relations(directions, planes, lookup))
        records = []
        for normal_planes in shapes:
            for labels, rows in placements(directions, normal_planes, traces):
                matches = [i for i, other in targets if equivalences(rows, other)]
                assert len(matches) == 1
                records.append((normal_planes, labels, matches[0]))
        indices = sorted({record[2] for record in records})
        assert len(shapes) == len(indices) == 1 and len(records) == 2
        results.append(dict(directions=directions, normalizedPairs=orbit_size, shapes=len(shapes),
                            placements=records, classes=indices))
    assert sum(g['normalizedPairs'] for g in results) == 7875
    assert sorted(g['classes'][0] for g in results) == list(range(1, 22))
    return results


if __name__ == '__main__':
    directory = Path(__file__).with_name('results')
    result = census(directory)
    (directory / 'five-secants-128.json').write_text(json.dumps(result, separators=(',', ':')) + '\n',
                                                    encoding='utf-8')
    print('All 7,875 pairs give 21 pencils, one normal shape and two centered placements per pencil.')
