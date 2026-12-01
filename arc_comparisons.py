"""Compare the quadratic catalogue with binary pencils and published trace constructions."""
import json
from collections import Counter
from functools import reduce
from operator import xor
from pathlib import Path

from linear_arcs import representatives, span
from quadratic_classes import Q, MUL, FIELD, divide, direction_key, equivalences, power, read


def binary_pencil(directions):
    """Test every binary space projecting to D after fixing (1,0)."""
    directions = set(directions)
    assert 0 in directions and Q in directions
    ray = [-1] + [divide(w >> 7, w & 127) if w & 127 else Q for w in range(1, 1 << 14)]
    allowed = {w for w in range(1, 1 << 14) if ray[w] in directions} | {0}
    visited = set()
    levels = Counter()

    def extend(space, possible):
        if space in visited:
            return None
        visited.add(space)
        levels[len(space)] += 1
        if {ray[w] for w in space if w} == directions:
            return sorted(space)
        remaining = possible - space
        while remaining:
            w = min(remaining)
            coset = {w ^ v for v in space}
            remaining -= coset
            # Possible contains exactly the translates of the current space inside allowed.
            answer = extend(space | coset, {v for v in possible if v ^ w in possible})
            if answer:
                return answer
        return None

    for y in sorted(directions - {0, Q}):
        v = y << 7
        seed = frozenset((0, 1, v, v ^ 1))
        possible = {t for t in allowed if all(t ^ s in allowed for s in seed)}
        result = extend(seed, possible)
        if result:
            return result, dict(levels)
    return None, dict(levels)


TRACE = [reduce(xor, (power(x, 1 << j) for j in range(7))) for x in range(Q)]


def trace_fiber(normals, target=0):
    return tuple(x for x in range(Q) if
                 sum(TRACE[MUL[a][x]] << j for j, a in enumerate(normals)) == target)


def published_rows(normals):
    """De Boeck and Van de Voorde, Theorems 4.4 and 5.2."""
    subgroup = span(normals)
    coset = trace_fiber(normals)
    dual = [trace_fiber(normals, 1 << j)[0] for j in range(3)]
    rows = {}
    for bits, a in enumerate(subgroup):
        x, y, z = (bits >> j & 1 for j in range(3))
        shifts = (x ^ y ^ z ^ y*z, y ^ z ^ x*z, z ^ x*y)
        offset = reduce(xor, (v for v, bit in zip(dual, shifts) if bit), 0)
        rows[a] = tuple(v ^ offset for v in coset)
    if len(normals) == 3:
        rows[Q] = trace_fiber([MUL[a][a] for a in normals])
    else:
        last = normals[3]
        forms = [MUL[a][a ^ last] for a in normals[:3]]
        fourth = next(MUL[a][last] for a in subgroup if MUL[a][last] not in span(forms))
        rows[Q] = trace_fiber(forms + [fourth], 8)
    return rows


def basis(space):
    vectors = []
    for x in space:
        if x not in span(vectors):
            vectors.append(x)
    return vectors


def compare(catalog):
    groups = [(g['type'], g['index'], {int(d): tuple(v) for d, v in g['rows'].items()})
              for g in catalog['classes']]
    indexed = [(t, i, direction_key(rows), rows) for t, i, rows in groups]

    def identify(t, rows):
        key = direction_key(rows)
        matches = [i for a, i, k, other in indexed if a == t and k == key and equivalences(rows, other)]
        assert len(matches) == 1
        return matches[0]

    type16 = []
    for v in representatives(FIELD, 3, True):
        normals = basis(v)
        type16.append(dict(normals=normals, index=identify(16, published_rows(normals))))
    z = next(x for x in range(2, Q) if power(x, 7) ^ x == 1)
    type8 = []
    for e in (1, 11):
        normals = [power(z, e * j) for j in (1, 2, 4)] + [1]
        type8.append(dict(normals=normals, index=identify(8, published_rows(normals))))
    pencils = []
    for t, i, rows in groups:
        if t == 16:
            result, levels = binary_pencil(rows)
            weights = sorted(Counter((divide(w >> 7, w & 127) if w & 127 else Q)
                                     for w in result if w).values()) if result else []
            pencils.append(dict(index=i, binarySpace=result, nonzeroVectorsPerDirection=weights,
                                visitedSubspaces=levels))
    return dict(type8Published=type8, type16Published=type16, type16Pencils=pencils)


if __name__ == '__main__':
    folder = Path(__file__).with_name('results')
    result = compare(read(folder / 'quadratic-classes-128.json'))
    (folder / 'quadratic-comparisons-128.json').write_text(json.dumps(result, separators=(',', ':')) + '\n',
                                                         encoding='utf-8')
    print('Published type-eight classes', [v['index'] for v in result['type8Published']])
    print('Published type-sixteen classes', sorted(v['index'] for v in result['type16Published']))
    print('Nonlinear pencils', [v['index'] for v in result['type16Pencils'] if not v['binarySpace']])
