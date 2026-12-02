"""Classify trace-hyperplane pencils for a possible nuclear involution at order 128."""
import argparse
import json
import random
from functools import reduce
from itertools import combinations
from operator import xor
from pathlib import Path

from arc_pencils import PencilFilter, xor_sum
from arc_placements import Placement
from elation_moments import span
from maximal_hosts import binary_kernel


def dump(path, value):
    path.write_text(json.dumps(value, separators=(',', ':')) + '\n', encoding='utf-8', newline='\n')


def wedge(x, y, h):
    value = 0
    for pos, (i, j) in enumerate(combinations(range(h), 2)):
        bit = ((x >> i) & (y >> j) & 1) ^ ((x >> j) & (y >> i) & 1)
        value |= bit << pos
    return value


def shape_code(p):
    h, q, mul = p.h, p.q, p.f.mul
    finite = [x for x in range(q) if not xor_sum(p.pw[x][1 << i] for i in range(h))]
    pairs = list(combinations(range(h), 2))
    width = (h - 1) * len(finite)
    equations = []
    for gap in range(1, h // 2 + 1):
        s = 1 << gap
        j = 1 + s
        cap = q - 1 - j
        values = [v ^ p.pw[v][s] for v in (1 << k for k in range(1, h))]
        infinity = [mul[1 << i][p.pw[1 << k][s]] ^ mul[1 << k][p.pw[1 << i][s]] for i, k in pairs]
        for i in range(cap + 1):
            if i & j:
                continue
            coefficients = [mul[p.pw[a][i]][v] for a in finite for v in values]
            if i == cap:
                coefficients.extend(infinity)
            equations.extend(sum(((v >> k) & 1) << pos for pos, v in enumerate(coefficients))
                             for k in range(h))
    return finite, equations, binary_kernel(equations, width + len(pairs))


def input_data(p, alternate):
    finite, _, basis = shape_code(p)
    h = p.h
    assert len(finite) == 64 and len(basis) == 84
    # Either invariant three-space works. They give independent covers of all possible zeros.
    invariant = set()
    for a in finite[1:]:
        subspace = {0}
        for j in range(h):
            value = p.pw[a][1 << j]
            subspace |= {x ^ value for x in subspace}
        if len(subspace) == 8:
            invariant.add(tuple(sorted(subspace)))
    assert len(invariant) == 2
    subspace = sorted(invariant)[int(alternate)]
    pending = set(combinations(subspace, 4))
    pins = []
    while pending:
        points = min(pending)
        pins.append([finite.index(x) for x in points])
        pending.difference_update(tuple(sorted(p.pw[x ^ shift][1 << j] for x in points))
                                  for shift in subspace for j in range(h))
    assert len(pins) == 2
    width = h - 1
    words = [[sum(((v >> (i * width + bit)) & 1) << i for i in range(64)) for bit in range(width)]
             + [v >> (64 * width)] for v in basis]
    order = list(range(64))
    random.Random(2711 if alternate else 138).shuffle(order)
    planes = sorted({wedge(x, y, h) for x, y in combinations(range(1, p.q), 2)})
    return finite, dict(n=64, dim=84, indices=order, pins=pins, planes=planes, words=words)


def canonical_supports(p, finite, supports):
    positions = {a: i for i, a in enumerate(finite)}
    actions = [[positions[p.pw[a ^ b][1 << j]] for a in finite] for b in finite for j in range(p.h)]
    result = set()
    for support in supports:
        chosen = [i for i in range(64) if support >> i & 1]
        result.add(min(sum(1 << action[i] for i in chosen) for action in actions))
    return sorted(result)


def solve_shapes(p, finite, words, support):
    h, width = p.h, p.h - 1
    constraints = [sum(((v[b] >> i) & 1) << j for j, v in enumerate(words))
                   for i in range(64) if not (support >> i & 1) for b in range(width)]
    masks = binary_kernel(constraints, len(words))
    columns = [reduce(xor, (sum(b << (64 * i) for i, b in enumerate(v))
                            for j, v in enumerate(words) if mask >> j & 1), 0) for mask in masks]
    infinity = {wedge(x, y, h): sorted((0, x, y, x ^ y))
                for x, y in combinations(range(1, p.q), 2)}
    selected = [i for i in range(64) if support >> i & 1]
    directions = [finite[i] for i in selected]
    checks = []
    for word in span(columns)[1:]:
        top = word >> (64 * width)
        if top not in infinity:
            continue
        labels = [sum(((word >> (64 * b + i)) & 1) << (b + 1) for b in range(width)) for i in selected]
        if not all(labels):
            continue
        planes = [sorted((0, 1, x, x ^ 1)) for x in labels]
        placement = Placement(p, directions, infinity[top], planes)
        assert placement.linear().inconsistent
        checks.append(dict(infinity=infinity[top], labels=labels))
    periods = sum(all(((support >> i) ^ (support >> (i ^ b))) & 1 == 0 for i in range(64))
                  for b in range(64))
    return dict(support=hex(support), directions=directions, periods=periods,
                shortenedDimension=len(masks), incompatibleShapes=checks)


def collect(folder, alternate):
    p = PencilFilter(128)
    finite, data = input_data(p, alternate)
    assert all(finite[x] ^ finite[y] == finite[x ^ y] for x in range(64) for y in range(64))
    support = set()
    leaves = examined = 0
    for pin in range(2):
        for block in range(3):
            item = json.loads((folder / f'block-{pin}-{block}.json').read_text(encoding='utf-8-sig'))
            assert (item['pin'], item['block'], item['leaves']) == (pin, block, 167960)
            leaves += item['leaves']
            examined += item['examined']
            for mask, extra in item['masks']:
                assert int(extra) == 1 and int(mask, 16).bit_count() == 32
                support.add(int(mask, 16))
    cases = [solve_shapes(p, finite, data['words'], s) for s in canonical_supports(p, finite, support)]
    assert len(cases) == 11 and sum(len(c['incompatibleShapes']) for c in cases) == 29
    return dict(leaves=leaves, testedNonzeroWords=examined, normalizedMasks=len(support), cases=cases)


def positive_controls():
    path = Path(__file__).resolve().parent / 'results/elation-small-classes.json'
    for order in json.loads(path.read_text()):
        q = order['q']
        p = PencilFilter(q)
        finite, rows, _ = shape_code(p)
        for case in order['classes']:
            shapes = {int(a): set(points) for a, points in case['rows'].items()}
            top = shapes.pop(q)
            origin = min(top)
            ux, uy = sorted({x ^ origin for x in top} - {0})[:2]
            word = wedge(ux, uy, p.h) << (len(finite) * (p.h - 1))
            for a, points in shapes.items():
                assert a in finite
                H = {z ^ min(points) for z in points}
                assert 1 in H
                label = min(H - {0, 1}) >> 1
                word |= label << ((p.h - 1) * finite.index(a))
            assert all((r & word).bit_count() % 2 == 0 for r in rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=('prepare', 'collect', 'control'))
    parser.add_argument('folder', nargs='?', type=Path)
    parser.add_argument('--alternate', action='store_true')
    args = parser.parse_args()
    if args.action == 'control':
        positive_controls()
        print('All five known full-elation point sets satisfy the shape equations.')
    elif args.folder is None:
        parser.error('prepare and collect require a working folder')
    elif args.action == 'prepare':
        args.folder.mkdir(parents=True, exist_ok=True)
        _, data = input_data(PencilFilter(128), args.alternate)
        dump(args.folder / 'input.json', data)
    else:
        data = collect(args.folder, args.alternate)
        dump(args.folder / 'summary.json', data)
        print(data['leaves'], 'shortenings,', data['testedNonzeroWords'], 'words,',
              len(data['cases']), 'supports, all 29 placements inconsistent')
