"""Complete the nine-ray search at order 128 using three-dimensional normal spaces."""
import argparse
from collections import Counter, defaultdict
from functools import reduce
from itertools import combinations, product
from pathlib import Path
import json
import struct

from arc_pencils import xor_sum
from elation_moments import Equations
from arc_comparisons import binary_pencil
from linear_arcs import subspaces
from quadratic_classes import MUL, INV, Q, determinant, direction_key, elation_orders, equivalences
from quadratic_lines import power


MASKS = (7, 11, 13, 19, 21)
TRACE = [xor_sum(power(z, 1 << j) for j in range(7)) for z in range(Q)]
RAW = struct.Struct('<9BH7B')


def rows_for(directions, e):
    """Coefficient rows of (a*x+b*y)^e in normalized homogeneous coordinates."""
    return [[int(i == e) if d == Q else power(d, i) for d in directions]
            for i in range(e + 1) if i & e == i]


def field_kernel(rows):
    rows = [row.copy() for row in rows]
    n = len(rows[0])
    pivots = []
    for j in range(n):
        top = len(pivots)
        loc = next((i for i in range(top, len(rows)) if rows[i][j]), None)
        if loc is None:
            continue
        rows[top], rows[loc] = rows[loc], rows[top]
        inv = INV[rows[top][j]]
        rows[top] = [MUL[inv][z] for z in rows[top]]
        for i in range(len(rows)):
            if i != top and rows[i][j]:
                c = rows[i][j]
                rows[i] = [x ^ MUL[c][y] for x, y in zip(rows[i], rows[top])]
        pivots.append(j)
    basis = []
    for k in range(n):
        if k not in pivots:
            v = [int(i == k) for i in range(n)]
            for j, row in zip(pivots, rows):
                v[j] = row[k]
            basis.append(v)
    return basis


def coefficients(space):
    return tuple(xor_sum(power(z, e) for z in space) for e in MASKS)


def triples(directions):
    for group in combinations(range(9), 3):
        i, j, k = group
        yield group, (determinant(directions[j], directions[k]), determinant(directions[i], directions[k]),
                      determinant(directions[i], directions[j]))


def normal_shapes(directions, base_planes):
    """Lift the three rank-eight moment relations, then enforce every cubic moment."""
    mats = {e: rows_for(directions, e) for e in MASKS}
    kernels = {e: field_kernel(m) for e, m in mats.items()}
    assert [len(kernels[e]) for e in (7, 19, 21)] == [1, 1, 1]
    anchor = 8
    ref = {e: [MUL[a][INV[kernels[e][0][anchor]]] for a in kernels[e][0]]
           for e in (7, 19, 21)}
    scales = [power(a, 109) for a in ref[7]]
    assert scales[anchor] == 1
    signature = defaultdict(list)
    for u in base_planes:
        c = coefficients(u)
        assert c[0] == 1
        signature[c[3:]].append((u, c))
    for start in base_planes:
        first = coefficients(start)
        options = []
        for n, lam in enumerate(scales):
            if n == anchor:
                options.append([(start, first)])
                continue
            key = tuple(MUL[MUL[first[j]][ref[e][n]]][INV[power(lam, e)]]
                        for j, e in ((3, 19), (4, 21)))
            options.append([(tuple(sorted(MUL[lam][x] for x in u)),
                             tuple(MUL[power(lam, e)][value] for e, value in zip(MASKS, c)))
                            for u, c in signature[key]])
        if not all(options):
            continue
        for selection in product(*options):
            if all(not xor_sum(MUL[c[j]][a] for (_, c), a in zip(selection, row))
                   for j, e in ((1, 11), (2, 13)) for row in mats[e]):
                yield [u for u, c in selection]


def binary_basis(space):
    result = []
    label = {0: 0}
    for u in space:
        if u not in label:
            bit = 1 << len(result)
            label.update({v ^ u: word | bit for v, word in label.items()})
            result.append(u)
    return result, label


def cosets(directions, spaces):
    """Enumerate all offset patterns modulo shears, forbidding a transverse triple."""
    labels = [binary_basis(space) for space in spaces]
    equations = Equations(27)
    # Changes of origin Z -> Z+eX+fY preserve the rays and change only the target bits.
    pivots = {}
    for j in range(14):
        u, v = (1 << j, 0) if j < 7 else (0, 1 << (j - 7))
        word = 0
        for n, (d, (basis, _)) in enumerate(zip(directions, labels)):
            a = v if d == Q else u ^ MUL[d][v]
            for bit, z in enumerate(basis):
                word |= TRACE[MUL[a][z]] << (3*n + bit)
        while word:
            k = word.bit_length()-1
            if k not in pivots:
                pivots[k] = word
                break
            word ^= pivots[k]
    for k in pivots:
        equations.add(1 << k, 0, None)
    exclusions = []
    for group, ds in triples(directions):
        common = reduce(set.intersection, ({MUL[z][INV[b]] for z in spaces[n] if z}
                                           for n, b in zip(group, ds)))
        if not common:
            return
        tests = []
        for z in binary_basis(sorted(common))[0]:
            mask = sum(labels[n][1][MUL[b][z]] << (3*n) for n, b in zip(group, ds))
            tests.append(mask)
        if len(tests) == 1:
            equations.add(tests[0], 1, group)
            if equations.inconsistent:
                return
        else:
            exclusions.append(tests)
    for choice in equations.solutions():
        if any(not any((choice & mask).bit_count() & 1 for mask in tests) for tests in exclusions):
            continue
        yield choice, fibers_from_offsets(directions, spaces, choice)


def fibers_from_offsets(directions, spaces, offsets):
    fibers = {}
    for i, (direction, space) in enumerate(zip(directions, spaces)):
        basis, _ = binary_basis(space)
        target = (offsets >> (3 * i)) & 7
        fibers[direction] = tuple(z for z in range(Q) if
                                  sum(TRACE[MUL[z][u]] << j for j, u in enumerate(basis)) == target)
    return fibers


def normalized_planes():
    spaces = [space for space in subspaces(7, 3) if xor_sum(power(x, 7) for x in space) == 1]
    planes = [dict(space=space, values=coefficients(space)[1:]) for space in sorted(spaces)]
    assert len(planes) == 93 and all(all(plane['values'][2:]) for plane in planes)
    return planes


def write_json(path, data):
    path.write_text(json.dumps(data, separators=(',', ':')) + '\n', encoding='utf-8', newline='\n')


def classify(survivors, audit, output):
    planes = [item['space'] for item in normalized_planes()]
    quadratic_file = Path(__file__).with_name('results') / 'quadratic-classes-128.json'
    quadratic = json.loads(quadratic_file.read_text())['classes']
    by_key = defaultdict(list)
    for record in quadratic:
        if record['type'] == 16:
            rows = {int(d): tuple(v) for d, v in record['rows'].items()}
            by_key[direction_key(rows)].append((record['index'], rows))
    next_index = max(i for bucket in by_key.values() for i, _ in bucket) + 1
    inputs = list(RAW.iter_unpack(survivors.read_bytes()))
    directions_checked = [list(item[:9]) for item in inputs]
    assert directions_checked == json.loads(audit.read_text()), 'Independent sieves disagree'
    assert all(item[10:12] == (9, 9) for item in inputs), 'A quartic case needs further analysis'
    result = []
    for item, directions in zip(inputs, directions_checked):
        patterns = list(normal_shapes(directions, planes))
        assert len(patterns) == 1, 'Unexpected number of normal-space solutions'
        spaces, = patterns
        choices = list(cosets(directions, spaces))
        assert choices, 'No valid placement'
        offsets, first = choices[0]
        for _, other in choices[1:]:
            assert equivalences(other, first), 'Inequivalent placements on a common pencil'
        key = direction_key(directions)
        matches = [i for i, other in by_key[key] if equivalences(first, other)]
        if matches:
            index, = matches
        else:
            index = next_index
            next_index += 1
        elations = elation_orders(first)
        binary_space, _ = binary_pencil(directions)
        result.append(dict(index=index, directions=directions,
                           normals=[binary_basis(space)[0] for space in spaces],
                           offsets=[offset for offset, _ in choices],
                           stabilizer=equivalences(first, first, count=True),
                           pencilStabilizer=item[9], elation=max(elations),
                           axesAtMaximum=elations.count(max(elations)),
                           binarySpace=binary_space))
    result.sort(key=lambda record: record['index'])
    assert [r['index'] for r in result] == list(range(1, 230))
    data = dict(order=Q, fieldPolynomial=193, type=16,
                orbitCounts=[21, 435, 6858, 104553, 1396750], classes=result)
    write_json(output, data)
    print(f'{len(result)} classes, {sum(len(r["offsets"]) for r in result)} placements, '
          f'{sum(r["elation"] < 16 for r in result)} non-elation classes')


def expand(basis):
    space = [0]
    for u in basis:
        space += [x ^ u for x in space]
    return sorted(space)


def reader(data):
    for record in data['classes']:
        rows = fibers_from_offsets(record['directions'], [expand(u) for u in record['normals']],
                                   record['offsets'][0])
        # Put a marked point (0,1,0) at infinity so every horizontal row contains one affine point.
        shear = min(rows[Q])
        graph = [-1] * Q
        for d, fiber in rows.items():
            if d == Q:
                continue
            for z in fiber:
                y = z ^ MUL[shear][d]
                assert graph[y] == -1
                graph[y] = d
        assert -1 not in graph
        yield dict(order=Q, type=16, index=record['index'], stabilizer=record['stabilizer'],
                   elation=record['elation'], binary=bool(record['binarySpace']), modulus=193,
                   xByY=graph, infinitySlopes=sorted(z ^ shear for z in rows[Q]),
                   intersections={'0': 7288, '2': 9216, '16': 9})


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='action', required=True)
    planes = commands.add_parser('planes', help='write the 93 normalized cubic signatures')
    planes.add_argument('output', type=Path)
    census = commands.add_parser('classify', help='complete both sieves and classify the placements')
    census.add_argument('survivors', type=Path)
    census.add_argument('audit', type=Path)
    census.add_argument('output', type=Path)
    export = commands.add_parser('reader', help='write the affine coordinates used by the reader')
    export.add_argument('catalogue', type=Path)
    export.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.action == 'planes':
        write_json(args.output, normalized_planes())
    elif args.action == 'classify':
        classify(args.survivors, args.audit, args.output)
    else:
        write_json(args.output, list(reader(json.loads(args.catalogue.read_text()))))
