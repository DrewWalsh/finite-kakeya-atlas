"""Normalize every proper Mathon 8-arc at order 128 by marking one Denniston 4-subarc."""
import argparse
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
import json
import random
from quadratic_classes import FIELD, INV, MUL as M, Q, power
from nine_secants import TRACE
from linear_arcs import representatives, subspaces


def planes():
    """Normalizer of every binary plane under scaling and field automorphisms."""
    by_plane = {}
    for space in subspaces(7, 2):
        if space in by_plane:
            continue
        for j in range(7):
            conjugate = [power(x, 1 << j) for x in space]
            for scale in range(1, Q):
                image = tuple(sorted(M[scale][x] for x in conjugate))
                assert image not in by_plane
                # image -> space uses inverse conjugation and the corresponding inverse scalar.
                back = (7 - j) % 7
                by_plane[image] = (space, back, power(INV[scale], 1 << back))
    assert len(by_plane) == 2667
    return by_plane


def relabel(space, coefficient, normalizers):
    """Try each of the seven choices of marked degree-four subarc."""
    images = []
    for a, b in combinations(space[1:], 2):
        if b >= a ^ b:
            continue
        h = tuple(sorted((0, a, b, a ^ b)))
        base, j, scale = normalizers[h]
        # Remove p*x+v*x^2 from the numerator on the marked plane.
        alpha_a = M[coefficient[a]][INV[a]]
        alpha_b = M[coefficient[b]][INV[b]]
        v = M[alpha_a ^ alpha_b][INV[a ^ b]]
        p = alpha_a ^ M[v][a]
        assert TRACE[p] == 0
        residual = {x: coefficient[x] ^ M[p][x] ^ M[v][M[x][x]] for x in space}
        assert all(residual[x] == 0 for x in h)
        c, = {value for x, value in residual.items() if x not in h}
        image = tuple(sorted(M[scale][power(x, 1 << j)] for x in space))
        images.append((base, image, M[scale][power(c, 1 << j)]))
    assert len(images) == 7
    return min(images)


def catalogue():
    normal = planes()
    classes = Counter()
    for base in sorted({v[0] for v in normal.values()}):
        marked = 0
        for x in range(1, Q):
            extra = tuple(sorted(x ^ a for a in base))
            if x in base or x != extra[0]:
                continue
            for c in range(1, Q):
                if len({TRACE[M[c][INV[y]]] for y in extra}) != 1:
                    continue
                space = tuple(sorted(base + extra))
                coefficients = {i: c if i in extra else 0 for i in space}
                name = relabel(space, coefficients, normal)
                classes[name] += 1
                marked += 1
        assert marked == 465
    assert Counter(classes.values()) == {7: 199, 1: 2}
    return [dict(base=h, space=s, c=c, marked=m) for (h, s, c), m in sorted(classes.items())]


def binary_kernel(rows, dimension):
    """Binary nullspace basis, with a bit per variable in a Python integer."""
    pivots = {}
    for row in rows:
        while row:
            j = row.bit_length() - 1
            if j not in pivots:
                pivots[j] = row
                break
            row ^= pivots[j]
    basis = []
    ordered = sorted(pivots.items())
    for j in range(dimension):
        if j not in pivots:
            word = 1 << j
            for i, row in ordered:
                if (row & word).bit_count() & 1:
                    word |= 1 << i
            basis.append(word)
    return basis


def independent(words):
    pivots = {}
    for v in words:
        for j in sorted(pivots, reverse=True):
            if v >> j & 1:
                v ^= pivots[j]
        if v:
            j = v.bit_length() - 1
            for i in list(pivots):
                if pivots[i] >> j & 1:
                    pivots[i] ^= v
            pivots[j] = v
    return [pivots[i] for i in sorted(pivots)]


def proper_points(case):
    base, space, c = case['base'], case['space'], case['c']
    alphas = {w: 1 if w in base else 1 ^ M[c][INV[w]] for w in space if w}
    # The external line Z=kX gives an affine chart with coordinates X/(Z+kX), Y/(Z+kX).
    k = next(k for k in range(Q) if all(TRACE[a ^ M[w][M[k][k]]] for w, a in alphas.items()))
    solutions = defaultdict(list)
    for y in range(Q):
        solutions[M[y][y] ^ y].append(y)
    points = [(0, power(w, 64)) for w in space]
    for r in range(1, Q):
        x = INV[r]
        for w, a in alphas.items():
            points.extend((x, M[x][y]) for y in solutions[a ^ M[w][M[r ^ k][r ^ k]]])
    return sorted(points)


def denniston_points(field, space):
    q = field.q
    h = q.bit_length() - 1
    mul = field.mul
    def trace(x):
        value = 0
        for _ in range(h):
            value ^= x
            x = mul[x][x]
        return value
    delta = next(x for x in range(1, q) if trace(x))
    return [(x, y) for x in range(q) for y in range(q)
            if (mul[x][x] ^ mul[x][y] ^ mul[delta][mul[y][y]]) in space]


def even_code(field, points, degree):
    """The kernel of all block-incidence rows of a maximal arc."""
    q = field.q
    assert len(points) == len(set(points)) == (degree - 1) * (q + 1) + 1
    def checks():
        for m in range(q + 1):
            blocks = [0] * q
            for i, (x, y) in enumerate(points):
                b = x if m == q else y ^ field.mul[m][x]
                blocks[b] |= 1 << i
            assert all(row.bit_count() in (0, degree) for row in blocks)
            yield from (row for row in blocks if row)
    return binary_kernel(checks(), len(points))


def columns(words, n):
    return [sum(((w >> i) & 1) << j for j, w in enumerate(words)) for i in range(n)]


def bits(values):
    """Pack successive binary digits into a word."""
    return sum((x & 1) << i for i, x in enumerate(values))


def coordinates(word, field_words):
    result = 0
    while word:
        bit = word & -word
        result ^= field_words[bit.bit_length() - 1]
        word ^= bit
    return result


def weight_count(words, target):
    result = word = 0
    for i in range(1, 1 << len(words)):
        word ^= words[(i & -i).bit_length() - 1]
        result += word.bit_count() == target
    return result


def blocks64(word, count):
    return [(word >> (64 * j)) & ((1 << 64) - 1) for j in range(count)]


def save(path, obj):
    path.write_text(json.dumps(obj, separators=(',', ':')) + '\n', encoding='utf-8', newline='\n')


def proper_inputs(folder, cases):
    save(folder / 'field.json', dict(multiply=M, inverse=[x or 0 for x in INV]))
    for index, case in enumerate(cases):
        pts = proper_points(case)
        gen = even_code(FIELD, pts, 8)
        assert len(gen) == 105
        cols = columns(gen, len(pts))
        save(folder / f'{index}.json', dict(dimension=len(gen), points=pts,
                                            columns=[blocks64(v, 2) for v in cols]))
        layers = defaultdict(list)
        equations = [0] * (Q * 7)
        for i, (x, y) in enumerate(pts):
            layers[x].append(i)
            for bit in range(7):
                if y >> bit & 1:
                    equations[7 * x + bit] ^= cols[i]
        kernel = binary_kernel(equations, len(gen))
        words = [coordinates(v, gen) for v in kernel]
        local = columns(words, len(pts))
        rays = [independent(local[i] for i in r) for _, r in sorted(layers.items())]
        assert len(kernel) == 53 and sorted(map(len, rays)) == [3] * 112 + [4]
        random.Random(1777).shuffle(rays)
        save(folder / f'central-{index}.json', dict(words=[blocks64(w, 15) for w in words], rays=rays))


def denniston_radial(points, gen, nucleus):
    cols = columns(gen, len(points))
    rows = [0] * (129 * 7 + 1)
    for i, (x, y) in enumerate(points):
        if nucleus == Q:
            ray, z = y, x
        elif x == nucleus and y == 0:
            rows[-1] = cols[i]
            continue
        elif x == nucleus:
            ray, z = Q, INV[y]
        else:
            z = INV[nucleus ^ x]
            ray = M[y][z]
        for j in range(7):
            if z >> j & 1:
                rows[7 * ray + j] ^= cols[i]
    return [coordinates(v, gen) for v in binary_kernel(rows, len(gen))]


def denniston_shape(points, radial):
    layers = defaultdict(list)
    for i, (x, y) in enumerate(points):
        layers[y].append((x, i))
    bases = []
    for _, row in sorted(layers.items()):
        origin, first = row[0]
        span = {0}
        basis = [first]
        for x, i in row:
            u = origin ^ x
            if u not in span:
                span |= {u ^ v for v in span}
                basis.append(i)
        assert len(basis) == 4 and len(row) == 8
        bases.append(basis)
    projected = []
    for word in radial:
        projected.append(bits(((word >> i) ^ (word >> row[0])) for row in bases for i in row[1:]))
    # Keep the original echelon basis order for byte-for-byte regeneration of this certificate.
    pivots = {}
    for word in projected:
        while word:
            j = word.bit_length() - 1
            if j not in pivots:
                pivots[j] = word
                break
            word ^= pivots[j]
    n = len(bases)
    assert n == 113 and len(pivots) == 66
    packed = [[sum(1 << (i % 64) for i in range(n) if i // 64 == half and word >> (3 * i + bit) & 1)
               for half in (0, 1) for bit in range(3)] for word in pivots.values()]
    indices = list(range(n))
    random.Random(318).shuffle(indices)
    return dict(n=n, dim=len(packed), words=packed, indices=indices)


def denniston_inputs(folder):
    degree4 = []
    degree8 = []
    for degree, output in ((4, degree4), (8, degree8)):
        for index, space in enumerate(representatives(FIELD, degree.bit_length() - 1, True)):
            pts = denniston_points(FIELD, space)
            gen = even_code(FIELD, pts, degree)
            if degree == 4:
                output.append(dict(space=space, dimension=len(gen), hits=weight_count(gen, 132)))
                continue
            hist = Counter()
            hits = 0
            for n in range(Q):
                radial = denniston_radial(pts, gen, n)
                hist[len(radial)] += 1
                hits += weight_count(radial, 132)
            exceptional = denniston_radial(pts, gen, Q)
            save(folder / f'denniston-{index}.json', denniston_shape(pts, exceptional))
            output.append(dict(space=space, dimension=len(gen), finite=dict(sorted(hist.items())),
                               hits=hits, infinity=len(exceptional)))
    save(folder / 'denniston.json', dict(degree4=degree4, degree8=degree8))


def collect(folder, destination):
    cases = catalogue()
    result = []
    for idx, case in enumerate(cases):
        ordinary = json.loads((folder / f'nuclei-{idx}.json').read_text(encoding='utf-8-sig'))
        center = json.loads((folder / f'center-result-{idx}.json').read_text(encoding='utf-8-sig'))
        assert ordinary['large'] == [dict(N=16512, dim=53)]
        hist = {i: n for i, n in enumerate(ordinary['dimensions']) if n}
        assert sum(hist.values()) == 16513 and not ordinary['hits'] and not center['hits']
        result.append(dict(index=idx + 1, **case, radialDimensions=hist, center=center))
    den = json.loads((folder / 'denniston.json').read_text())
    for idx, record in enumerate(den['degree8']):
        files = [json.loads((folder / f'denniston-result-{idx}-{g}.json').read_text(encoding='utf-8-sig'))
                 for g in range(4)]
        assert all(not r['masks'] for r in files)
        record.update(leaves=sum(r['leaves'] for r in files), vectors=sum(r['examined'] for r in files))
    assert all(r['hits'] == 0 for r in den['degree4'] + den['degree8'])
    save(destination, dict(fieldPolynomial=193, proper=result, denniston=den))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    cmd = parser.add_subparsers(dest='action', required=True)
    prep = cmd.add_parser('prepare')
    prep.add_argument('folder', type=Path)
    prep.add_argument('--family', choices=['all', 'proper', 'denniston'], default='all')
    complete = cmd.add_parser('collect')
    complete.add_argument('folder', type=Path)
    complete.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.action == 'prepare':
        args.folder.mkdir(parents=True, exist_ok=True)
        if args.family in ('all', 'proper'):
            proper_inputs(args.folder, catalogue())
        if args.family in ('all', 'denniston'):
            denniston_inputs(args.folder)
    else:
        collect(args.folder, args.output)
