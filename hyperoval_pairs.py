"""Prepare every marked projection of the nine specified order-128 hyperoval formulas."""
import argparse
import json
from collections import Counter
from pathlib import Path

from arc_pencils import PencilFilter, xor_sum


def hyperovals(p):
    q = p.q
    assert q == 128
    # Exponents are read modulo 127. The Subiaco parameter is one (absolute trace one).
    powers = p.pw
    exponents = {'regular': 2, 'translation4': 4, 'translation8': 8, 'Segre': 6,
                 'Glynn1': 52, 'Glynn2': 20}
    values = {name: [powers[x][k] for x in range(q)] for name, k in exponents.items()}
    values['Cherowitzo'] = [xor_sum(powers[x][k] for k in (16, 18, 52)) for x in range(q)]
    sixth = pow(6, -1, q - 1)
    values['Payne'] = [xor_sum(powers[x][k * sixth % 127] for k in (1, 3, 5)) for x in range(q)]
    values['Subiaco'] = [p.f.mul[powers[x][4] ^ powers[x][3] ^ powers[x][2] ^ x]
                          [p.f.inv[powers[x][4] ^ powers[x][2] ^ 1]] ^ powers[x][64] for x in range(q)]
    for name, y in values.items():
        pts = [(1, x, v) for x, v in enumerate(y)] + [(0, 1, 0), (0, 0, 1)]
        # Each affine point sees every nonzero finite slope exactly once.
        for x, v in enumerate(y):
            slopes = {p.f.mul[v ^ u][p.f.inv[x ^ z]] for z, u in enumerate(y) if x != z}
            assert slopes == set(range(1, q)) and len(set(y)) == q
        yield name, pts, exponents.get(name)


def marked_points(p, points, exponent):
    q = p.q
    candidates = {(1, x, y) for x in range(q) for y in range(q)}
    candidates.update((0, 1, y) for y in range(q))
    candidates.add((0, 0, 1))
    candidates.difference_update(points)
    assert len(candidates) == q*q - 1
    reps = Counter()
    for a, x, y in candidates:
        if exponent in (2, 4, 8):
            # Translations along the additive graph and diagonal scalings.
            key = (1, 0, 1) if a else (0, 1, 1)
        elif exponent:
            if not a:
                key = (0, 1, 1)
            elif x == 0:
                key = (1, 0, 1)
            else:
                ratio = p.f.mul[y][p.f.inv[p.pw[x][exponent]]]
                key = (1, 1, min(p.pw[ratio][1 << j] for j in range(p.h)))
        else:
            key = min(tuple(p.pw[z][1 << j] for z in (a, x, y)) for j in range(p.h))
        reps[key] += 1
    return sorted(reps.items())


def fibers(p, points, nucleus):
    k = next(i for i, z in enumerate(nucleus) if z)
    axes = [i for i in range(3) if i != k]
    by_ray = {}
    for point in points:
        z = p.f.mul[point[k]][p.f.inv[nucleus[k]]]
        x, y = [point[j] ^ p.f.mul[z][nucleus[j]] for j in axes]
        assert x or y
        ray = p.f.mul[y][p.f.inv[x]] if x else p.q
        height = p.f.mul[z][p.f.inv[x or y]]
        by_ray.setdefault(ray, []).append(height)
    assert len(by_ray) == 65 and all(len(v) == 2 for v in by_ray.values())
    return [(ray, z, z ^ u) for ray, (z, u) in sorted(by_ray.items())]


def prepare(folder):
    folder.mkdir(parents=True, exist_ok=True)
    p = PencilFilter(128)
    manifest = []
    for name, pts, exponent in hyperovals(p):
        representatives = marked_points(p, pts, exponent)
        payload = bytearray()
        for nucleus, _ in representatives:
            fs = fibers(p, pts, nucleus)
            payload.extend(ray for ray, _, _ in fs)
            payload.extend(d for _, _, d in fs)
        (folder / (name + '.bin')).write_bytes(payload)
        manifest.append(dict(name=name, representatives=representatives))
    (folder / 'marks.json').write_text(json.dumps(manifest, separators=(',', ':')) + '\n', encoding='utf-8')
    print(sum(len(x['representatives']) for x in manifest), 'marked projections across nine formulas')


def collect(folder, half1, half2, output):
    marks = json.loads((folder / 'marks.json').read_text())
    rows = []
    for item in marks:
        name, reps = item['name'], item['representatives']
        data = json.loads((folder / (name + '.json')).read_text(encoding='utf-8-sig'))
        assert len(data) == len(reps) and sum(size for _, size in reps) == 16383
        special = []
        maximum = 0
        checked = 0
        for (nucleus, size), (rank, fixed, intersection) in zip(reps, data):
            if fixed == 1:
                assert rank == 376 and intersection < 64
                maximum = max(maximum, intersection)
                checked += 1
            else:
                assert fixed == 2 and rank == 321
                special.append(dict(nucleus=nucleus, multiplicity=size))
        rows.append(dict(name=name, representatives=len(reps), ordinary=checked, centered=special,
                         largestOrdinaryShearIntersection=maximum if checked else None))
    one, two = (json.loads(path.read_text()) for path in (half1, half2))
    assert one['cases'] == two['cases'] and len(one['cases']) == 11
    output.write_text(json.dumps(dict(order=128, fieldPolynomial=193, hyperovals=rows,
        traceHalfSearches=[{k: v for k, v in u.items() if k != 'cases'} for u in (one, two)],
        halfPencils=one['cases']), separators=(',', ':')) + '\n', encoding='utf-8', newline='\n')
    print(sum(r['representatives'] for r in rows), 'marked projections,',
          sum(r['ordinary'] for r in rows), 'ordinary, six exceptional, no intersection of size 64')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=('prepare', 'collect'))
    parser.add_argument('folder', type=Path)
    parser.add_argument('inputs', nargs='*', type=Path)
    args = parser.parse_args()
    if args.action == 'prepare':
        prepare(args.folder)
    else:
        if len(args.inputs) != 3:
            parser.error('collect needs two nuclear-half summaries and an output path')
        collect(args.folder, *args.inputs)
