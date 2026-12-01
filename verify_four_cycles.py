"""Check projective incidences, the support census, and planted cases for all seven strata."""
import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path
from random import Random

from arc_pencils import PencilFilter, xor_sum
from four_cycle_arcs import MODULI, canonical_shape, placements, save
from verify_quadratic import powers


def check_lines(q, case):
    mul, pw = powers(q, MODULI[q])
    rows = {int(a): set(group) for a, group in case['rows'].items()}
    points = {(1, a, z) for a, group in rows.items() if a != q for z in group}
    points.update((0, 1, c) for c in rows[q])
    assert len(points) == q + 4
    def transform(p):
        x, y, z = p
        return x, x ^ y, y ^ z
    assert {transform(p) for p in points} == points
    assert any(transform(transform(p)) != p for p in points)
    hist = Counter()
    for a in range(q + 1):
        hist[len(rows.get(a, set()))] += 1
    for v in range(q):
        for u in range(q):
            hist[sum(z == mul[u][x] ^ mul[v][y] for x, y, z in points)] += 1
    assert set(hist) == {0, 2, 4} and hist[4] == q // 4 + 1 and sum(hist.values()) == q*q + q + 1
    # On each four-secant the other lines partition the finite slopes into four-sets.
    for a in rows.keys() - {q}:
        z = min(rows[a])
        slopes = [set(rows[q])]
        for b in rows.keys() - {q, a}:
            reciprocal = pw[a ^ b][q - 2]
            slopes.append({mul[z ^ w][reciprocal] for w in rows[b]})
        assert sum(map(len, slopes)) == q and set.union(*slopes) == set(range(q))
        for linear in range(1, q):
            flat = sum(len({(linear & s).bit_count() % 2 for s in block}) == 1 for block in slopes)
            assert flat % 2 == 0
    return hist


def four_subline_count(q, case):
    """Count unordered four-tuples with equianharmonic cross-ratio."""
    mul, pw = powers(q, MODULI[q])
    def bracket(a, b):
        return int(a != b) if q in (a, b) else a ^ b
    result = 0
    for a, b, c, d in combinations(map(int, case['rows']), 4):
        top = mul[bracket(a,c)][bracket(b,d)]
        bottom = mul[bracket(a,d)][bracket(b,c)]
        z = mul[top][pw[bottom][q-2]]
        result += (mul[z][z] ^ z ^ 1) == 0
    return result


def check(record, direct=None, second=None):
    rec = json.loads(record.read_text(encoding='utf-8'))
    q = rec['q']
    p = PencilFilter(q)
    computed = [(c['stabilizer'], c['largestElationGroup'], four_subline_count(q, c))
                for c in rec['classes']]
    for case in rec['classes']:
        check_lines(q, case)
    if q == 64:
        assert sorted(computed) == [(8, 2, 82), (8, 2, 84), (192, 4, 100)]
    if q == 128:
        assert len(rec['shapes']) == 10 and not rec['classes']
        assert {s['placementDimension'] for s in rec['shapes']} == {-1}
        assert sum(s['shapePass'] for s in rec['strata']) == 62
        assert all(s['k'] == 0 for s in rec['strata'] if s['shapePass'])
    def answers(rows):
        return {canonical_shape(p, c): len(c['placementClasses']) for c in rows if c['placementClasses']}
    if direct:
        original = json.loads(direct.read_text(encoding='utf-8-sig'))
        counts = {}
        for case in original['cases']:
            b, lam, beta = canonical_shape(p, case)
            _, found = placements(p, dict(B=b, **{'lambda': lam}, beta=beta))
            if found:
                counts[b, lam, beta] = len(found)
        assert counts == answers(rec['shapes'])
    if second:
        replay = json.loads(second.read_text(encoding='utf-8'))
        assert replay['shapes'] == rec['shapes'] and replay['classes'] == rec['classes']
    print(f'Order {q}, {len(rec["shapes"])} shapes, {len(computed)} classes:', computed)


def prepare_controls(data_path, folder):
    """Force a selected support through every exterior size, retaining membership and branching."""
    folder.mkdir(parents=True, exist_ok=True)
    data = json.loads(data_path.read_text())
    assert data['q'] == 128 and data['normal'] == 1
    inner, outer = data['inside'], data['outside']
    rng = Random(70341)
    for k in range(7):
        if k == 6:
            # Graph of (x,y) -> xy for x,y in GF(4). Its two output coordinates are bent.
            mul, _ = powers(4, 7)
            bset = {x | (y << 2) | (mul[x][y] << 4) for x in range(4) for y in range(4)}
            char = next(c for c in range(1,64)
                        if sum((b & c).bit_count() % 2 for b in bset) in (6, 10))
            bit = (char & -char).bit_length() - 1
            def change(x):
                rest = (x % (1 << bit)) | ((x >> (bit+1)) << bit)
                return (rest << 1) | ((x & char).bit_count() % 2)
            support = {change(x) for x in bset}
            if sum(x & 1 for x in support) == 10:
                support = {x ^ 1 for x in support}
        else:
            while True:
                support = set(rng.sample(inner, 16-k) + rng.sample(outer, k))
                counts = [sum((i & c).bit_count() % 2 for i in support) for c in range(1,64)]
                if min(min(n,16-n) for n in counts) == k:
                    break
        if k:
            offsets = [i ^ outer[0] for i in support if i in outer]
            shift = min(offsets, key=lambda t: sum(1 << outer.index(i ^ t) for i in support if i in outer))
            support = {i ^ shift for i in support}
        inside = sum(1 << j for j, x in enumerate(inner) if x in support)
        outside = sum(1 << j for j, x in enumerate(outer) if x in support)
        record = json.loads(data_path.read_text())
        # At the all-zero shape parameters, substitute the known support into each affine right-hand side.
        imposed = record['tile'] + record['balance'] + [f for i in support for f in record['local'][i]]
        for f in imposed:
            f['constant'] = ((f['insideH'] & inside).bit_count() ^ (f['outsideH'] & outside).bit_count()) % 2
        record.update(controlInterior=inside, controlExterior=outside)
        save(folder / f'plant-{k}.json', record)


def check_controls(folder):
    for k in range(7):
        rec = json.loads((folder / f'result-{k}.json').read_text(encoding='utf-8-sig'))
        assert rec['k'] == k and rec['controlSeen'] == 1
    print('Recovered all seven planted supports, once apiece.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--record', type=Path)
    parser.add_argument('--direct', type=Path, help='small-order complete support enumeration')
    parser.add_argument('--second', type=Path, help='record with a reversed branching order')
    parser.add_argument('--plant', type=Path, nargs=2, metavar=('HALF_ZERO_JSON', 'FOLDER'))
    parser.add_argument('--check-plants', type=Path)
    args = parser.parse_args()
    if args.plant:
        prepare_controls(*args.plant)
    elif args.check_plants:
        check_controls(args.check_plants)
    elif args.record:
        check(args.record, args.direct, args.second)
    else:
        parser.error('choose a record or a control operation')
