"""Positive and independent checks for the maximal-arc containment calculation."""
import argparse
from collections import Counter, defaultdict
from functools import reduce
import json
from operator import xor
from pathlib import Path
from random import Random

from maximal_hosts import M, Q, binary_kernel, blocks64, columns, independent, planes, power, relabel, save


def small_plane():
    """Rebuild the degree-four arc in PG(2,8), find 12-point even subsets, and test their lines."""
    def mul(a, b):
        p = reduce(xor, (a << j for j in range(3) if b >> j & 1), 0)
        while p >= 8:
            p ^= 11 << (p.bit_length() - 4)
        return p
    pts = [(x, y) for x in range(8) for y in range(8) if (mul(x, x) ^ mul(x, y) ^ mul(y, y)) in range(4)]
    lines = []
    for m in range(9):
        for b in range(8):
            lines.append(sum(1 << i for i, (x, y) in enumerate(pts) if (x if m == 8 else y ^ mul(m, x)) == b))
    assert len(pts) == 28 and {line.bit_count() for line in lines} == {0, 4}
    # Use direct XOR sums of code generators, including the all-zero word.
    basis = binary_kernel(lines, len(pts))
    assert len(basis) == 9
    words = [0]
    for word in basis:
        words += [v ^ word for v in words]
    candidates = [w for w in words if w.bit_count() == 12]
    for w in candidates:
        hist = Counter((w & line).bit_count() for line in lines)
        hist[0] += 1  # Affine model uses an exterior line at infinity.
        assert hist == {0: 22, 2: 48, 4: 3}
    return len(candidates)


def published_singers():
    # Table in De Clerck, De Winter and Maes, section 3. Entries are logs of alpha and lambda.
    tables = (
        ((0,0),(0,-1),(0,6),(16,2),(39,14),(93,62),(101,30)),
        ((0,0),(0,-1),(0,30),(18,2),(12,62),(33,6),(43,14)),
    )
    norms = planes()
    for degree, table in zip((1, 3), tables):
        a = next(z for z in range(2, Q) if power(z, 7) ^ power(z, degree) ^ 1 == 0)
        coeff = {0: 0}
        for alpha, lam in table:
            w = power(a, lam % 127)
            coeff[w] = M[w][1 ^ power(a, alpha % 127)]
        assert all(x ^ y in coeff and coeff[x] ^ coeff[y] == coeff[x ^ y] for x in coeff for y in coeff)
        yield relabel(tuple(sorted(coeff)), coeff, norms)


def verify(path):
    data = json.loads(path.read_text())
    proper = data['proper']
    assert len(proper) == 201 and Counter(r['marked'] for r in proper) == {7: 199, 1: 2}
    shapes = {(tuple(r['base']), tuple(r['space']), r['c']) for r in proper if r['marked'] == 1}
    assert set(published_singers()) == shapes
    assert all(sum(r['radialDimensions'].values()) == 16513 and not r['center']['hits'] for r in proper)
    assert len(data['denniston']['degree4']) == 3 and len(data['denniston']['degree8']) == 15
    print(f'{small_plane()} genuine 12-point controls; both independently published Singer equations match.')


def plant(source, destination):
    """Plant four weight-132 words to exercise each of the four erasure blocks independently."""
    raw = json.loads((source / '0.json').read_text())
    central = json.loads((source / 'central-0.json').read_text())
    original = [sum(v << (64 * j) for j, v in enumerate(limbs)) for limbs in central['words']]
    layers = defaultdict(list)
    for i, (x, _) in enumerate(raw['points']):
        layers[x].append(i)
    rows = [r for _, r in sorted(layers.items())]
    Random(1777).shuffle(rows)
    parts = [rows[:29], rows[29:57], rows[57:85], rows[85:]]
    rng = Random(7301)
    words = original.copy()
    for block in range(4):
        selected = [r for j, chunk in enumerate(parts) for r in rng.sample(chunk, 6 if j == block else 9)]
        word = 0
        for r in selected:
            mask = sum(1 << i for i in r)
            word |= next(x & mask for x in original if (x & mask).bit_count() == 4)
        assert word.bit_count() == 132
        words[block] = word
    assert len(independent(words)) == 53
    cols = columns(words, 904)
    rays = [independent(cols[i] for i in row) for row in rows]
    assert all(len(r) <= 4 for r in rays)
    destination.mkdir(parents=True, exist_ok=True)
    save(destination / 'central-0.json', dict(words=[blocks64(w, 15) for w in words], rays=rays))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--catalogue', type=Path, default=Path(__file__).with_name('results') / 'maximal-hosts-128.json')
    parser.add_argument('--plant', nargs=2, metavar=('INPUT', 'CONTROL'), type=Path)
    parser.add_argument('--check-planted', type=Path)
    args = parser.parse_args()
    if args.plant:
        plant(*args.plant)
    elif args.check_planted:
        hits = json.loads((args.check_planted / 'center-result-0.json').read_text())['hits']
        assert {1, 2, 4, 8} <= set(hits)
        print('All four planted words recovered, including the trial requiring each erasure block.')
    else:
        verify(args.catalogue)
