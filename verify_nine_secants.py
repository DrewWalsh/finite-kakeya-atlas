"""Independently expand the catalogue and test every projective line and direction orbit."""
from collections import Counter
from functools import reduce
from itertools import permutations
from operator import xor
from pathlib import Path
import argparse
import json


def field(q, modulus):
    def product(a, b):
        wide = reduce(xor, (a << i for i in range(7) if b >> i & 1), 0)
        while wide >= q:
            wide ^= modulus << (wide.bit_length() - q.bit_length())
        return wide

    mul = [[product(a, b) for b in range(q)] for a in range(q)]
    inv = [0] + [mul[a].index(1) for a in range(1, q)]
    conjugates = [list(range(q + 1))]
    for _ in range(6):
        conjugates.append([mul[z][z] for z in conjugates[-1][:-1]] + [q])
    trace = [reduce(xor, (row[z] for row in conjugates)) for z in range(q)]
    return mul, inv, conjugates, trace


def pencil(directions, mul, inv, conjugates):
    """Normalize every ordered triple, using brackets on homogeneous point vectors."""
    q = len(mul)

    def bracket(x, y):
        return 0 if x == y else 1 if q in (x, y) else x ^ y

    best = None
    stabilizer = 0
    for a, b, c in permutations(directions, 3):
        factor = mul[bracket(c, a)][inv[bracket(c, b)]]
        images = [mul[factor][mul[bracket(d, b)][inv[bracket(d, a)]]] for d in directions if d != a]
        for conjugate in conjugates:
            key = tuple(sorted(conjugate[x] for x in images))
            if best is None or key < best:
                best, stabilizer = key, 1
            elif key == best:
                stabilizer += 1
    return best, stabilizer


def lines(directions, normals, offsets, mul, trace):
    q = len(mul)
    fibers = {}
    for i, (d, basis) in enumerate(zip(directions, normals, strict=True)):
        assert len(basis) == 3 and len({reduce(xor, (b for j, b in enumerate(basis) if w >> j & 1), 0)
                                      for w in range(8)}) == 8
        target = offsets >> (3 * i) & 7
        fibers[d] = [x for x in range(q) if all(trace[mul[x][b]] == (target >> j & 1)
                                                 for j, b in enumerate(basis))]
        assert len(fibers[d]) == 16
    hist = Counter({0: q + 1 - 9, 16: 9})
    for slope in range(q):
        counts = [int(slope in fibers[q])] * q
        for d, fiber in fibers.items():
            if d != q:
                for x in fiber:
                    counts[x ^ mul[slope][d]] += 1
        hist.update(counts)
    assert hist == {0: 7288, 2: 9216, 16: 9}, hist
    return sum(hist.values())


def verify(path):
    data = json.loads(path.read_text())
    mul, inv, conjugates, trace = field(data['order'], data['fieldPolynomial'])
    seen = set()
    checked = 0
    for index, record in enumerate(data['classes'], 1):
        directions = record['directions']
        assert index == record['index'] and len(set(directions)) == 9
        key, stabilizer = pencil(directions, mul, inv, conjugates)
        assert key not in seen and stabilizer == record['pencilStabilizer']
        seen.add(key)
        for offsets in record['offsets']:
            checked += lines(directions, record['normals'], offsets, mul, trace)
    assert len(seen) == 229 and checked == 232 * 16513
    print(f'{len(seen)} inequivalent pencils, {checked:,} point-line counts checked')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('catalogue', type=Path, nargs='?',
                        default=Path(__file__).with_name('results') / 'nine-secants-128.json')
    verify(parser.parse_args().catalogue)
