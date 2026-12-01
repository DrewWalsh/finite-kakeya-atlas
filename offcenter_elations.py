"""Eliminate all normalized off-center candidates by repeated exact affine substitution."""
import argparse
import hashlib
import json
import struct
from collections import Counter
from pathlib import Path

from maximal_hosts import coordinates
from offcenter_moments import prepare
from quadratic_classes import INV


def read_moments(path):
    data = path.read_bytes()
    rows, n, count = struct.unpack_from('<3i', data)
    size = (rows + 7) // 8
    assert len(data) == 12 + size * (n * (n - 1) // 2 + count * (n + 1))
    words = (int.from_bytes(data[k:k + size], 'little') for k in range(12, len(data), size))
    mixed = [next(words) for j in range(n) for _ in range(j)]
    cases = [[next(words) for _ in range(n + 1)] for _ in range(count)]
    return n, mixed, cases


def echelon(words):
    pivots = {}
    for word in words:
        while word:
            j = word.bit_length() - 1
            if j not in pivots:
                pivots[j] = word
                break
            word ^= pivots[j]
    return pivots


def remainder(word, pivots):
    free = 0
    while word:
        j = word.bit_length() - 1
        if j in pivots:
            word ^= pivots[j]
        else:
            free |= 1 << j
            word ^= 1 << j
    return free


def affine(target, columns):
    """All solutions of a column-map equation, as offset and kernel basis."""
    pivots, kernel = {}, []
    for i, word in enumerate(columns):
        source = 1 << i
        while word:
            j = word.bit_length() - 1
            if j not in pivots:
                pivots[j] = word, source
                break
            old, witness = pivots[j]
            word ^= old
            source ^= witness
        if not word:
            kernel.append(source)
    base = 0
    while target:
        j = target.bit_length() - 1
        if j not in pivots:
            return None
        old, witness = pivots[j]
        target ^= old
        base ^= witness
    return base, kernel


class MixedTerms:
    """Quadratic coefficients shared by systems with the same homogeneous restriction."""
    def __init__(self, n, mixed):
        self.n = n
        self.grid = [[0] * n for _ in range(n)]
        self.pivots = echelon(mixed)
        self.cache = {}
        pairs = iter(mixed)
        for j in range(n):
            for i in range(j):
                self.grid[i][j] = self.grid[j][i] = next(pairs)

    def value(self, word):
        result = 0
        while word:
            bit = word & -word
            word ^= bit
            result ^= coordinates(word, self.grid[bit.bit_length() - 1])
        return result

    def restriction(self, basis, cache):
        key = tuple(basis)
        if cache and key in self.cache:
            return self.cache[key]
        polar = [[coordinates(w, row) for row in self.grid] for w in basis]
        mixed = [coordinates(basis[i], polar[j]) for j in range(len(basis)) for i in range(j)]
        result = MixedTerms(len(basis), mixed), [self.value(w) for w in basis], polar
        if cache:
            self.cache[key] = result
        return result

    def substitute(self, constant, linear, offset, basis, cache=False):
        new_constant = self.value(offset) ^ coordinates(offset, linear) ^ constant
        restricted, diagonal, polar = self.restriction(basis, cache)
        new_linear = [coordinates(w, linear) ^ d ^ coordinates(offset, p)
                      for w, d, p in zip(basis, diagonal, polar)]
        return restricted, new_constant, new_linear

    def linear_necessity(self, constant, linear):
        return affine(remainder(constant, self.pivots),
                      [remainder(w, self.pivots) for w in linear])


def compress(mixed, cases):
    words = mixed + [w for c in cases for w in c]
    selected = sorted(echelon(words))
    def pack(w):
        return sum(((w >> j) & 1) << i for i, j in enumerate(selected))
    return [pack(w) for w in mixed], [[pack(w) for w in c] for c in cases], len(selected)


def binary_planes(columns):
    return sorted({tuple(sorted((0, a, b, a ^ b))) for a in columns if a
                   for b in columns if b and a != b})


def stage(part, quadrics, offset, basis):
    form, constant, linear = part.substitute(quadrics[0], quadrics[1:], offset, basis, True)
    depth = 0
    while True:
        residual = form.linear_necessity(constant, linear)
        if residual is None:
            return str(depth)
        origin, kernel = residual
        if len(kernel) == form.n:
            # A stalled relaxation is inconclusive, including at dimension zero.
            return '?'
        form, constant, linear = form.substitute(constant, linear, origin, kernel, depth == 0)
        depth += 1


def scan(folder, first, stop, reverse):
    data = json.loads((folder / 'linear.json').read_text(encoding='utf-8'))
    n, mixed, cases = read_moments(folder / 'quadrics.bin')
    mixed, cases, rank = compress(mixed, cases)
    assert len(echelon(mixed)) == 320 and rank == 356
    generators = data['gen']
    if reverse:
        generators = generators[::-1]
        cases = [[c[0]] + c[:0:-1] for c in cases]
        mixed = [mixed[(n - 1 - i) * (n - 2 - i) // 2 + n - 1 - j]
                 for j in range(n) for i in range(j)]
    part = MixedTerms(n, mixed)
    destination = folder / ('reversed' if reverse else 'planes')
    destination.mkdir(exist_ok=True)
    planes = binary_planes(data['columns'])
    for pid in range(first, min(stop, len(planes))):
        h = planes[pid]
        ids = [data['columns'].index(x) for x in h[1:]]
        def pinned(v):
            return sum(v[i] << (6 * j) for j, i in enumerate(ids))
        projection = [pinned(g) for g in generators]
        part.cache.clear()
        outcomes = []
        for case, quadrics in zip(data['cases'], cases):
            if any(INV[s] in h for s in case['slopes']):
                outcomes.append('x')
                continue
            restriction = affine(pinned(case['base']), projection)
            if restriction is None:
                outcomes.append('p')
            else:
                offset, basis = restriction
                assert len(basis) == 38
                outcomes.append(stage(part, quadrics, offset, basis))
        result = dict(plane=h, outcomes=''.join(outcomes))
        (destination / f'{pid}.json').write_text(json.dumps(result), encoding='utf-8')
        if pid % 100 == 0:
            print(f'Plane {pid + 1} of {len(planes)}', flush=True)


def collect(folder, output):
    data = json.loads((folder / 'linear.json').read_text(encoding='utf-8'))
    slopes = [c['slopes'] for c in data['cases']]
    result, counts = [], Counter()
    for i, h in enumerate(binary_planes(data['columns'])):
        row = json.loads((folder / 'planes' / f'{i}.json').read_text(encoding='utf-8'))
        assert row['plane'] == list(h) and len(row['outcomes']) == len(slopes)
        counts.update(row['outcomes'])
        result.append(row)
    record = dict(fieldPolynomial=193, dimensions=data['dimensions'], momentBits=2360,
                  mixedRank=320, totalRank=356,
                  momentSHA256=hashlib.sha256((folder / 'quadrics.bin').read_bytes()).hexdigest(),
                  slopes=slopes, planes=result, counts=dict(sorted(counts.items())))
    output.write_text(json.dumps(record, separators=(',', ':')) + '\n', encoding='utf-8')
    print(f'{sum(counts.values())} normalized cases:', dict(counts))
    return record


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    commands = cli.add_subparsers(dest='command', required=True)
    p = commands.add_parser('prepare')
    p.add_argument('folder', type=Path)
    s = commands.add_parser('scan')
    s.add_argument('folder', type=Path)
    s.add_argument('--first', type=int, default=0)
    s.add_argument('--stop', type=int, default=651)
    s.add_argument('--reverse', action='store_true', help='reverse the 56 input generators')
    c = commands.add_parser('collect')
    c.add_argument('folder', type=Path)
    c.add_argument('output', type=Path)
    args = cli.parse_args()
    if args.command == 'prepare':
        prepare(args.folder)
    elif args.command == 'scan':
        scan(args.folder, args.first, args.stop, args.reverse)
    else:
        collect(args.folder, args.output)
