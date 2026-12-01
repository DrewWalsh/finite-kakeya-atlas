"""Construct the KM-arc on five prescribed directions in a prime extension.

Field elements are coefficient bit masks, infinity is encoded as the order.
The chosen modulus must be primitive with respect to its polynomial variable.
"""
import argparse
import json
from itertools import combinations
from pathlib import Path


class BinaryField:
    def __init__(self, modulus):
        self.q = q = 1 << (modulus.bit_length() - 1)
        self.exp = []
        v = 1
        for _ in range(q - 1):
            self.exp.append(v)
            v <<= 1
            if v & q:
                v ^= modulus
        if v != 1 or len(set(self.exp)) != q - 1:
            raise ValueError('The polynomial variable must be primitive')
        self.log = {v: i for i, v in enumerate(self.exp)}
        self.trace = []
        for x in range(q):
            total = 0
            y = x
            for _ in range(q.bit_length() - 1):
                total ^= y
                y = self.mul(y, y)
            assert total in (0, 1)
            self.trace.append(total)

    def mul(self, a, b):
        return self.exp[(self.log[a] + self.log[b]) % (self.q - 1)] if a and b else 0

    def bracket(self, a, b):
        if a == self.q or b == self.q:
            return int(a != b)
        return a ^ b


def pairing(a, b, c, d):
    return tuple(sorted((tuple(sorted((a, b))), tuple(sorted((c, d))))))


def local_pairs(i):
    a, b, c, d = [j for j in range(5) if j != i]
    return (pairing(a, b, c, d), pairing(a, c, b, d), pairing(a, d, b, c))


def placement_equations():
    rows = []
    for triple in combinations(range(5), 3):
        l, m = [v for v in range(5) if v not in triple]
        row = 0
        for i in triple:
            j, k = [v for v in triple if v != i]
            slot = local_pairs(i).index(pairing(j, k, l, m))
            row |= (slot + 1) << (2 * i)
        rows.append(row)
    return rows


def construct(field, directions, choice=0x01d):
    if len(directions) != 5 or len(set(directions)) != 5 or not all(0 <= d <= field.q for d in directions):
        raise ValueError('Five different projective directions are required')
    if any((row & choice).bit_count() % 2 != 1 for row in placement_equations()):
        raise ValueError('The coset bits fail a triple equation')
    rows = {}
    for i, d in enumerate(directions):
        normals = []
        for (a, b), (c, e) in local_pairs(i)[:2]:
            normals.append(field.mul(field.bracket(directions[a], directions[b]),
                                     field.bracket(directions[c], directions[e])))
        trace_bits = [(choice >> (2 * i + j)) & 1 for j in (0, 1)]
        rows[d] = [z for z in range(field.q)
                   if all(field.trace[field.mul(u, z)] == bit for u, bit in zip(normals, trace_bits))]
        assert len(rows[d]) == field.q // 4
    return rows


def verify_lines(field, rows):
    q = field.q
    sets = {d: set(z) for d, z in rows.items()}
    counts = {0: q + 1 - len(sets), 2: 0, q // 4: len(sets)}
    for slope in range(q):
        bases = [(field.mul(slope, d), values) for d, values in sets.items() if d != q]
        at_infinity = int(slope in sets.get(q, ()))
        for intercept in range(q):
            hits = at_infinity + sum((s ^ intercept) in values for s, values in bases)
            assert hits in (0, 2)
            counts[hits] += 1
    return counts


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('modulus', type=int)
    parser.add_argument('directions', type=int, nargs=5)
    parser.add_argument('--output', type=Path)
    parser.add_argument('--all-lines', action='store_true')
    args = parser.parse_args()
    f = BinaryField(args.modulus)
    rows = construct(f, args.directions)
    print(f.q + f.q // 4, 'points on directions', args.directions)
    if args.all_lines:
        print('Intersection histogram', verify_lines(f, rows))
    if args.output:
        args.output.write_text(json.dumps(rows, separators=(',', ':')) + '\n', encoding='utf-8')
