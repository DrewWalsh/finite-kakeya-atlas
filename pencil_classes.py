"""Enumerate semilinear five-point sets on a binary projective line.

Each orbit gives one KM-arc of type q/4. Use polynomial-basis integers for
finite slopes and q for infinity. All displayed stabilizers include Frobenius.
"""
import argparse
from collections import Counter
from itertools import combinations, permutations
import json
from pathlib import Path

from five_secants import BinaryField


def quotient(field, a, b):
    if not b:
        raise ZeroDivisionError
    return field.exp[(field.log[a] - field.log[b]) % (field.q - 1)] if a else 0


def normalize(field, directions):
    """Images of the last two directions after choosing an ordered triple."""
    orbit = set()
    for pole, zero, one in permutations(directions, 3):
        det = field.bracket
        scale = quotient(field, det(one, pole), det(one, zero))
        a, b = (field.mul(scale, quotient(field, det(d, zero), det(d, pole)))
                for d in directions if d not in (pole, zero, one))
        for _ in range(field.q.bit_length() - 1):
            orbit.add((min(a, b), max(a, b)))
            a, b = field.mul(a, a), field.mul(b, b)
    return orbit


def census(field):
    q = field.q
    h = q.bit_length() - 1
    seen = bytearray(q*q)
    for a, b in combinations(range(2, q), 2):
        if seen[a*q+b]:
            continue
        directions = (q, 0, 1, a, b)
        pairs = normalize(field, directions)
        for x, y in pairs:
            assert not seen[x*q+y]
            seen[x*q+y] = 1
        order, remainder = divmod(60*h, len(pairs))
        assert not remainder
        subline = all(field.mul(field.mul(x, x), field.mul(x, x)) == x for x in (a, b))
        # With head at infinity the last four form a binary plane iff they sum to zero.
        translation = any(x ^ y == 1 for x, y in pairs)
        kernel = q*q // (16 if subline else 32)
        yield dict(directions=directions, normalizedPairs=len(pairs), sublineOfOrderFour=subline,
                   translation=translation, directionStabilizer=order, pointStabilizer=kernel*order)
    assert sum(seen) == (q-2)*(q-3)//2


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('modulus', type=int, nargs='+')
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    result = {}
    for modulus in args.modulus:
        field = BinaryField(modulus)
        records = list(census(field))
        result[field.q] = dict(modulus=modulus, classes=records)
        print(field.q, len(records), 'classes,', sum(g['translation'] for g in records),
              'translation, full stabilizers', dict(sorted(Counter(g['pointStabilizer'] for g in records).items())),
              flush=True)
    if args.output:
        args.output.write_text(json.dumps(result, separators=(',', ':')) + '\n', encoding='utf-8')
