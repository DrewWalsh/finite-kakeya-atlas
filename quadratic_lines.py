"""Prepare exact secant-slope tests for the remaining quadratic parts."""
import argparse
import json
from itertools import combinations
from pathlib import Path

from elation_moments import Equations
from quadratic_arcs import EDGES, EXP, FIELD, H, LOG, values_of_q


def power(x, e):
    if not e:
        return 1
    return EXP[LOG[x] * e % 127] if x else 0


def constraints():
    pairs = []
    for weight in (2, 3, 4):
        for bits in combinations(range(H), weight):
            j = sum(1 << b for b in bits)
            if j != min((j << s) % 127 for s in range(H)):
                continue
            for i in range(127 - j):
                if not i & j and 2 * weight - 2 < (127 - i).bit_count() <= 2 * weight:
                    pairs.append((i, j))
    return pairs


def moments(f, pairs):
    results = []
    powers = {j: [power(y, j) for y in f] for j in {j for _, j in pairs}}
    for i, j in pairs:
        total = 0
        for x, v in enumerate(powers[j]):
            total ^= FIELD.mul[power(x, i)][v]
        results.append(total)
    return results


def additive(word):
    result = [0] * 128
    for j in range(1, H):
        coefficient = (word >> ((j - 1) * H)) & 127
        if coefficient:
            for x in range(1, 128):
                result[x] ^= FIELD.mul[coefficient][power(x, 1 << j)]
    return result


def direction_slopes(values):
    return [0] + [FIELD.mul[values[t]][FIELD.inv[t]] for t in range(1, 128)]


def additive_constraints(q_values, coefficients):
    pairs = constraints()
    base = moments(q_values, pairs)
    rows = [[0] * H for _ in pairs]
    for col in range((H - 1) * H):
        f = [a ^ b for a, b in zip(q_values, additive(1 << col))]
        for k, v in enumerate(moments(f, pairs)):
            delta = v ^ base[k]
            for bit in range(H):
                if delta >> bit & 1:
                    rows[k][bit] |= 1 << col

    equations = Equations((H - 1) * H)
    for k, (i, j) in enumerate(pairs):
        for bit, row in enumerate(rows[k]):
            equations.add(row, (base[k] >> bit) & 1, (i, j, bit))

    # Input translation adds the linear part of Q(x+t)+Q(t)+Q(x).
    pivots = {}
    for s in range(H):
        t = 1 << s
        delta = [0] * H
        for (u, v), c in zip(EDGES, coefficients):
            delta[u] ^= FIELD.mul[c][power(t, 1 << v)]
            delta[v] ^= FIELD.mul[c][power(t, 1 << u)]
        word = sum(delta[u] << ((u - 1) * H) for u in range(1, H))
        while word:
            j = word.bit_length() - 1
            if j not in pivots:
                pivots[j] = word
                break
            word ^= pivots[j]
    for j in pivots:
        equations.add(1 << j, 0, ('input translation', j))
    return equations


def lift(equations, v, inhomogeneous):
    for j in sorted(equations.rows):
        row, bit = equations.rows[j]
        if ((v & row).bit_count() & 1) ^ (bit and inhomogeneous):
            v ^= 1 << j
    return v


def prepare(source):
    data = json.loads(source.read_text(encoding='utf-8-sig'))
    cases = []
    for row in data['patterns']:
        if row['mask'] == 0:
            continue
        for candidate in row['candidates']:
            q = values_of_q(candidate['coefficients'])
            equations = additive_constraints(q, candidate['coefficients'])
            if equations.inconsistent:
                continue
            initial = additive(lift(equations, 0, True))
            base = direction_slopes([a ^ b for a, b in zip(q, initial)])
            generators = [direction_slopes(additive(lift(equations, 1 << j, False)))
                          for j in range(equations.n) if j not in equations.rows]
            offsets = []
            for x in range(128):
                offset = direction_slopes([q[x] ^ q[t] ^ q[x ^ t] for t in range(128)])
                if offset not in offsets:
                    offsets.append(offset)
            cases.append(dict(mask=row['mask'], logs=candidate['logs'], base=base,
                              gen=generators, offsets=offsets))
    return cases


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('census', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    cases = prepare(args.census)
    args.output.write_text(json.dumps(cases, separators=(',', ':')) + '\n', encoding='utf-8')
    print('Secant tests for', sum(1 << len(c['gen']) for c in cases), 'normalized affine parts')
