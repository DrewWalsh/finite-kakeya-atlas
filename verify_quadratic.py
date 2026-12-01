"""Cross-check the quadratic census with evaluations at individual field elements."""
import json
from collections import Counter
from functools import reduce
from itertools import combinations
from operator import xor
from pathlib import Path
from random import Random

import quadratic_arcs as search


def powers(q, polynomial):
    def multiply(a, b):
        expanded = 0
        while b:
            if b & 1:
                expanded ^= a
            b >>= 1
            a <<= 1
        while expanded >= q:
            expanded ^= polynomial << (expanded.bit_length() - q.bit_length())
        return expanded

    mul = [[multiply(a, b) for b in range(q)] for a in range(q)]
    p = [[1] for _ in range(q)]
    for a in range(q):
        for _ in range(q - 1):
            p[a].append(mul[a][p[a][-1]])
    return mul, p


def positive(q, polynomial, terms):
    mul, p = powers(q, polynomial)
    f = [reduce(xor, (mul[p[x][d]][p[2][c]] for d, c in terms), 0) for x in range(q)]
    assert set(Counter(f).values()) == {4}
    at_infinity = 1  # Every vertical line already contains one affine point.
    hist = Counter({2: q})
    for m in range(q):
        counts = Counter(y ^ mul[m][x] for x, y in enumerate(f))
        complete = len(counts) == q
        at_infinity += complete
        for b in range(q):
            hist[counts[b] + complete] += 1
    assert at_infinity == 4
    hist[at_infinity] += 1
    assert set(hist) == {0, 2, 4} and sum(hist.values()) == q * q + q + 1
    for j in range(1, q - 1):
        for i in range(q - 1 - j):
            if i & j == 0:
                assert not reduce(xor, (mul[p[x][i]][p[y][j]] for x, y in enumerate(f)), 0)
    return dict(sorted(hist.items()))


def coefficient_pattern(mask, edge_degrees):
    """At unit coefficients the quartic constraints test support exactly."""
    active = [d for k, d in enumerate(edge_degrees) if mask >> k & 1]
    for power in (2, 4, 8):
        forbidden = 0
        for a in active:
            for b in active:
                e = (a + power * b - 1) % 127 + 1
                if e.bit_count() == 4 and e & (1 + power) == 1 + power:
                    forbidden ^= 1 << e
        if forbidden:
            return False
    return True


def direct_census():
    path = Path(__file__).with_name('results') / 'quadratic-128.json'
    saved = json.loads(path.read_text())
    exponents = saved['quadraticExponents']
    patterns = {r['mask']: r for r in saved['patterns']}
    assert [m for m in range(1 << 15) if coefficient_pattern(m, exponents)] == list(patterns)
    mul, p = powers(128, saved['fieldPolynomial'])
    rng = Random(1047)
    checks = 0
    for mask, row in patterns.items():
        free, terms = search.coefficient_parameters(mask)
        assert list(free) == row['free']
        families = [((0, s), weight) for s in (1, 2, 3) for weight in (3, 4)]
        families.extend((bits, 6) for bits, _ in search.triple_masks())
        expansions = [(sum(1 << k for k in bits), w, search.raw_coefficients(terms, bits, w))
                      for bits, w in families]
        saved_values = [tuple(r['logs']) for r in row['candidates']]
        trials = set(saved_values + [tuple(rng.randrange(127) for _ in free) for _ in range(3)])
        for logs in trials:
            coeffs = [0 if t is None else p[2][sum(a * b for a, b in zip(t, logs)) % 127]
                      for t in terms]
            q = [reduce(xor, (mul[p[x][d]][c] for d, c in zip(exponents, coeffs)), 0)
                 for x in range(128)]
            for j, w, expanded in expansions:
                v = [p[y][j] for y in q]
                for e in range(1, 128):
                    if e.bit_count() != w or (e & j) != j:
                        continue
                    moment = reduce(xor, (mul[p[x][127 - e]][y] for x, y in enumerate(v)), 0)
                    if w == 4:
                        assert moment == 0
                    symbolic = reduce(xor, (p[2][sum(a * b for a, b in zip(t, logs)) % 127]
                                             for t in expanded.get(e, ())), 0)
                    assert symbolic == moment, (mask, logs, j, e)
                    checks += 1
            if logs in saved_values:
                candidate = next(c for c in row['candidates'] if tuple(c['logs']) == logs)
                assert coeffs == candidate['coefficients']
                kernels = [sum(q[x ^ t] ^ q[x] ^ q[t] == 0 for x in range(128))
                           for t in range(1, 128)]
                assert candidate['radical'] == 1 + kernels.count(128)
                assert candidate['derivativeKernelSizes'] == sorted(set(kernels))
    return checks


if __name__ == '__main__':
    # Vandendriessche, Result 21 (the class of group order 24) and Result 31.
    f32 = [(24,0),(20,0),(18,18),(12,2),(10,18),(8,11),(6,23),(4,2),(2,18),(1,6)]
    f64 = [(i,0) for i in (48,34,20,16,6,4,1)]
    print('Order 32', positive(32, 37, f32))
    print('Order 64', positive(64, 67, f64))
    print('Independent field sums', direct_census())
