"""Reproduce the polynomial weights for the five-generator elation obstruction."""
import json
from functools import lru_cache
from pathlib import Path

from verify_elation_classification import polynomial_product


multiply = lru_cache(maxsize=100_000)(polynomial_product)


def quotient_remainder(a, b):
    if not b:
        raise ZeroDivisionError
    quotient = 0
    while a.bit_length() >= b.bit_length():
        shift = a.bit_length() - b.bit_length()
        a ^= b << shift
        quotient |= 1 << shift
    return quotient, a


def quotient(a, b):
    q, r = quotient_remainder(a, b)
    assert r == 0
    return q


def gcd(a, b):
    while b:
        a, b = b, quotient_remainder(a, b)[1]
    return a


# A polynomial over Z/4 is stored as a pair of bit masks, one per coefficient bit.
def add4(p, q):
    a, b = p
    c, d = q
    return a ^ c, b ^ d ^ (a & c)


def negate4(p):
    return p[0], p[0] ^ p[1]


def multiply4(p, q):
    a, b = p
    c, d = q
    out = (0, multiply(a, d))
    while c:
        bit = c & -c
        shift = bit.bit_length() - 1
        out = add4(out, (a << shift, b << shift))
        c ^= bit
    return out


def formal_coefficients(size):
    # Sparse elementary symmetric functions of the reciprocals of A without zero.
    elementary = {}
    j = 1
    while (index := (1 << j) - 1) < 2 * (size - 1):
        elementary[index] = ((1 << (2 * index + 1)) - 1, 0)
        j += 1
    series = [1]
    powers = [(0, 0)]
    for k in range(1, 2 * size - 1):
        if k < size:
            value = 0
            for i, (a, _) in elementary.items():
                if i <= k:
                    value ^= multiply(a, series[k - i])
            series.append(value)
        # Newton's identities over Z/4. Every nonzero elementary index is odd.
        value4 = (0, 0)
        for i, coefficient in elementary.items():
            if i < k:
                value4 = add4(value4, multiply4(coefficient, powers[k - i]))
            elif i == k:
                value4 = add4(value4, multiply4(coefficient, (k & 1, (k >> 1) & 1)))
        powers.append(value4)
    right = [0]
    for e in range(1, size):
        # Twice the second elementary function is p_e squared minus p_(2e).
        difference = add4(multiply4(powers[e], powers[e]), negate4(powers[2 * e]))
        assert difference[0] == 0
        right.append(difference[1] ^ multiply(powers[e][0], powers[e][0]))
    return series, right


def rows(m, series, right):
    size = 1 << m
    for e in range(1, size):
        linear = [series[e - (1 << j)] if (1 << j) <= e else 0 for j in range(m)]
        for output in range(1, size):
            row = {}
            part = output
            while part:
                if part <= e:
                    for j, value in enumerate(linear):
                        coefficient = multiply(value, series[e - part])
                        if coefficient:
                            row[(output ^ part) * m + j] = coefficient
                part = (part - 1) & output
            yield (e, output), row, right[e] if output == size - 1 else 0


def eliminate(current, pivot, position):
    a, b = current[position], pivot[position]
    common = gcd(a, b)
    first, second = quotient(b, common), quotient(a, common)
    merged = {k: multiply(first, x) for k, x in current.items()}
    for k, x in pivot.items():
        value = merged.get(k, 0) ^ multiply(second, x)
        if value:
            merged[k] = value
        else:
            merged.pop(k, None)
    content = 0
    for x in merged.values():
        content = gcd(content, x)
        if content == 1:
            break
    if content > 1:
        return {k: quotient(x, content) for k, x in merged.items()}
    return merged


def build():
    m = 5
    series, right = formal_coefficients(1 << m)
    equations = list(rows(m, series, right))
    pivots = {}
    for index, (_, current, rhs) in enumerate(equations):
        row = dict(current)
        if rhs:
            row[-1] = rhs
        row[-2 - index] = 1  # carry the combination of original equations through elimination
        while max(row, default=-1) >= 0:
            position = max(row)
            if position not in pivots:
                pivots[position] = row
                break
            row = eliminate(row, pivots[position], position)
        else:
            if not row.get(-1):
                continue
            weights = []
            for key in sorted(row, reverse=True):
                if key < -1:
                    e, output = equations[-2 - key][0]
                    weights.append([e, output, hex(row[key])])
            return dict(generators=m, right=hex(row[-1]), weights=weights)
    raise AssertionError('No polynomial certificate found')


if __name__ == '__main__':
    path = Path(__file__).resolve().parent / 'results/elation-classification-certificate.json'
    result = build()
    assert result == json.loads(path.read_text(encoding='utf-8'))
    print(f'Reconstructed all {len(result["weights"])} polynomial weights.')
