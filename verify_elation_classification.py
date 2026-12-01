"""Verify the all-order obstruction for full elation KM-arcs of type four.

The symbolic certificate is checked by exact polynomial identity testing at 510
distinct field elements. The two exceptional field orders are checked directly
in the original coordinates. Uses only the Python standard library.
"""
from itertools import combinations_with_replacement, permutations
from pathlib import Path
import json


ROOT = Path(__file__).resolve().parent


class BinaryField:
    """Polynomial-basis field with x as a verified primitive element."""

    def __init__(self, degree, modulus):
        self.degree = degree
        self.q = 1 << degree
        self.order = self.q - 1
        self.log = [-1] * self.q
        exp = []
        z = 1
        for exponent in range(self.order):
            assert self.log[z] == -1 and z
            self.log[z] = exponent
            exp.append(z)
            z <<= 1
            if z & self.q:
                z ^= modulus
        assert z == 1
        self.exp = exp + exp
        self.trace = []
        for a in range(self.q):
            total = 0
            for i in range(degree):
                total ^= self.power(a, 1 << i)
            assert total in (0, 1)
            self.trace.append(total)

    def mul(self, a, b):
        return self.exp[self.log[a] + self.log[b]] if a and b else 0

    def power(self, a, exponent):
        if exponent == 0:
            return 1
        return self.exp[(self.log[a] * exponent) % self.order] if a else 0

    def evaluate(self, polynomial, a):
        value = 0
        for index in reversed(range(polynomial.bit_length())):
            value = self.mul(value, a) ^ ((polynomial >> index) & 1)
        return value

    def annihilator(self, ratio):
        return [x for x in range(self.q) if self.trace[x] == self.trace[self.mul(x, ratio)] == 0]


def polynomial_product(a, b):
    value = 0
    while b:
        if b & 1:
            value ^= a
        a <<= 1
        b >>= 1
    return value


def check_factorization(polynomial):
    # Each block is the product of ALL monic irreducibles of the specified degree.
    # Check the factorization X^(2^j) + X for every j that occurs.
    blocks = {1: 0x6, 2: 0x7, 3: 0x7f, 4: 0x1249, 5: 0x7fffffff}
    for j in blocks:
        product = 1
        for d, factor in blocks.items():
            if j % d == 0:
                product = polynomial_product(product, factor)
        assert product == (1 << (1 << j)) ^ 2
    product = 1
    for j, multiplicity in enumerate((34, 34, 12, 3, 2), 1):
        for _ in range(multiplicity):
            product = polynomial_product(product, blocks[j])
    assert polynomial == product and polynomial.bit_length() == 305


def direct_series(field, ratio, largest):
    """Reciprocal-root power sums and elementary symmetric functions from the actual set."""
    roots = [field.power(a, -1) for a in field.annihilator(ratio) if a]
    assert len(roots) == field.q // 4 - 1
    elementary = [1] + [0] * largest
    sums = [0] * (largest + 1)
    pairs = [0] * (largest + 1)
    for root in roots:
        v = 1
        for e in range(1, largest + 1):
            v = field.mul(v, root)
            pairs[e] ^= field.mul(sums[e], v)
            sums[e] ^= v
        for i in range(largest, 0, -1):
            elementary[i] ^= field.mul(elementary[i - 1], root)
    series = [1]
    for i in range(1, largest + 1):
        z = 0
        for j in range(1, i + 1):
            z ^= field.mul(elementary[j], series[i - j])
        series.append(z)
    right = [a ^ field.mul(b, b) for a, b in zip(pairs, sums)]
    return series, right


def check_polynomial_identity():
    certificate = json.loads((ROOT / 'results/elation-classification-certificate.json').read_text())
    weights = [(e, output, int(p, 16)) for e, output, p in certificate['weights']]
    polynomial = int(certificate['right'], 16)
    check_factorization(polynomial)
    assert len(weights) == len({(e, output) for e, output, _ in weights}) == 94
    m = certificate['generators']
    assert m == 5
    size = 1 << m
    largest = max(e for e, _, _ in weights)
    # b[j] has degree at most 2j. Each right coefficient has degree at most 4e.
    bound = max([polynomial.bit_length() - 1] +
                [p.bit_length() - 1 + 4 * e for e, _, p in weights])
    field = BinaryField(9, 529)
    assert field.q - 2 > bound
    for v in range(2, field.q):
        series, right = direct_series(field, field.mul(v, v), largest)
        lhs = [[0] * m for _ in range(size)]
        rhs = 0
        for e, output, polynomial_weight in weights:
            weight = field.evaluate(polynomial_weight, v)
            if output == size - 1:
                rhs ^= field.mul(weight, right[e])
            for part in range(1, e + 1):
                if (part & output) != part:
                    continue
                scale = field.mul(weight, series[e - part])
                for i in range(m):
                    if 1 << i <= e:
                        lhs[output ^ part][i] ^= field.mul(scale, series[e - (1 << i)])
        assert all(not any(row) for row in lhs)
        assert rhs == field.evaluate(polynomial, v)
    return len(weights), bound, field.q - 2


def subfield_orbit(field, degree, ratio):
    """Check that the chosen ratio represents every possible plane with this ratio degree."""
    def actual_degree(x):
        return next(d for d in range(1, field.degree + 1) if field.power(x, 1 << d) == x)
    wanted = {x for x in range(2, field.q) if actual_degree(x) == degree}
    orbit = set()
    for a, b in permutations((1, ratio, 1 ^ ratio), 2):
        r = field.mul(a, field.power(b, -1))
        orbit.update(field.power(r, 1 << i) for i in range(field.degree))
    assert orbit == wanted
    return len(orbit)


def check_exception(h, modulus, ratio):
    """Use the untransformed flat-hyperplane equations, with an independent binary elimination."""
    field = BinaryField(h, modulus)
    ratio_count = subfield_orbit(field, h // 2, ratio)
    points = set(field.annihilator(ratio))
    ordered = [0]
    span = {0}
    for a in sorted(points):
        if a not in span:
            new = [x ^ a for x in ordered]
            ordered.extend(new)
            span.update(new)
    assert set(ordered) == points and len(points) == field.q // 4
    n = h - 2
    size = len(points)
    products = [[] for _ in range(field.q)]
    for i, j in combinations_with_replacement(range(1, size), 2):
        products[field.mul(ordered[i], ordered[j])].append((i, j))
    halves = [sum(((1 << n) - 1) << (n * i) for i in range(size) if not i & (1 << k))
              for k in range(n)]
    pivots = {}
    for k, pairs in enumerate(products):
        row = 0
        for s, t in pairs:
            row ^= (t << (n * s)) ^ t
            if s != t:
                row ^= (s << (n * t)) ^ s
        # Translate the equation by every column a, swapping the indicated blocks of bits.
        translates = [row]
        for j, mask in enumerate(halves):
            shift = n << j
            translates += [((u & mask) << shift) | ((u >> shift) & mask) for u in translates]
        for u in translates:
            rhs = len(pairs) & 1
            while u:
                bit = u.bit_length() - 1
                if bit not in pivots:
                    pivots[bit] = (u, rhs)
                    break
                v, b = pivots[bit]
                u ^= v
                rhs ^= b
            else:
                if rhs:
                    return ratio_count, k, len(pivots)
    raise AssertionError('No contradiction at the exceptional order')


if __name__ == '__main__':
    terms, bound, samples = check_polynomial_identity()
    print(f'{terms} weights, polynomial degree bound {bound}, {samples} exact evaluations')
    for parameters, expected in [((8, 285, 10), (12, 67, 362)), ((10, 1033, 14), (30, 224, 2010))]:
        info = check_exception(*parameters)
        assert info == expected
        print(f'Order {1 << parameters[0]}: {info[0]} ratios, contradiction at k={info[1]}, rank {info[2]}')
