"""Exact elimination for the five-ray classification, using only Python's standard library.

Run 'python five_elimination.py' to reproduce all 68 incidence types, the exceptional
prime divisors and all surviving systems. Variables A, B, ... here are minor ratios
after the first minor has been scaled to one. The first elimination variable is z.
"""
from fractions import Fraction
from five_patterns import loss, pattern_id, patterns, system


def divides(a, b):
    return all(i <= j for i, j in zip(a, b))


class PolynomialRing:
    """Sparse lexicographic polynomials over Q or F_p, with tracked scalar inversions."""
    def __init__(self, variables, prime, pivots):
        self.zero = (0,) * variables
        self.one = {self.zero: 1}
        self.prime = prime
        self.pivots = pivots

    def normalize(self, value):
        return value % self.prime if self.prime else value

    def inverse(self, value):
        if self.prime:
            return pow(value, -1, self.prime)
        value = Fraction(value)
        self.pivots.add(abs(value.numerator))
        return 1 / value

    def add_term(self, target, exponents, value):
        total = self.normalize(target.get(exponents, 0) + value)
        if total:
            target[exponents] = total
        else:
            target.pop(exponents, None)

    def add_multiple(self, target, source, shift, scalar):
        for monomial, coefficient in source.items():
            term = tuple(i + j for i, j in zip(shift, monomial))
            self.add_term(target, term, scalar * coefficient)

    def product(self, a, b):
        result = {}
        for shift, coefficient in a.items():
            self.add_multiple(result, b, shift, coefficient)
        return result

    def remainder(self, f, divisors):
        work, remainder = dict(f), {}
        leading = [(max(g), g) for g in divisors]
        while work:
            term = max(work)
            for head, g in leading:
                if divides(head, term):
                    shift = tuple(i - j for i, j in zip(term, head))
                    self.add_multiple(work, g, shift, -work[term])
                    break
            else:
                remainder[term] = work.pop(term)
        return remainder

    def groebner(self, generators):
        basis, pending = [], []

        def insert(f):
            r = self.remainder(f, basis)
            if not r:
                return
            scale = self.inverse(r[max(r)])
            g = {t: self.normalize(c * scale) for t, c in r.items()}
            j = len(basis)
            pending.extend((i, j) for i in range(j))
            basis.append(g)

        for f in generators:
            insert(f)
            if basis and basis[-1] == self.one:
                return [self.one]
        while pending:
            i, j = pending.pop()
            f, g = basis[i], basis[j]
            a, b = max(f), max(g)
            if not any(x and y for x, y in zip(a, b)):
                continue  # Relatively prime leading monomials.
            common = tuple(max(x, y) for x, y in zip(a, b))
            s = {}
            self.add_multiple(s, f, tuple(x-y for x,y in zip(common,a)), 1)
            self.add_multiple(s, g, tuple(x-y for x,y in zip(common,b)), -1)
            insert(s)
            if basis[-1] == self.one:
                return [self.one]

        minimal = [g for i, g in enumerate(basis) if not any(
            j != i and divides(max(h),max(g)) and (max(h) != max(g) or j < i)
            for j, h in enumerate(basis))]
        return sorted((self.remainder(g, minimal[:i]+minimal[i+1:])
                       for i, g in enumerate(minimal)), key=max, reverse=True)


def solve(colors, prime, pivots):
    reduced = system(colors, prime == 2)
    if reduced is None:
        return None
    count, labels, distinct, pfaffians = reduced
    # Every minor is nonzero. Normalize its first connected component to one.
    ring = PolynomialRing(count-1, prime, pivots)
    powers = [ring.zero] + [tuple(int(i == j) for j in range(count-1)) for i in range(count-1)]
    polynomials = []
    for terms in pfaffians:
        f = {}
        for (u, v), coeff in terms.items():
            ring.add_term(f, tuple(a+b for a,b in zip(powers[u],powers[v])), coeff)
        polynomials.append(f)
    basis = ring.groebner(polynomials)
    if basis == [ring.one]:
        return None

    forbidden = [{x: 1} for x in powers[1:]]
    for u,v,sign in distinct:
        h = {powers[u]: 1}
        ring.add_term(h, powers[v], -sign)
        forbidden.append(h)
    nonzero = ring.one
    for h in forbidden:
        h = ring.remainder(h, basis)
        nonzero = ring.remainder(ring.product(nonzero, h), basis)
        if not nonzero:
            return None

    # z * nonzero = 1 admits exactly the solutions satisfying every inequality.
    # The full reduced basis retains z, so finite-field solutions can be read directly.
    ext = PolynomialRing(count, prime, pivots)
    lifted = [{(0,)+m: c for m,c in f.items()} for f in basis]
    inverse = {(1,)+m: c for m,c in nonzero.items()}
    ext.add_term(inverse, ext.zero, -1)
    result = ext.groebner(lifted+[inverse])
    return None if result == [ext.one] else result


def prime_factors(numbers):
    primes = set()
    for value in numbers:
        d = 2
        while d * d <= value:
            if value % d == 0:
                primes.add(d)
                while value % d == 0:
                    value //= d
            d += 1
        if value > 1:
            primes.add(value)
    return sorted(primes)


def describe(poly):
    names = 'zABCDEFGHIJKLMNOPQRSTUVWXYZ'
    pieces = []
    for monomial, coefficient in sorted(poly.items(), reverse=True):
        factors = [name if power == 1 else f'{name}^{power}'
                   for name,power in zip(names,monomial) if power]
        pieces.append(str(coefficient) + (('*'+'*'.join(factors)) if factors else ''))
    return ' '.join(pieces)


def classify(rows, prime, pivots):
    answers = []
    for colors in rows:
        result = solve(colors, prime, pivots)
        if result is not None:
            answers.append((loss(colors), pattern_id(colors), result))
    return answers


if __name__ == '__main__':
    rows = patterns()
    assert len(rows) == 68
    pivots = set()
    generic = classify(rows, 0, pivots)
    exceptional = sorted(set([2]+prime_factors(pivots)))
    print('incidence patterns:', len(rows), 'specialize separately at primes:', exceptional)
    for p, results in [(0,generic)] + [(p,classify(rows,p,set())) for p in exceptional]:
        print('characteristic', p or 'zero')
        for d, name, basis in results:
            print(d, name, ' | '.join(describe(f) for f in basis))
