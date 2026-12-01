"""Enumerate quadratic parts compatible with low-order moments of a KM(128,4) arc.

All scalar exponents are taken modulo 127. A Laurent monomial is the tuple
of its exponents in the free nonzero parameters. A polynomial is its set
of monomials with odd multiplicity. No external packages are needed.
"""
import argparse
import json
from itertools import combinations, product
from pathlib import Path

from constructions import Field


H = 7
ORDER = 127
EDGES = tuple(combinations(range(1, H), 2))
DEGREES = tuple((1 << a) + (1 << b) for a, b in EDGES)
FIELD = Field(128)
EXP = [1]
for _ in range(ORDER - 1):
    EXP.append(FIELD.mul[2][EXP[-1]])
LOG = {v: i for i, v in enumerate(EXP)}
assert len(LOG) == ORDER


def edge(a, b):
    return EDGES.index(tuple(sorted((a % H, b % H))))


def minors():
    for s in (1, 2, 3):
        for k, l in combinations([i for i in range(1, H) if i != s], 2):
            yield (edge(s, k), edge(-s, l - s)), (edge(s, l), edge(-s, k - s)), 1 << s


MINORS = tuple(minors())


def coefficient_parameters(mask):
    """Return a basis for logarithms of normalized coefficients, or None."""
    active = [j for j in range(len(EDGES)) if mask >> j & 1]
    rows = []
    for (a, b), (c, d), power in MINORS:
        left = bool(mask >> a & mask >> b & 1)
        right = bool(mask >> c & mask >> d & 1)
        if left != right:
            return None
        if left:
            row = [0] * len(EDGES)
            for j, value in ((a, 1), (b, power), (c, -1), (d, -power)):
                row[j] += value
            rows.append(row)
    for j in active[:2]:
        row = [0] * len(EDGES)
        row[j] = 1
        rows.append(row)

    pivots = []
    for j in active:
        r = len(pivots)
        top = next((i for i in range(r, len(rows)) if rows[i][j] % ORDER), None)
        if top is None:
            continue
        rows[r], rows[top] = rows[top], rows[r]
        inv = pow(rows[r][j], -1, ORDER)
        rows[r] = [(v * inv) % ORDER for v in rows[r]]
        for i, old in enumerate(rows):
            if i != r and old[j] % ORDER:
                rows[i] = [(x - old[j] * y) % ORDER for x, y in zip(old, rows[r])]
        pivots.append(j)

    free = [j for j in active if j not in pivots]
    terms = [None] * len(EDGES)
    for k, j in enumerate(pivots):
        terms[j] = tuple(-rows[k][i] % ORDER for i in free)
    for j in free:
        terms[j] = tuple(int(i == j) for i in free)
    return free, terms


def multiply(a, b):
    return tuple((x + y) % ORDER for x, y in zip(a, b))


def conjugate(term, s):
    return tuple((v << s) % ORDER for v in term)


def raw_coefficients(terms, bits, weight):
    """Expand the indicated Frobenius powers of Q after reducing x^128=x."""
    factors = []
    for s in bits:
        factors.append([((degree << s) % ORDER, conjugate(term, s))
                        for degree, term in zip(DEGREES, terms) if term is not None])
    coefficients = {}
    for selection in product(*factors):
        degree = (sum(d for d, _ in selection) - 1) % ORDER + 1
        if degree.bit_count() != weight:
            continue
        monomial = selection[0][1]
        for _, term in selection[1:]:
            monomial = multiply(monomial, term)
        coefficients.setdefault(degree, set()).symmetric_difference_update((monomial,))
    return coefficients


def triple_masks():
    for bits in combinations(range(H), 3):
        j = sum(1 << b for b in bits)
        if j == min((j << i) % ORDER for i in range(H)):
            yield bits, j


def restrictions(terms):
    equations = set()

    def save(poly):
        if poly:
            base = min(poly)
            equations.add(tuple(sorted(tuple((v - w) % ORDER for v, w in zip(m, base))
                                       for m in poly)))

    for s in (1, 2, 3):
        j = 1 + (1 << s)
        raw = raw_coefficients(terms, (0, s), 3)
        indices = [k for k in range(1, H) if k != s]
        row = [terms[edge(s, k)] for k in indices]
        if all(t is None for t in row):
            other = [terms[edge(-s, k - s)] for k in indices]
            row = [conjugate(t, s) if t is not None else None for t in other]
        values = [raw.get(j | (1 << k), set()) for k in indices]
        pivot = next((i for i, t in enumerate(row) if t is not None), None)
        for i, value in enumerate(values):
            if pivot is None:
                save(value)
            else:
                lhs = {multiply(t, row[pivot]) for t in value}
                rhs = {multiply(t, row[i]) for t in values[pivot]} if row[i] is not None else set()
                save(lhs ^ rhs)
    for bits, j in triple_masks():
        for e, poly in raw_coefficients(terms, bits, 6).items():
            if e & j == j:
                save(poly)
    return sorted(equations, key=lambda p: (len(p), p))


def evaluate(poly, logs):
    value = 0
    for term in poly:
        value ^= EXP[sum(a * v for a, v in zip(term, logs)) % ORDER]
    return value


def solutions(equations, dimension):
    """Use equations with a variable in just one term to determine that variable."""
    if any(len(eq) == 1 for eq in equations):
        return
    known = set(range(dimension))
    rules = []
    while True:
        rule = None
        for eq in equations:
            for j in sorted(known):
                active = [term for term in eq if term[j]]
                if len(active) == 1 and all(i in known or v == 0 for t in eq for i, v in enumerate(t)):
                    rule = (j, eq, active[0])
                    break
            if rule:
                break
        if rule is None:
            break
        rules.append(rule)
        known.remove(rule[0])

    independent = sorted(known)
    for choice in product(range(ORDER), repeat=len(independent)):
        logs = [0] * dimension
        for j, v in zip(independent, choice):
            logs[j] = v
        for j, eq, target in reversed(rules):
            value = evaluate((t for t in eq if t != target), logs)
            if value == 0:
                break
            shift = sum(a * v for a, v in zip(target, logs))
            logs[j] = ((LOG[value] - shift) * pow(target[j], -1, ORDER)) % ORDER
        else:
            first = next((v for v in logs if v), 0)
            if first != min((first << s) % ORDER for s in range(H)):
                continue
            if all(evaluate(eq, logs) == 0 for eq in equations):
                yield logs


def values_of_q(coefficients):
    table = []
    for x in range(128):
        powers = [x]
        for _ in range(H - 1):
            powers.append(FIELD.mul[powers[-1]][powers[-1]])
        value = 0
        for (a, b), c in zip(EDGES, coefficients):
            value ^= FIELD.mul[c][FIELD.mul[powers[a]][powers[b]]]
        table.append(value)
    return table


def polar_counts(table):
    return [sum(table[x ^ t] ^ table[x] == table[t] for x in range(128))
            for t in range(1, 128)]


def census():
    patterns = []
    for mask in range(1 << len(EDGES)):
        result = coefficient_parameters(mask)
        if result is None:
            continue
        free, terms = result
        eq = restrictions(terms)
        records = []
        for logs in solutions(eq, len(free)):
            coeffs = [0 if t is None else evaluate([t], logs) for t in terms]
            sizes = polar_counts(values_of_q(coeffs))
            records.append(dict(logs=logs, coefficients=coeffs, radical=1 + sizes.count(128),
                                derivativeKernelSizes=sorted(set(sizes))))
        patterns.append(dict(mask=mask, free=free, equationLengths=list(map(len, eq)), candidates=records))
    return dict(fieldPolynomial=193, quadraticExponents=DEGREES, patterns=patterns)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    data = census()
    args.output.write_text(json.dumps(data, indent=1) + '\n', encoding='utf-8')
    print(len(data['patterns']), 'feasible supports,',
          sum(len(p['candidates']) for p in data['patterns']), 'normalized quadratic parts')
