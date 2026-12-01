"""Build the necessary moment equations for a type-four arc with an off-center elation."""
import json
from itertools import combinations

from arc_pencils import xor_sum
from nine_secants import TRACE
from quadratic_classes import INV, MUL, Q, power

COLUMNS = tuple(x for x in range(Q) if not TRACE[x])
COLUMN_ID = {x: i for i, x in enumerate(COLUMNS)}
LABEL_BASIS = tuple(1 << i for i in range(1, 7))
LOCAL_POWERS = (7, 11, 13, 19, 21)


def infinity_shapes():
    """Four nonzero slopes have sum one and reciprocal sum zero."""
    shapes = set()
    for a, b, c in combinations(range(1, Q), 3):
        d = 1 ^ a ^ b ^ c
        if d > c and INV[a] ^ INV[b] ^ INV[c] ^ INV[d] == 0:
            shapes.add((a, b, c, d))
    assert len(shapes) == 651
    representatives = []
    while shapes:
        slopes = min(shapes)
        representatives.append(slopes)
        shapes.difference_update(tuple(sorted(power(c, 1 << i) for c in slopes))
                                 for i in range(7))
    return representatives


class SimultaneousSystem:
    """The coefficient matrix is shared by all choices of infinity slopes."""
    def __init__(self, cases):
        self.pivots = {}
        self.possible = (1 << cases) - 1
        self.all_cases = self.possible

    def add(self, row, right=0):
        while row:
            pivot = row.bit_length() - 1
            if pivot not in self.pivots:
                self.pivots[pivot] = row, right
                return
            basis_row, basis_right = self.pivots[pivot]
            row ^= basis_row
            right ^= basis_right
        self.possible &= ~right

    def field_equation(self, rows, constant, target):
        for bit, row in enumerate(rows):
            right = target[bit]
            if constant >> bit & 1:
                right ^= self.all_cases
            self.add(row, right)

    def lift(self, fixed, case_bit):
        for pivot, (row, right) in sorted(self.pivots.items()):
            if ((fixed & row).bit_count() & 1) ^ bool(right & case_bit):
                fixed |= 1 << pivot
        return fixed


def add_column(rows, index, coefficients):
    for bit, coefficient in enumerate(coefficients):
        while coefficient:
            unit = coefficient & -coefficient
            rows[unit.bit_length() - 1] ^= 1 << (6 * index + bit)
            coefficient ^= unit


def linear_data():
    shapes = infinity_shapes()
    system = SimultaneousSystem(len(shapes))
    stages = []
    zeros = [0] * 7
    for local in (False, True):
        for exponent in (3, 5, 9):
            other_power = exponent - 1
            cap = 127 - exponent
            differences = [t ^ power(t, other_power) for t in LABEL_BASIS]
            targets = [xor_sum(power(c, exponent) for c in shape) for shape in shapes]
            packed = [sum(((v >> bit) & 1) << i for i, v in enumerate(targets))
                      for bit in range(7)]
            if local:
                for ix, x in enumerate(COLUMNS):
                    rows, constant = [0] * 7, 0
                    for delta in COLUMNS[1:]:
                        coefficient = power(INV[delta], exponent)
                        constant ^= coefficient
                        values = [MUL[coefficient][v] for v in differences]
                        add_column(rows, ix, values)
                        add_column(rows, COLUMN_ID[x ^ delta], values)
                    system.field_equation(rows, constant, packed)
            else:
                for i in range(cap + 1):
                    if i & exponent:
                        continue
                    rows, constant = [0] * 7, 0
                    for ix, x in enumerate(COLUMNS):
                        coefficient = power(x, i)
                        constant ^= coefficient
                        add_column(rows, ix, [MUL[coefficient][v] for v in differences])
                    system.field_equation(rows, constant, packed if i == cap else zeros)
            stages.append(384 - len(system.pivots))

    # Each horizontal four-set has coordinate sum zero. Sum over all labels
    # with a fixed bit set. The parity coordinate adds no rank here.
    for bit in range(6):
        for coord in range(7):
            system.add(sum(1 << (6 * i + bit) for i, x in enumerate(COLUMNS) if x >> coord & 1))
    stages.append(384 - len(system.pivots))
    for bit in range(6):
        system.add(1 << bit)
    stages.append(384 - len(system.pivots))

    def labels(word):
        return [(word >> (6 * i)) & 63 for i in range(len(COLUMNS))]

    basis = [labels(system.lift(1 << j, 0)) for j in range(384) if j not in system.pivots]
    cases = [dict(slopes=shape, base=labels(system.lift(0, 1 << i)))
             for i, shape in enumerate(shapes) if system.possible >> i & 1]
    assert len(cases) == 93 and stages == [161, 77, 63, 63, 63, 63, 62, 56]
    return dict(columns=COLUMNS, gen=basis, cases=cases, dimensions=stages)


class PointMoments:
    """Compute local power sums by listing the two slopes from each other column."""
    def __init__(self, columns, multiplication, powers):
        self.columns = columns
        self.bit_pairs = list(combinations(range(6), 2))
        self.width = 5 * 64 * 7 + len(self.bit_pairs) * 8
        self.table = {}
        for delta in columns[1:]:
            inv = powers[delta][126]
            for v in range(64):
                p = powers[multiplication[2 * v][inv]]
                q = powers[multiplication[2 * v + 1][inv]]
                self.table[delta, v] = sum((p[e] ^ q[e]) << (448 * s)
                                           for s, e in enumerate(LOCAL_POWERS))
        self.powers = powers
        self.pair_tables = [[tuple(self.table[x ^ y, v] for v in range(64))
                             for y in columns[:i]] for i, x in enumerate(columns)]
        self.flags = [[j for j, (a, b) in enumerate(self.bit_pairs) if v >> a & v >> b & 1]
                      for v in range(64)]

    def evaluate(self, values):
        local = [0] * 64
        horizontal = [0] * len(self.bit_pairs)
        for i, v in enumerate(values):
            for j, table in enumerate(self.pair_tables[i]):
                contribution = table[v ^ values[j]]
                local[i] ^= contribution
                local[j] ^= contribution
            for k in self.flags[v]:
                horizontal[k] ^= 128 | self.columns[i]
        return (sum(word << (7 * i) for i, word in enumerate(local)) |
                sum(word << (2240 + 8 * i) for i, word in enumerate(horizontal)))

    def target(self, slopes):
        repeat = sum(1 << (7 * j) for j in range(64))
        return sum((repeat * xor_sum(self.powers[c][e] for c in slopes)) << (448 * s)
                   for s, e in enumerate(LOCAL_POWERS))


def prepare(folder):
    import struct
    from verify_quadratic import powers
    folder.mkdir(parents=True, exist_ok=True)
    data = linear_data()
    path = folder / 'linear.json'
    path.write_text(json.dumps(data, separators=(',', ':')), encoding='utf-8')
    arithmetic, exp = powers(128, 193)
    moments = PointMoments(data['columns'], arithmetic, exp)
    generators = data['gen']
    single = [moments.evaluate(g) for g in generators]
    zero = moments.evaluate([0] * 64)
    size = (moments.width + 7) // 8

    def added(a, b):
        return [x ^ y for x, y in zip(a, b)]

    with (folder / 'quadrics.bin').open('wb') as out:
        out.write(struct.pack('<3i', moments.width, len(generators), len(data['cases'])))
        for j, g in enumerate(generators):
            for i, h in enumerate(generators[:j]):
                z = zero ^ single[i] ^ single[j] ^ moments.evaluate(added(g, h))
                out.write(z.to_bytes(size, 'little'))
        for case in data['cases']:
            base = case['base']
            value = moments.evaluate(base)
            out.write((value ^ moments.target(case['slopes'])).to_bytes(size, 'little'))
            for g in generators:
                out.write((value ^ moments.evaluate(added(base, g))).to_bytes(size, 'little'))
    print(f'{len(data["cases"])} infinity representatives, {len(generators)} parameters, '
          f'{moments.width} binary equations', flush=True)
