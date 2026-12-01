"""Classify the surviving point sets under projective semilinear equivalence."""
import argparse
import json
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, permutations
from pathlib import Path

from quadratic_arcs import FIELD
from quadratic_lines import power


Q = 128
MUL = FIELD.mul
INV = FIELD.inv


def read(path):
    return json.loads(path.read_text(encoding='utf-8-sig'))


def graphs(cases, answers):
    assert len(cases) == len(answers)
    for result, case in zip(answers, cases):
        assert (result['mask'], result['logs']) == (case['mask'], case['logs'])
        for hit in result['records']:
            slopes = case['base'].copy()
            for j, gen in enumerate(case['gen']):
                if hit['word'] >> j & 1:
                    slopes = [a ^ b for a, b in zip(slopes, gen)]
            counts = Counter(slopes[1:])
            t = hit['type']
            horizontal = min(m for m, count in counts.items() if count == t - 1)
            f = [MUL[x][m ^ horizontal] for x, m in enumerate(slopes)]
            yield t, f, dict(mask=result['mask'], logs=result['logs'], word=hit['word'])


def graph_rows(f, t):
    """Coordinates (1,f(x),x) and (0,1,w) on the t-secants through (0,0,1)."""
    determined = {MUL[f[x]][INV[x]] for x in range(1, Q)}
    missing = set(range(Q)) - determined
    assert 0 not in missing and len(missing) == t - 1
    rows = defaultdict(list)
    for x, y in enumerate(f):
        rows[y].append(x)
    rows[Q] = [0] + [INV[z] for z in missing]
    assert all(len(v) == t for v in rows.values())
    return {d: tuple(sorted(v)) for d, v in rows.items()}


def determinant(a, b):
    if a == Q:
        return int(b != Q)
    return 1 if b == Q else a ^ b


def divide(a, b):
    return MUL[a][INV[b]]


@lru_cache(maxsize=None)
def cross_ratio_class(t):
    v, z = INV[t], INV[t ^ 1]
    return min(power(u, 1 << i) for u in (t, t ^ 1, v, v ^ 1, z, z ^ 1) for i in range(7))


def direction_key(directions):
    counts = Counter()
    for a, b, c, d in combinations(sorted(directions), 4):
        ratio = divide(MUL[determinant(a, c)][determinant(b, d)],
                       MUL[determinant(a, d)][determinant(b, c)])
        counts[cross_ratio_class(ratio)] += 1
    return tuple(sorted(counts.items()))


@lru_cache(maxsize=16)
def conjugates(field):
    values = [tuple(range(field.q))]
    for _ in range(1, field.q.bit_length() - 1):
        values.append(tuple(field.mul[x][x] for x in values[-1]))
    return values


@lru_cache(maxsize=256)
def direction_maps(source, target, field=FIELD):
    """Map infinity, zero and one other source direction to an ordered target triple."""
    q, mul, inv = field.q, field.mul, field.inv
    a = next(z for z in source if z not in (0, q))
    target_set = set(target)
    maps = []

    def bracket(u, v):
        return int(u != v) if q in (u, v) else u ^ v

    for h, conjugate in enumerate(conjugates(field)):
        t = conjugate[a]
        vectors = [(0, 1) if d == q else (1, conjugate[d]) for d in source]
        for u, v, w in permutations(target, 3):
            k = mul[bracket(v, w)][inv[mul[t][bracket(u, w)]]]
            x0, y0 = (0, 1) if v == q else (1, v)
            x1, y1 = (0, k) if u == q else (k, mul[k][u])
            action = []
            for sx, sy in vectors:
                x, y = mul[sx][x0] ^ mul[sy][x1], mul[sx][y0] ^ mul[sy][y1]
                d = mul[y][inv[x]] if x else q
                if d not in target_set:
                    break
                action.append((d, inv[x or y]))
            else:
                maps.append((h, tuple(action)))
    return maps

def shifts(source, target):
    first = source[0]
    return {first ^ b for b in target if all(x ^ first ^ b in target for x in source)}


def equivalences(source, target, count=False, *, field=FIELD, linear=False):
    """Count maps fixing the nucleus, or stop at the first equivalence."""
    q, mul, inv = field.q, field.mul, field.inv
    keys = tuple(sorted(source))
    targets = {d: set(v) for d, v in target.items()}
    differences = {d: {x ^ y for x, y in combinations(v, 2)} for d, v in target.items()}
    total = 0
    for h, action in direction_maps(keys, tuple(sorted(target)), field):
        if linear and h:
            continue
        conjugate = conjugates(field)[h]
        rows = {dest: tuple(mul[scale][conjugate[z]] for z in source[d])
                for d, (dest, scale) in zip(keys, action)}
        diff = rows[0][0] ^ rows[0][1]
        for c in (mul[v][inv[diff]] for v in differences[0]):
            legal = {}
            for d, row in rows.items():
                if mul[c][row[0] ^ row[1]] not in differences[d]:
                    break
                legal[d] = shifts([mul[c][z] for z in row], targets[d])
                if not legal[d]:
                    break
            else:
                other = sorted((d for d in legal if d not in (0, q)), key=lambda d: len(legal[d]))
                for ell in legal[0]:
                    for m in legal[q]:
                        if all(ell ^ mul[m][d] in legal[d] for d in other):
                            if not count:
                                return 1
                            total += 1
    return total


def elation_orders(rows, *, field=FIELD):
    stabilizers = {d: shifts(v, set(v)) for d, v in rows.items()}
    def bracket(a, d):
        return int(a != d) if field.q in (a, d) else a ^ d
    return [sum(all(field.mul[c][bracket(a, d)] in addition for d, addition in stabilizers.items())
                for c in range(field.q)) for a in range(field.q + 1)]

def polynomial(f):
    answer = []
    for degree in range(1, Q):
        c = 0
        for x, y in enumerate(f):
            c ^= MUL[power(x, 127 - degree)][y]
        if c:
            answer.append([degree, c])
    assert all(e.bit_count() <= 2 for e, c in answer)
    return answer


def classify(cases, answers, linear):
    bins = defaultdict(list)
    classes = []
    hyperoval_forms = []
    for t, f, tag in graphs(cases, answers):
        if t == 2:
            hyperoval_forms.append(dict(polynomial=polynomial(f), form=tag))
            continue
        rows = graph_rows(f, t)
        key = (t, direction_key(rows))
        match = next((group for group in bins[key] if equivalences(rows, group['rows'])), None)
        if match is None:
            orders = elation_orders(rows)
            match = dict(type=t, rows=rows, values=f, polynomial=polynomial(f),
                         stabilizer=equivalences(rows, rows, True),
                         largestElationGroup=max(orders), axesAtMaximum=orders.count(max(orders)),
                         forms=[], additiveForms=0)
            bins[key].append(match)
            classes.append(match)
        match['forms'].append(tag)

    # Identify the type-32 linear forms with their quadratic representatives.
    for row in linear:
        t = row['type']
        if t not in (4, 8, 16, 32):
            continue
        for form in row['forms']:
            source = graph_rows(form['values'], t)
            matches = [g for g in bins[t, direction_key(source)] if equivalences(source, g['rows'])]
            assert len(matches) == 1
            matches[0]['additiveForms'] += 1
    classes.sort(key=lambda g: (g['type'], g['polynomial']))
    ids = Counter()
    for g in classes:
        ids[g['type']] += 1
        g['index'] = ids[g['type']]
    return dict(order=Q, fieldPolynomial=193, hyperovalForms=hyperoval_forms, classes=classes)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('cases', 'answers', 'linear', 'output'):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    catalog = classify(read(args.cases), read(args.answers), read(args.linear))
    args.output.write_text(json.dumps(catalog, separators=(',', ':')) + '\n', encoding='utf-8')
    print('Projective semilinear classes', dict(Counter(g['type'] for g in catalog['classes'])))
