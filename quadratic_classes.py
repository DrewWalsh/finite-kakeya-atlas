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


@lru_cache(maxsize=256)
def direction_maps(source, target):
    """Map the fixed triple infinity, zero, a to each ordered target triple."""
    a = next(z for z in source if z not in (0, Q))
    target_set = set(target)
    maps = []
    for h in range(7):
        t = power(a, 1 << h)
        vectors = [(0, 1) if d == Q else (1, power(d, 1 << h)) for d in source]
        for u, v, w in permutations(target, 3):
            k = divide(determinant(v, w), MUL[t][determinant(u, w)])
            x0, y0 = (0, 1) if v == Q else (1, v)
            x1, y1 = (0, k) if u == Q else (k, MUL[k][u])
            action = []
            for sx, sy in vectors:
                x, y = MUL[sx][x0] ^ MUL[sy][x1], MUL[sx][y0] ^ MUL[sy][y1]
                d = divide(y, x) if x else Q
                if d not in target_set:
                    break
                action.append((d, INV[x or y]))
            else:
                maps.append((h, tuple(action)))
    return maps


def shifts(source, target):
    first = source[0]
    return {first ^ b for b in target if all(x ^ first ^ b in target for x in source)}


def equivalences(source, target, count=False):
    """Count all maps fixing the nucleus, or stop at the first equivalence."""
    keys = tuple(sorted(source))
    targets = {d: set(v) for d, v in target.items()}
    differences = {d: {x ^ y for x, y in combinations(v, 2)} for d, v in target.items()}
    total = 0
    for h, action in direction_maps(keys, tuple(sorted(target))):
        rows = {dest: tuple(MUL[scale][power(z, 1 << h)] for z in source[d])
                for d, (dest, scale) in zip(keys, action)}
        diff = rows[0][0] ^ rows[0][1]
        for c in (divide(v, diff) for v in differences[0]):
            legal = {}
            for d, row in rows.items():
                if MUL[c][row[0] ^ row[1]] not in differences[d]:
                    break
                legal[d] = shifts([MUL[c][z] for z in row], targets[d])
                if not legal[d]:
                    break
            else:
                other = sorted((d for d in legal if d not in (0, Q)), key=lambda d: len(legal[d]))
                for ell in legal[0]:
                    for m in legal[Q]:
                        if all(ell ^ MUL[m][d] in legal[d] for d in other):
                            if not count:
                                return 1
                            total += 1
    return total


def elation_orders(rows):
    stabilizers = {d: shifts(v, set(v)) for d, v in rows.items()}
    return [sum(all(MUL[c][determinant(a, d)] in addition for d, addition in stabilizers.items())
                for c in range(Q)) for a in range(Q + 1)]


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
