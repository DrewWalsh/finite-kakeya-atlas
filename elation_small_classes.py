"""Reconstruct all five nontrivial type-four elation KM-arcs and verify their coordinates."""
from itertools import combinations
from pathlib import Path
import argparse
import json

from elation_moments import Elation, binary_field, plane_representatives
from quadratic_classes import elation_orders, equivalences


MODULI = {8: 13, 16: 19, 32: 37, 64: 97}
RESULT = Path(__file__).resolve().parent / 'results' / 'elation-small-classes.json'


def line_check(rows, field):
    q = field.q
    assert len(rows) == q // 4 + 1 and all(len(set(points)) == 4 for points in rows.values())
    assert sum(len(points) for points in rows.values()) == q + 4
    for m in range(q):
        counts = [int(m in rows[q])] * q
        for a, heights in rows.items():
            if a != q:
                for z in heights:
                    counts[z ^ field.mul[m][a]] += 1
        assert set(counts) <= {0, 2}


def enumerate_order(q):
    field = binary_field(q)
    groups, ratios = [], []
    for t in plane_representatives(field):
        model = Elation(q, t)
        system = model.linear()
        hits = 0
        for mask in system.solutions():
            offsets = model.decode(mask)
            if not model.check(offsets):
                continue
            rows = {a: tuple(sorted(b ^ u for u in model.H)) for a, b in zip(model.A, offsets)}
            rows[q] = tuple(sorted(model.C))
            line_check(rows, field)
            hits += 1
            group = next((g for g in groups if equivalences(rows, g['rows'], field=field)), None)
            if group is None:
                axis_orders = elation_orders(rows, field=field)
                assert max(axis_orders) == 4
                group = dict(q=q, ratio=t, rows=rows, stabilizer=equivalences(rows, rows, True, field=field),
                             elationAxes=axis_orders.count(4), forms=0)
                groups.append(group)
            group['forms'] += 1
        ratios.append(dict(t=t, hits=hits, free=system.n - len(system.rows), consistent=not system.inconsistent))
    for first, second in combinations(groups, 2):
        assert not equivalences(first['rows'], second['rows'], field=field)
    return dict(q=q, ratios=ratios, classes=groups, fieldPolynomial=MODULI[q])


def reader(catalogue):
    result = []
    for item in catalogue:
        q = item['q']
        for case in item['classes']:
            rows = {int(a): heights for a, heights in case['rows'].items()}
            infinity = list(rows.pop(q))
            assert 0 in infinity
            graph = [-1] * q
            for a, heights in rows.items():
                for y in heights:
                    assert graph[y] == -1
                    graph[y] = a
            assert -1 not in graph
            long_lines = q // 4 + 1
            bisecants = (q + 4) * q // 2
            result.append(dict(order=q, type=4, index=len(result) + 1, modulus=item['fieldPolynomial'],
                               stabilizer=case['stabilizer'], elation=4, axes=case['elationAxes'],
                               xByY=graph, infinitySlopes=infinity,
                               intersections={'0': q*q + q + 1 - long_lines - bisecants,
                                              '2': bisecants, '4': long_lines}))
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true', help='regenerate the coordinate catalogue')
    parser.add_argument('--reader', type=Path, help='write the five coordinate sets for the interactive atlas')
    args = parser.parse_args()
    result = [enumerate_order(q) for q in MODULI]
    encoded = json.dumps(result, separators=(',', ':')) + '\n'
    if args.write:
        RESULT.write_text(encoded, encoding='utf-8', newline='\n')
    else:
        assert json.loads(encoded) == json.loads(RESULT.read_text(encoding='utf-8'))
    if args.reader:
        args.reader.write_text(json.dumps(reader(result), separators=(',', ':')) + '\n', encoding='utf-8')
    for item in result:
        print(item['q'], 'stabilizer orders', [c['stabilizer'] for c in item['classes']])
