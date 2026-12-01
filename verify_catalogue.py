"""Read every witness as a sparse polynomial and count the lines from its coordinates."""
from collections import Counter
from functools import reduce
import json
from operator import xor
from pathlib import Path
from verify_quadratic import powers


def check(path):
    data = json.loads(path.read_text())
    q = data['order']
    mul, powers_of = powers(q, data['fieldPolynomial'])
    summary = Counter()
    witnesses = []
    for g in data['classes']:
        t = g['type']
        f = [reduce(xor, (mul[c][powers_of[x][e]] for e, c in g['polynomial']), 0) for x in range(q)]
        assert f == g['values']
        rows = {int(d): set(v) for d, v in g['rows'].items()}
        assert len(rows) == q // t + 1 and all(len(v) == t for v in rows.values())
        assert all({y for y, x in enumerate(f) if x == d} == v for d, v in rows.items() if d != q)
        at_infinity = rows[q]
        counts = Counter(len(rows.get(b, ())) for b in range(q))
        counts[t] += 1
        for m in range(q):
            bins = Counter(y ^ mul[m][x] for y, x in enumerate(f))
            counts.update(bins[b] + int(m in at_infinity) for b in range(q))
        long_lines = 1 + q // t
        bisecants = (q + t) * q // 2
        assert counts == {0: q*q + q + 1 - bisecants - long_lines, 2: bisecants, t: long_lines}
        periods = {d: {a for a in range(q) if all(a ^ z in v for z in v)} for d, v in rows.items()}
        assert all(len(v) == t for v in periods.values())
        orders = []
        for axis in range(q + 1):
            form = {d: (int(d != axis) if q in (d, axis) else d ^ axis) for d in rows}
            orders.append(sum(all(mul[c][form[d]] in periods[d] for d in rows) for c in range(q)))
        assert (max(orders), orders.count(max(orders))) == (g['largestElationGroup'], g['axesAtMaximum'])
        summary[t] += 1
        witnesses.append(dict(order=q, modulus=data['fieldPolynomial'], index=g['index'], type=t,
                              xByY=f, infinitySlopes=sorted(at_infinity), intersections=dict(counts),
                              stabilizer=g['stabilizer'], elation=max(orders)))
    assert summary == {8: 2, 16: 25, 32: 21}
    return witnesses


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--export', type=Path, help='write the line explorer coordinate file')
    args = parser.parse_args()
    examples = check(Path(__file__).with_name('results') / 'quadratic-classes-128.json')
    if args.export:
        args.export.write_text(json.dumps(examples, separators=(',', ':')) + '\n', encoding='utf-8')
    print('Counted all 16,513 projective lines on each of 48 witnesses and all 129 elation axes.')
