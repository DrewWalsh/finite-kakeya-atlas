"""Direct finite-plane and Boolean-system controls for the off-center calculation."""
import argparse
import json
from collections import Counter
from itertools import combinations, product
from pathlib import Path
from random import Random

from arc_pencils import xor_sum
from maximal_hosts import coordinates
from offcenter_elations import MixedTerms, binary_planes, read_moments
from offcenter_moments import PointMoments
from verify_quadratic import powers


def plane_control():
    """Construct a real 20-point arc, change its axes, then check every moment."""
    q = 16
    mul, p = powers(q, 19)
    inv = [p[x][q - 2] for x in range(q)]
    for basis in product(range(q), repeat=4):
        f = [coordinates(x, basis) for x in range(q)]
        if len(set(f)) != 4:
            continue
        slopes = Counter(mul[f[x]][inv[x]] for x in range(1, q))
        if slopes[0] == 3 and max(n for a, n in slopes.items() if a) == 1:
            break
    else:
        raise AssertionError('No control found')
    delta = next(x for x in range(q) if f[x])
    y = [mul[z][inv[f[delta]]] for z in f]
    u = [x ^ mul[delta][v] for x, v in enumerate(y)]
    trace_zero = {x for x in range(q) if xor_sum(p[x][1 << j] for j in range(4)) == 0}
    k = next(k for k in range(1, q) if {mul[k][a] for a in u} == trace_zero)
    finite = {(mul[k][a], b) for a, b in zip(u, y)}
    assert len(finite) == q and {(x, z ^ 1) for x, z in finite} == finite
    vertical = Counter(x for x, _ in finite)
    assert set(vertical) == trace_zero and set(vertical.values()) == {2}
    rows = {x: sorted(z for a, z in finite if a == x) for x in sorted(vertical)}
    representatives = {x: next(z for z in zs if not z & 1) for x, zs in rows.items()}
    intercepts = [Counter(z ^ mul[m][x] for x, z in finite) for m in range(q)]
    infinity = [m for m, freq in enumerate(intercepts) if len(freq) == q]
    assert len(infinity) == 4 and 0 not in infinity
    hist = Counter([4] + [vertical[x] for x in range(q)])
    hist.update(intercepts[m][b] + int(m in infinity) for m in range(q) for b in range(q))
    assert set(hist) == {0, 2, 4} and sum(hist.values()) == q * q + q + 1
    assert xor_sum(infinity) == 1 and xor_sum(inv[c] for c in infinity) == 0
    h = {x for x, z in finite if z == 0}
    assert len(h) == 4 and 0 in h and xor_sum(h) == 0
    assert all(inv[c] not in h for c in infinity)
    for i in range(q):
        for j in range(1, q - i):
            if i & j:
                continue
            total = xor_sum(mul[p[x][i]][p[z][j]] for x, z in finite)
            assert total == (xor_sum(p[c][j] for c in infinity) if i + j == q - 1 else 0)
    # Compute individual lines through each marked point independently of the packed sums.
    for x, z in finite:
        actual = Counter(mul[v ^ z][inv[a ^ x]] for a, v in finite if a != x)
        assert [actual[m] for m in range(q)] == [0 if m in infinity else 3 if m == 0 else 1
                                                 for m in range(q)]
        for exponent in range(1, q - 1):
            total = xor_sum(p[m][exponent] for m in actual.elements())
            assert total == xor_sum(p[c][exponent] for c in infinity)
    return dict(order=q, basis=basis, infinity=infinity, columns=sorted(vertical),
                labels=[representatives[x] >> 1 for x in sorted(vertical)], horizontal=sorted(h),
                lineHistogram=dict(sorted(hist.items())))


def substitution_controls():
    """Exhaustively compare direct evaluation to substitution on small random systems."""
    rng = Random(61283)
    total = 0
    for trial in range(90):
        n = 4 + trial % 5
        mixed = [rng.getrandbits(12) for j in range(n) for _ in range(j)]
        linear = [rng.getrandbits(12) for _ in range(n)]
        form = MixedTerms(n, mixed)
        def value(x):
            k = 0
            z = coordinates(x, linear)
            for j in range(n):
                for i in range(j):
                    if x >> j & x >> i & 1:
                        z ^= mixed[k]
                    k += 1
            return z
        planted = rng.randrange(1 << n)
        constant = value(planted)
        basis = [rng.randrange(1 << n) for _ in range(4)]
        new, target, first = form.substitute(constant, linear, planted, basis)
        red = form.linear_necessity(constant, linear)
        assert red is not None
        offset, kernel = red
        possible = {offset ^ coordinates(x, kernel) for x in range(1 << len(kernel))}
        assert all(x in possible for x in range(1 << n) if value(x) == constant)
        for word in range(1 << len(basis)):
            assert value(planted ^ coordinates(word, basis)) ^ constant == (
                new.value(word) ^ target ^ coordinates(word, first))
            total += 1
    return total


def check_record(record, folder=None):
    data = json.loads(record.read_text(encoding='utf-8'))
    mul, p = powers(128, 193)
    trace_zero = [x for x in range(128) if xor_sum(p[x][1 << i] for i in range(7)) == 0]
    shapes = set()
    for c in combinations(range(1, 128), 4):
        if xor_sum(c) == 1 and xor_sum(p[x][126] for x in c) == 0:
            shapes.add(c)
    orbits = {tuple(sorted(p[x][1 << i] for x in c)) for c in data['slopes'] for i in range(7)}
    assert len(data['slopes']) == 93 and shapes == orbits and len(orbits) == 651
    planes = binary_planes(trace_zero)
    assert [list(h) for h in planes] == [r['plane'] for r in data['planes']]
    counts = Counter()
    for h, row in zip(planes, data['planes']):
        results = row['outcomes']
        assert len(results) == 93
        for symbol, c in zip(results, data['slopes']):
            assert (symbol == 'x') == any(p[s][126] in h for s in c)
        counts.update(results)
    assert dict(counts) == data['counts'] == {'x':5450, '2':42998, '3':11557, '4':538}
    if folder is not None:
        import hashlib
        assert hashlib.sha256((folder / 'quadrics.bin').read_bytes()).hexdigest() == data['momentSHA256']
        inputs = json.loads((folder / 'linear.json').read_text(encoding='utf-8'))
        n, mixed, cases = read_moments(folder / 'quadrics.bin')
        full = PointMoments(inputs['columns'], mul, p)
        rng = Random(17393)
        form = MixedTerms(n, mixed)
        for case, polys in zip(inputs['cases'], cases):
            word = rng.getrandbits(n)
            values = [x ^ coordinates(word, [g[i] for g in inputs['gen']]) for i, x in enumerate(case['base'])]
            actual = full.evaluate(values) ^ full.target(case['slopes'])
            assert actual == form.value(word) ^ coordinates(word, polys[1:]) ^ polys[0]
        reversed_dir = folder / 'reversed'
        if reversed_dir.exists():
            for i, row in enumerate(data['planes']):
                assert json.loads((reversed_dir / f'{i}.json').read_text()) == row
    return dict(counts)


if __name__ == '__main__':
    cli = argparse.ArgumentParser()
    cli.add_argument('--record', type=Path, default=Path(__file__).with_name('results') / 'offcenter-128.json')
    cli.add_argument('--folder', type=Path, help='also check saved moments and any reversed-basis run')
    cli.add_argument('--native-input', type=Path, help='write input for the separate C# moment builder')
    args = cli.parse_args()
    print('Order-16 control', plane_control())
    print('Exact substitution comparisons', substitution_controls())
    print('Order-128 census', check_record(args.record, args.folder))
    if args.native_input:
        if not args.folder:
            cli.error('--native-input requires --folder')
        data = json.loads((args.folder / 'linear.json').read_text())
        mul, p = powers(128, 193)
        data.update(multiply=mul, inverse=[p[x][126] for x in range(128)])
        args.native_input.write_text(json.dumps(data, separators=(',', ':')), encoding='utf-8')
