"""Generate systematic binary moment equations for cyclic order-four symmetries."""
import argparse
import json
from itertools import combinations
from pathlib import Path

from arc_pencils import PencilFilter, xor_sum
from maximal_hosts import binary_kernel, coordinates
from offcenter_elations import affine
from quadratic_classes import equivalences, elation_orders
from verify_quadratic import powers

MODULI = {16: 19, 32: 37, 64: 97, 128: 193}


def save(path, obj):
    path.write_text(json.dumps(obj, separators=(',', ':')) + '\n', encoding='utf-8')


def binary_rows(values, h):
    return [sum(1 << i for i, z in enumerate(values) if z >> k & 1) for k in range(h)]


def shape_code(q, mul, pw):
    h = q.bit_length() - 1
    width = h - 1
    reps = range(0, q, 2)
    bits = [2 << j for j in range(width)]
    rows = []
    for gap in range(1, h // 2 + 1):
        exponent = 1 + (1 << gap)
        cap = q - 1 - exponent
        for i in range(cap + 1):
            if i & exponent:
                continue
            delta = [t ^ pw[t][1 << gap] for t in bits]
            coeff = [pw[a][i] ^ pw[a ^ 1][i] for a in reps] + [int(i == cap)]
            rows.extend(binary_rows([mul[x][t] for x in coeff for t in delta], h))
    return binary_kernel(rows, width * (q // 2 + 1))


def normal_orbits(q, mul):
    """Nonzero binary characters of F/<1>, up to the field Frobenius."""
    size = q // 2
    square = [mul[a][a] >> 1 for a in range(0, q, 2)]
    dual = {c: next(k for k in range(1, size) if all(
        ((k & square[i]).bit_count() ^ (c & i).bit_count()) % 2 == 0 for i in range(size)))
            for c in range(1, size)}
    pending = set(dual)
    result = []
    while pending:
        c = min(pending)
        result.append(c)
        while c in pending:
            pending.remove(c)
            c = dual[c]
    return result


def systematic_basis(seeds, outside, width):
    """Split the code into the kernel and individual bits on the exterior half."""
    pivots, kernel = {}, []
    for g in seeds:
        w = sum(((g >> (width * i)) & ((1 << width) - 1)) << (width * k)
                for k, i in enumerate(outside))
        while w:
            j = w.bit_length() - 1
            if j not in pivots:
                pivots[j] = w, g
                break
            v, u = pivots[j]
            w ^= v
            g ^= u
        if not w:
            kernel.append(g)
    assert len(pivots) == width * len(outside)
    units = []
    for j in range(len(pivots)):
        w, g = 1 << j, 0
        while w:
            v, u = pivots[w.bit_length() - 1]
            w ^= v
            g ^= u
        units.append(g)
    return kernel, units


def half_input(q, normal, seeds, mul, pw):
    h, size = q.bit_length() - 1, q // 2
    width = h - 1
    inside = [i for i in range(size) if (i & normal).bit_count() % 2 == 0]
    outside = [i for i in range(size) if (i & normal).bit_count() % 2]
    kernel, units = systematic_basis(seeds, outside, width)
    generators = kernel + units
    bits = [2 << i for i in range(width)]
    bvalues = [mul[a][a] ^ a for a in range(0, q, 2)]

    def form(shape, member, constant):
        v = sum(((g & shape).bit_count() % 2) << j for j, g in enumerate(generators))
        return dict(kernel=v % (1 << len(kernel)),
                    outside=[(v >> (len(kernel) + width * j)) % (1 << width)
                             for j in range(len(outside))],
                    insideH=sum(((member >> i) & 1) << j for j, i in enumerate(inside)),
                    outsideH=sum(((member >> i) & 1) << j for j, i in enumerate(outside)),
                    constant=constant)

    def field_equation(shape, member, constant=0):
        return [form(t, m, (constant >> j) & 1)
                for j, (t, m) in enumerate(zip(binary_rows(shape, h), binary_rows(member, h)))]

    # A nonempty column has beta=t^2+t and sqrt(alpha)=1+sqrt(beta).
    beta = [mul[t][t] ^ t for t in bits]
    roots = [pw[z][q // 2] for z in beta]
    local = []
    for i, b in enumerate(bvalues):
        coeff = [pw[b ^ c][q - 2] if j != i else 1 for j, c in enumerate(bvalues)]
        local.append(field_equation([mul[v][u] for v in coeff for u in roots] + roots, coeff, 1))
    pins = [[form(1 << (width * i + j), 0, 0) for j in range(width)] for i in range(size)]
    # The quotient at a marked infinity slope is tiled by binary two-planes.
    tile = field_equation([mul[t][t] ^ mul[b][t] for b in bvalues for t in beta] + [0] * width,
                          [mul[b][b] for b in bvalues])
    for gap in range(1, h // 2 + 1):
        s = 1 << gap
        if 1 + s >= size - 1:
            continue
        terms = [mul[t][pw[b][s]] ^ mul[b][pw[t][s]] for b in bvalues for t in beta]
        tile.extend(field_equation(terms + [0] * width, [0] * size))
    tile.extend(field_equation(beta * size + [0] * width, [0] * size))
    tile.append(form(0, (1 << size) - 1, 0))
    balance = field_equation([0] * (width * (size + 1)), bvalues)
    return dict(q=q, modulus=MODULI[q], kernelBits=len(kernel), normal=normal, inside=inside,
                outside=outside, bvalues=bvalues, pins=pins, local=local, tile=tile, balance=balance)


def prepare(q, folder):
    folder.mkdir(parents=True, exist_ok=True)
    mul, pw = powers(q, MODULI[q])
    basis = shape_code(q, mul, pw)
    normals = normal_orbits(q, mul)
    for n, c in enumerate(normals):
        save(folder / f'half-{n}.json', half_input(q, c, basis, mul, pw))
    print(f'Order {q}, code dimension {len(basis)}, {len(normals)} inequivalent half-spaces')


def transversal(q, plane):
    vectors = set(plane)
    basis = []
    for v in range(1, q):
        if v not in vectors:
            basis.append(v)
            vectors |= {v ^ w for w in vectors}
    return basis


def placements(p, case):
    """The third moments are affine in coset representatives. Verify every surviving line."""
    q, h, mul = p.q, p.h, p.f.mul
    root = {x ^ mul[x][x]: x for x in range(0, q, 2)}
    def shape(s):
        return (0, 1, root[s], 1 ^ root[s])
    groups = [(root[b], shape(s)) for b, s in zip(case['B'], case['beta'])]
    infinity = shape(case['lambda'])
    bases = [transversal(q, g) for _, g in groups[1:]] + [transversal(q, infinity)]
    n = sum(map(len, bases))

    def positions(word):
        shifts = [0] + [coordinates((word >> (k * (h - 2))) % (q // 4), basis)
                        for k, basis in enumerate(bases)]
        rows = {d: tuple(sorted(z ^ shift ^ (a if d != a else 0) for z in plane))
                for (a, plane), shift in zip(groups, shifts) for d in (a, a ^ 1)}
        return rows, tuple(sorted(c ^ shifts[-1] for c in infinity))

    def syndrome(word):
        rows, c = positions(word)
        out, pos = 0, 0
        for bits in combinations(range(h), 3):
            e = sum(1 << k for k in bits)
            if e != min(e * (1 << i) % (q - 1) for i in range(h)):
                continue
            vals = [(a, p.moment(g, e)) for a, g in rows.items()]
            top = p.moment(c, e)
            cap = q - 1 - e
            for i in range(cap + 1):
                if i & e:
                    continue
                z = xor_sum(mul[p.pw[a][i]][v] for a, v in vals)
                out |= (z ^ (top if i == cap else 0)) << pos
                pos += h
        return out

    base = syndrome(0)
    result = affine(base, [syndrome(1 << i) ^ base for i in range(n)])
    if result is None:
        return -1, []
    offset, kernel = result
    found = []
    for word in range(1 << len(kernel)):
        rows, c = positions(offset ^ coordinates(word, kernel))
        for slope in range(q):
            counts = [0] * q
            for a, marks in rows.items():
                b = mul[a][slope]
                for v in marks:
                    counts[b ^ v] += 1
            if (slope in c and set(counts) != {1}) or (slope not in c and not set(counts) <= {0, 2}):
                break
        else:
            rows[q] = c
            found.append(rows)
    return len(kernel), found


def canonical_shape(p, case):
    q = p.q
    candidates = []
    for t in case['B']:
        for j in range(p.h):
            e = 1 << j
            pairs = tuple(sorted((p.pw[a ^ t][e], p.pw[v][e]) for a, v in zip(case['B'], case['beta'])))
            candidates.append((tuple(a for a, _ in pairs), p.pw[case['lambda']][e], tuple(v for _, v in pairs)))
    b, c, v = min(candidates)
    assert len(b) == q // 8 and b[0] == 0
    return b, c, v


def collect(q, folder, destination):
    from even_witnesses import km_graph
    p = PencilFilter(q)
    normals = normal_orbits(q, p.f.mul)
    rows, shapes = [], set()
    for i, normal in enumerate(normals):
        for k in range((6 if q == 128 else q // 16) + 1):
            rec = json.loads((folder / f'{i}-{k}.json').read_text(encoding='utf-8-sig'))
            assert rec['normal'] == normal and rec['k'] == k and rec['processed'] == rec['totalPrefixes']
            shapes.update(canonical_shape(p, case) for case in rec.pop('hits'))
            for key in ('first', 'stop', 'cut', 'controlSeen'):
                rec.pop(key, None)
            rows.append(rec)
    candidates, classes = [], []
    for b, lam, beta in sorted(shapes):
        case = dict(B=b, **{'lambda': lam}, beta=beta)
        dimension, found = placements(p, case)
        tags = []
        for v in found:
            match = next((j for j, other in enumerate(classes)
                          if equivalences(v, other['rows'], field=p.f)), None)
            if match is None:
                match = len(classes)
                classes.append(dict(rows=v, stabilizer=equivalences(v, v, True, field=p.f),
                                    linearStabilizer=equivalences(v, v, True, field=p.f, linear=True),
                                    largestElationGroup=max(elation_orders(v, field=p.f))))
            tags.append(match + 1)
        candidates.append(dict(**case, placementDimension=dimension, placementClasses=tags))
    if q in (32, 64):
        graph, infinity = km_graph(p.f)
        published = {a: [x for x, z in enumerate(graph) if z == a] for a in set(graph)}
        published[q] = infinity
        for case in classes:
            case['matchesPublishedExample'] = bool(equivalences(case['rows'], published, field=p.f))
    report = dict(q=q, fieldPolynomial=MODULI[q], normals=normals, strata=rows,
                  shapes=candidates, classes=classes)
    save(destination, report)
    print(f'Order {q}: {len(shapes)} shapes, {sum(len(c["placementClasses"]) for c in candidates)} placements, '
          f'{len(classes)} projective semilinear classes')
    return report


def reader(catalogue):
    """Shear a marked infinity point to slope zero for the affine line viewer."""
    from verify_four_cycles import four_subline_count
    q = catalogue['q']
    mul, _ = powers(q, catalogue['fieldPolynomial'])
    long_lines = q // 4 + 1
    bisecants = (q + 4) * q // 2
    result = []
    for i, case in enumerate(catalogue['classes'], 1):
        rows = {int(a): points for a, points in case['rows'].items()}
        shear = min(rows[q])
        graph = [-1] * q
        for a, points in rows.items():
            if a == q:
                continue
            for z in points:
                y = z ^ mul[shear][a]
                assert graph[y] == -1
                graph[y] = a
        assert -1 not in graph
        result.append(dict(order=q, type=4, index=i, modulus=catalogue['fieldPolynomial'],
                           stabilizer=case['stabilizer'], elation=case['largestElationGroup'],
                           fourSublines=four_subline_count(q, case),
                           published=case.get('matchesPublishedExample', False), xByY=graph,
                           infinitySlopes=sorted(z ^ shear for z in rows[q]),
                           intersections={'0': q*q + q + 1 - bisecants - long_lines,
                                          '2': bisecants, '4': long_lines}))
    return result


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('action', choices=('prepare', 'collect', 'reader'))
    cli.add_argument('order', type=int, choices=MODULI)
    cli.add_argument('folder', type=Path)
    cli.add_argument('output', type=Path, nargs='?')
    args = cli.parse_args()
    if args.action == 'prepare':
        prepare(args.order, args.folder)
    elif args.action == 'reader' and args.output:
        catalogue = json.loads(args.folder.read_text())
        if catalogue['q'] != args.order:
            cli.error('catalogue has a different order')
        save(args.output, reader(catalogue))
    elif args.action == 'collect' and args.output:
        collect(args.order, args.folder, args.output)
    else:
        cli.error('collect and reader require an output JSON path')
