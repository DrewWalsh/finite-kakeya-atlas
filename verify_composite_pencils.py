"""Check the subfield cases of the classification by direct finite searches."""
from collections import Counter, defaultdict
from itertools import combinations, product
from pathlib import Path
import argparse
import json

from five_secants import BinaryField, construct, verify_lines
from pencil_classes import census, quotient


def cubic_weights():
    """All 2^22 quadratic perturbations of the trace cubic on F4^3."""
    f = BinaryField(7)
    truth = sum(f.trace[f.mul(f.mul(x, y), z)] << (x + (y << 2) + (z << 4))
                for x, y, z in product(range(4), repeat=3))
    basis = [sum(bool(x & (1 << i)) << x for x in range(64)) for i in range(6)]
    monomials = [(1 << 64) - 1] + basis + [x & y for x, y in combinations(basis, 2)]
    counts = Counter([truth.bit_count()])
    for n in range(1, 1 << len(monomials)):
        truth ^= monomials[(n & -n).bit_length() - 1]
        counts[truth.bit_count()] += 1
    assert min(counts) == 18 and max(counts) == 46
    return dict(sorted(counts.items()))


def binary_planes(f):
    planes = {tuple(sorted((x, y, x ^ y))) for x, y in combinations(range(1, f.q), 2)}
    initial = []
    remaining = set(planes)
    while remaining:
        u = min(remaining)
        initial.append(u)
        remaining -= {tuple(sorted(f.mul(k, z) for z in u)) for k in range(1, f.q)}
    by_product = defaultdict(list)
    for x, y, z in sorted(planes):
        by_product[f.mul(f.mul(x, y), z)].append((x, y, z))
    return initial, by_product


def moments(f, directions):
    """Four-by-four elimination on two-bit exponents; infinity's coefficient is one."""
    finite = directions[1:]
    rows = [[1 for d in finite], list(finite), [f.mul(d, d) for d in finite],
            [f.mul(f.mul(d, d), d) for d in finite]]
    for i, row in enumerate(rows):
        row.append(int(i == 3))
    for j in range(4):
        k = next(i for i in range(j, 4) if rows[i][j])
        rows[j], rows[k] = rows[k], rows[j]
        rows[j] = [quotient(f, x, rows[j][j]) for x in rows[j]]
        for i in range(4):
            if i != j:
                c = rows[i][j]
                rows[i] = [a ^ f.mul(c, b) for a, b in zip(rows[i], rows[j])]
    return [1] + [row[-1] for row in rows]


def shapes(f, directions, initial, by_product):
    ratios = moments(f, directions)
    factors = {}
    for triple in combinations(range(5), 3):
        i, j, k = triple
        factors[triple] = [f.bracket(directions[a], directions[b]) for a, b in ((j, k), (i, k), (i, j))]
    scaled = {}

    def scale(plane, factor):
        key = (plane, factor)
        if key not in scaled:
            scaled[key] = {quotient(f, x, factor) for x in plane}
        return scaled[key]

    def extend(chosen, options):
        n = len(chosen)
        if n == 5:
            yield chosen
            return
        for u in options[n]:
            trial = chosen + [u]
            for i, j in combinations(range(n), 2):
                a, b, c = factors[i, j, n]
                if not scale(trial[i], a) & scale(trial[j], b) & scale(u, c):
                    break
            else:
                yield from extend(trial, options)

    for u in initial:
        a = f.mul(f.mul(u[0], u[1]), u[2])
        options = [by_product[f.mul(a, v)] for v in ratios]
        yield from extend([u], options)


def centered_placements(f, directions, normals):
    """Test collinearity on actual coordinates before using any classification formula."""
    fibers = []
    for u in normals:
        groups = [[] for _ in range(4)]
        for z in range(f.q):
            groups[f.trace[f.mul(z, u[0])] + 2*f.trace[f.mul(z, u[1])]].append(z)
        fibers.append(groups)
    bad = {}
    for i, j, k in combinations(range(5), 3):
        a, b, c = [f.bracket(directions[s], directions[t]) for s, t in ((j, k), (i, k), (i, j))]
        tails = [{f.mul(c, z) for z in row} for row in fibers[k]]
        forbidden = set()
        for m, n in product(range(4), repeat=2):
            sums = {f.mul(a, x) ^ f.mul(b, y) for x in fibers[i][m] for y in fibers[j][n]}
            forbidden.update((m, n, h) for h, tail in enumerate(tails) if sums & tail)
        bad[i, j, k] = forbidden
    for tail in product(range(4), repeat=3):
        labels = (0, 0) + tail
        if all(tuple(labels[k] for k in triple) not in wrong for triple, wrong in bad.items()):
            yield {d: set(fibers[i][labels[i]]) for i, d in enumerate(directions)}


def equivalent_on_each_ray(f, source, target):
    """Test the remaining scalar and shears after fixing the directions."""
    for c in range(1, f.q):
        shifts = {}
        for d, row in source.items():
            scaled = {f.mul(c, x) for x in row}
            first = next(iter(scaled))
            shifts[d] = {first ^ y for y in target[d]
                         if all(x ^ first ^ y in target[d] for x in scaled)}
            if not shifts[d]:
                break
        else:
            for a, b in product(shifts[0], shifts[f.q]):
                if all(a ^ f.mul(b, d) in shifts[d] for d in source if d != f.q):
                    return True
    return False


def verify(modulus):
    f = BinaryField(modulus)
    initial, by_product = binary_planes(f)
    result = []
    for orbit in census(f):
        directions = orbit['directions']
        canonical = {d: set(v) for d, v in construct(f, directions).items()}
        histogram = verify_lines(f, canonical)
        normal_shapes = list(shapes(f, directions, initial, by_product))
        candidates = [rows for family in normal_shapes for rows in centered_placements(f, directions, family)]
        assert candidates and all(equivalent_on_each_ray(f, g, canonical) for g in candidates)
        result.append(dict(**orbit, normalShapesBeforePlacement=len(normal_shapes),
                           centeredPlacements=len(candidates), intersections=histogram))
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    result = dict(sixBitCubicWeights=cubic_weights())
    for modulus in (19, 37, 67):
        q = 1 << (modulus.bit_length() - 1)
        result[q] = verify(modulus)
        print(q, len(result[q]), 'pencils, every placement equivalent on its own rays', flush=True)
    if args.output:
        args.output.write_text(json.dumps(result, separators=(',', ':')) + '\n', encoding='utf-8')
