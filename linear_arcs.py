"""Exhaust the additive associated polynomials of KM-arcs in a binary plane."""
import argparse
import json
from itertools import combinations
from pathlib import Path

from constructions import Field


def span(basis):
    values = [0]
    for v in basis:
        values += [x ^ v for x in values]
    return values


def subspaces(h, dimension):
    """Reduced binary bases with the leading bit of each row as its pivot."""
    for pivots in combinations(range(h), dimension):
        free = [(r, j) for r, p in enumerate(pivots) for j in range(p) if j not in pivots]
        for mask in range(1 << len(free)):
            basis = [1 << p for p in pivots]
            for b, (r, j) in enumerate(free):
                if mask >> b & 1:
                    basis[r] |= 1 << j
            yield tuple(sorted(span(basis)))


def representatives(field, dimension, use_frobenius):
    q = field.q
    h = q.bit_length() - 1
    remaining = set(subspaces(h, dimension))
    result = []
    while remaining:
        space = min(remaining)
        result.append(space)
        for _ in range(h if use_frobenius else 1):
            remaining.difference_update(tuple(sorted(field.mul[c][v] for v in space))
                                        for c in range(1, q))
            space = tuple(field.mul[v][v] for v in space)
    return result


def quotient(field, kernel):
    covered = set(kernel)
    basis = []
    for i in range(field.q.bit_length() - 1):
        x = 1 << i
        if x not in covered:
            basis.append(x)
            covered.update([v ^ x for v in covered])
    return span(basis)


def slope_masks(field, kernel, reps):
    """Nonzero secant slopes when a specified coset takes value a."""
    table = [[0] * field.q for _ in reps]
    for j, x in enumerate(reps[1:], 1):
        reciprocals = [field.inv[x ^ v] for v in kernel]
        for a in range(1, field.q):
            table[j][a] = sum(1 << field.mul[a][v] for v in reciprocals)
    return table


def extend(table, image, images, used):
    if len(images) == len(image):
        yield images
        return
    n = len(images)
    for value in image:
        if value in images:
            continue
        new = [value ^ v for v in images]
        union = used
        for k, y in enumerate(new, n):
            mask = table[k][y]
            if union & mask:
                break
            union |= mask
        else:
            yield from extend(table, image, images + new, union)


def census(q, dimensions):
    field = Field(q)
    h = q.bit_length() - 1
    reports = []
    for d in dimensions:
        kernels = representatives(field, d, True)
        images = representatives(field, h - d, False)
        hits = []
        for kernel in kernels:
            reps = quotient(field, kernel)
            table = slope_masks(field, kernel, reps)
            for image in images:
                for values in extend(table, image, [0], 0):
                    f = [0] * q
                    for u, y in zip(reps, values):
                        for k in kernel:
                            f[u ^ k] = y
                    hits.append(dict(kernel=kernel, image=image, values=f))
        reports.append(dict(type=1 << d, kernels=len(kernels), images=len(images), forms=hits))
        print(q, 'type', 1 << d, 'kernel classes', len(kernels), 'image classes', len(images),
              'normalized maps', len(hits), flush=True)
    return reports


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('q', type=int)
    parser.add_argument('output', type=Path)
    parser.add_argument('--dimensions', type=int, nargs='+')
    args = parser.parse_args()
    dimensions = args.dimensions or list(range(1, args.q.bit_length()))
    args.output.write_text(json.dumps(census(args.q, dimensions), separators=(',', ':')) + '\n',
                           encoding='utf-8')
