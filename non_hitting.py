"""Construct projective non-hitting witnesses and check them by counting all lines."""
import argparse
import json
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations
from pathlib import Path
from random import Random

from constructions import Field
from even_witnesses import km_graph


class Plane:
    """Points and line coefficients both have first nonzero entry one."""

    def __init__(self, q):
        self.q = q
        self.f = Field(q)
        self.mul = self.f.mul
        self.elements = [(1, x, y) for x in range(q) for y in range(q)]
        self.elements += [(0, 1, y) for y in range(q)] + [(0, 0, 1)]
        self.index = {point: i for i, point in enumerate(self.elements)}

    def normalize(self, p):
        inverse = self.f.inv[next(v for v in p if v)]
        return tuple(self.mul[v][inverse] for v in p)

    def cross(self, u, v):
        a, b, c = u
        x, y, z = v
        m = self.mul
        return self.normalize((m[b][z] ^ m[c][y], m[c][x] ^ m[a][z], m[a][y] ^ m[b][x]))

    def incident(self, p, line):
        a, b, c = line
        x, y, z = p
        return self.mul[a][x] ^ self.mul[b][y] ^ self.mul[c][z] == 0

    @lru_cache(maxsize=1536)
    def pencil(self, p):
        a, x, y = p
        if a:
            rows = [(self.mul[x][t] ^ y, t, 1) for t in range(self.q)] + [(x, 1, 0)]
        elif x:
            rows = [(t, y, 1) for t in range(self.q)] + [(1, 0, 0)]
        else:
            rows = [(t, 1, 0) for t in range(self.q)] + [(1, 0, 0)]
        return tuple(self.index[self.normalize(row)] for row in rows)

    def models(self):
        # The four coordinate-frame points are on this conic for b=2.
        m = self.mul
        h = {p for p in self.elements for x, y, z in [p]
             if (m[x][y] ^ m[2][m[x][z]] ^ m[3][m[y][z]]) == 0}
        h.add(self.normalize((3, 2, 1)))
        assert len(h) == self.q + 2
        models = {'regular hyperoval': h}
        if self.q in (32, 64):
            graph, missing = km_graph(self.f)
            models['KM-arc of type four'] = {self.normalize((x, y, 1)) for x, y in enumerate(graph)}
            models['KM-arc of type four'].update(self.normalize((c, 1, 0)) for c in missing)
        return models

    def counts(self, points):
        counts = [0] * len(self.elements)
        for point in points:
            for i in self.pencil(point):
                counts[i] += 1
        return counts

    def direct_certificate(self, base, removed, added):
        assert set(removed) <= base and not (set(added) & base)
        points = base.difference(removed).union(added)
        assert len(points) == self.q + 1
        # Independent of pencil(), enumerate incidence by the defining dot product.
        hist = Counter(sum(self.incident(p, line) for p in points) for line in self.elements)
        d = self.q * (self.q - 1) // 2 - hist[0]
        cost = sum((k - 1) * (k - 2) // 2 * n for k, n in hist.items() if k >= 3)
        odd = sum(n for k, n in hist.items() if k % 2)
        penalty = sum(((k - 2) ** 2 // 4) * n for k, n in hist.items() if k >= 4)
        assert d == cost and odd == self.q + 1 + 4 * d - 4 * penalty
        return d, dict(sorted(hist.items()))


def build(q):
    g = Plane(q)
    models = g.models()
    rng = Random(9137 + q)
    maximum = 3 * q // 2
    rows = {}

    def search(base_name, deletions, additions):
        base = models[base_name]
        counts = model_counts[base_name].copy()
        for p in deletions:
            for i in g.pencil(p):
                counts[i] -= 1
        zeros = counts.count(0)
        for p in additions:
            for i in g.pencil(p):
                if counts[i] == 0:
                    zeros -= 1
                counts[i] += 1
        d = q * (q - 1) // 2 - zeros
        if d <= maximum and d not in rows:
            checked, hist = g.direct_certificate(base, deletions, additions)
            assert d == checked
            rows[d] = dict(deficit=d, missed=zeros, model=base_name, remove=deletions,
                           add=additions, distribution=hist)
        return d

    model_counts = {name: g.counts(base) for name, base in models.items()}
    regular = 'regular hyperoval'
    h = models[regular]
    assert set(model_counts[regular]) == {0, 2}
    frame = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)]
    assert set(frame) <= h
    search(regular, frame[:1], [])
    for size, targets in [(2, {q//2-1, q//2}), (3, set(range(q-4, q))),
                          (4, set(range(3*q//2-9, 3*q//2+1)))]:
        targets = {d for d in targets if d <= maximum}
        if not targets:
            continue
        deleted = frame[:size]
        sides = [g.cross(p, v) for p, v in combinations(deleted, 2)]
        groups = defaultdict(list)
        for point in g.elements:
            if point not in h:
                groups[sum(g.incident(point, line) for line in sides)].append(point)
        if size == 4:
            diagonal = sorted(groups[2])
            assert len(diagonal) == 3
            search(regular, deleted, diagonal)
            # Two diagonals and a point on a third side realize deficit 3q/2-1.
            for u in range(2, q):
                d = search(regular, deleted, [(1, 1, 0), (1, 0, 1), (0, 1, u)])
                if d == 3*q//2-1:
                    break
        for _ in range(10000):
            if targets <= rows.keys():
                break
            pattern = [rng.choice(sorted(groups)) for _ in range(size - 1)]
            added = [rng.choice(groups[n]) for n in pattern]
            if len(set(added)) == len(added):
                search(regular, deleted, added)
        assert targets <= rows.keys(), (q, targets - rows.keys())
    km = 'KM-arc of type four'
    if km in models:
        k = models[km]
        counts = model_counts[km]
        assert set(counts) == {0, 2, 4}
        rays = [sorted(p for p in k if g.incident(p, line))
                for line, size in zip(g.elements, counts) if size == 4]
        ktargets = {3*q//4-3, 3*q//4-2, 3*q//4} | set(range(5*q//4-7, 5*q//4+1))
        ktargets = {d for d in ktargets if d <= maximum}
        exterior = [p for p in g.elements if p not in k]
        for parts in ([3], [2, 1], [1, 1, 1], [4], [3, 1], [2, 2], [2, 1, 1], [1, 1, 1, 1]):
            deleted = [p for n, ray in zip(parts, rays) for p in ray[:n]]
            if len(deleted) == 3:
                search(km, deleted, [])
            elif max(ktargets) > q:
                # Sample three loci, including the long ray emptied by four deletions.
                long_line = g.cross(*rays[0][:2])
                other_line = g.cross(*rays[-1][:2])
                for locus in (exterior, [p for p in exterior if g.incident(p, long_line)],
                              [p for p in exterior if g.incident(p, other_line)]):
                    for p in rng.sample(locus, min(20, len(locus))):
                        search(km, deleted, [p])
        assert ktargets <= rows.keys(), (q, ktargets - rows.keys())
    return dict(order=q, through=maximum, witnesses=[rows[d] for d in sorted(rows)])


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--orders', nargs='+', type=int, default=[32, 64, 128])
    ap.add_argument('--output', type=Path)
    args = ap.parse_args()
    if any(q < 32 or q & (q - 1) for q in args.orders):
        ap.error('supply binary prime powers of order at least 32')
    data = [build(q) for q in args.orders]
    if args.output:
        args.output.write_text(json.dumps(data, separators=(',', ':')) + '\n', encoding='utf-8')
    for item in data:
        print(item['order'], [r['deficit'] for r in item['witnesses']])
