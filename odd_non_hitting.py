"""Check small deficits by extending subsets of Kéri's published complete arcs."""
import argparse
import hashlib
import json
from collections import Counter
from itertools import combinations
from pathlib import Path
from urllib.request import urlopen

from constructions import Field

# Minimum marked arc size; the table gives all nonconic complete hosts at or above it.
HOSTS = {11: (9, {9: 3, 10: 1}), 13: (10, {10: 21, 12: 1}),
         17: (13, {13: 8, 14: 1}), 19: (14, {14: 70}), 23: (17, {17: 5}),
         25: (18, {18: 41, 21: 1}), 27: (19, {19: 5, 22: 1}),
         29: (21, {21: 2, 24: 1})}
BASE = 'https://old.sztaki.hu/~keri/n-arcs/'


class OddPlane:
    def __init__(self, q):
        self.q = q
        self.f = Field(q)
        self.points = [(1, x, y) for x in range(q) for y in range(q)]
        self.points += [(0, 1, y) for y in range(q)] + [(0, 0, 1)]
        self.index = {p: i for i, p in enumerate(self.points)}
        add, mul = self.f.add, self.f.mul
        self.lines = []
        self.pencils = [[] for p in self.points]
        for i, (a, b, c) in enumerate(self.points):
            row = [j for j, (x, y, z) in enumerate(self.points)
                   if add[add[mul[a][x]][mul[b][y]]][mul[c][z]] == 0]
            assert len(row) == q+1
            self.lines.append(row)
            for j in row:
                self.pencils[j].append(i)
        self.join = [[-1] * len(self.points) for _ in self.points]
        for i, row in enumerate(self.lines):
            for p, t in combinations(row, 2):
                self.join[p][t] = self.join[t][p] = i

    def catalogue_field(self):
        q, f = self.q, self.f
        if q not in (25, 27):
            return list(range(q))
        p, poly = (5, [2, 1, 1]) if q == 25 else (3, [1, 2, 0, 1])
        def value(coeffs, x):
            y = 0
            for a in reversed(coeffs):
                y = f.add[f.mul[y][x]][a]
            return y
        root = next(x for x in range(p, q) if value(poly, x) == 0)
        m = [value([(x // p**j) % p for j in range(len(poly)-1)], root) for x in range(q)]
        assert len(set(m)) == q
        return m

    def deficit(self, points):
        marked = set(points)
        assert len(marked) == self.q+1
        zeros = sum(marked.isdisjoint(line) for line in self.lines)
        return self.q * (self.q-1)//2 - zeros


def hosts(g, k, expected, folder, fetch):
    name = f'{g.q}q3x{k-3}.txt'
    p = folder / name
    if fetch and not p.exists():
        with urlopen(BASE + name, timeout=20) as stream:
            data = stream.read(150000)
        if len(data) == 150000:
            raise ValueError('unexpected catalogue size')
        p.write_bytes(data)
    text = p.read_text(encoding='ascii').split('B-list:')[0]
    rows = [[int(v) for v in line.split()] for line in text.splitlines() if line.strip() and line.strip()[0].isdigit()]
    assert len(rows) == 2 * expected and all(len(r) == k-4 for r in rows)
    labels = g.catalogue_field()
    result = []
    for xs, ys in zip(rows[::2], rows[1::2]):
        points = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)]
        points += [(1, labels[x], labels[y]) for x, y in zip(xs, ys)]
        pts = [g.index[t] for t in points]
        secants = {g.join[u][v] for u, v in combinations(pts, 2)}
        assert len(secants) == k * (k-1)//2
        assert all(any(i in secants for i in g.pencils[x]) for x in range(len(g.points)) if x not in pts)
        result.append(pts)
    return result, hashlib.sha256(p.read_bytes()).hexdigest()


def check_host(g, host, minimum, budget):
    outside = sorted(set(range(len(g.points))) - set(host))
    tested = hits = leaves = 0
    witness = {}
    for k in range(minimum, len(host)+1):
        need = g.q+1-k
        for arc in combinations(host, k):
            tested += 1
            secants = {g.join[p][t] for p, t in combinations(arc, 2)}
            choices = []
            # A maximal arc in the chosen set forces positive cost for every addition.
            for x in outside:
                price = sum(i in secants for i in g.pencils[x])
                if 0 < price <= budget - need + 1:
                    choices.append((price, x))
            choices.sort()
            if len(choices) < need or sum(v for v, _ in choices[:need]) > budget:
                continue
            hits += 1
            selected = list(arc)
            def extend(start, remaining, cost):
                nonlocal leaves
                if remaining == 0:
                    leaves += 1
                    assert g.deficit(selected) == cost
                    witness.setdefault(cost, tuple(g.points[x] for x in selected))
                    return
                for u in range(start, len(choices)-remaining+1):
                    if cost + sum(choices[v][0] for v in range(u, u+remaining)) > budget:
                        break
                    _, x = choices[u]
                    increment = len(selected) - len({g.join[x][v] for v in selected})
                    if cost + increment + remaining - 1 <= budget:
                        selected.append(x)
                        extend(u+1, remaining-1, cost+increment)
                        selected.pop()
            extend(0, need, 0)
    return tested, hits, leaves, witness


def run(q, folder, fetch):
    g = OddPlane(q)
    minimum, sizes = HOSTS[q]
    budget = (q-5)//2
    stats = []
    witnesses = {}
    for k, expected in sizes.items():
        arcs, digest = hosts(g, k, expected, folder, fetch)
        subsets = admitted = leaves = 0
        for a in arcs:
            n, survivors, count, w = check_host(g, a, minimum, budget)
            subsets += n
            admitted += survivors
            leaves += count
            witnesses.update(w)
        stats.append(dict(size=k, classes=len(arcs), sha256=digest, subsets=subsets, admitted=admitted, leaves=leaves))
    conic = {g.index[(1,t,g.f.mul[t][t])] for t in range(q)} | {g.index[(0,0,1)]}
    removed = g.index[(0,0,1)]
    moves = {}
    targets = {(q-3)//2,(q-1)//2}
    for p in range(len(g.points)):
        if p in conic:
            continue
        d = g.deficit(conic.difference([removed]).union([p]))
        if d in targets and d not in moves:
            moves[d] = dict(remove=g.points[removed], add=g.points[p])
        if set(moves) == targets:
            break
    assert set(moves) == targets
    assert all(m*((q-1)//2-m) > budget for m in range(1,q+2-minimum))
    return dict(q=q, minimumArc=minimum, deficitThrough=budget, hosts=stats, witnesses=witnesses, conicMoves=moves)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('folder', type=Path)
    ap.add_argument('--fetch', action='store_true', help='retrieve missing tables directly from the author')
    ap.add_argument('--orders', nargs='+', type=int, default=list(HOSTS))
    ap.add_argument('--output', type=Path)
    args = ap.parse_args()
    args.folder.mkdir(exist_ok=True, parents=True)
    result = []
    for order in args.orders:
        item = run(order, args.folder, args.fetch)
        print(order, [(a['subsets'],a['admitted'],a['leaves']) for a in item['hosts']], sorted(item['witnesses']), flush=True)
        result.append(item)
    if args.output:
        args.output.write_text(json.dumps(result,separators=(',', ':'))+'\n',encoding='utf-8')
