"""Reduce five moved lines to partitions of their four landing points on each ray."""
from collections import Counter
from itertools import combinations, permutations

VERTICES = tuple(range(5))
PAIRS = tuple(combinations(VERTICES, 2))
INDEX = {edge: index for index, edge in enumerate(PAIRS)}


def partitions(items):
    if not items:
        yield ()
        return
    first, *tail = items
    for rest in partitions(tail):
        yield ((first,),) + rest
        for index, block in enumerate(rest):
            yield rest[:index] + ((first,) + block,) + rest[index + 1:]


def patterns(loss_floor=7):
    """One representative per permutation of the five noncentral lines.

    A colored edge ij records the unique ray r on which i and j coincide.
    -1 means their difference direction is absent. Color classes on a ray
    are disjoint cliques, the blocks of a partition of its four entries.
    """
    actions = []
    for perm in permutations(VERTICES):
        images = [INDEX[tuple(sorted((perm[i], perm[j])))] for i, j in PAIRS]
        actions.append((images, perm))
    choices = []
    for ray in VERTICES:
        options = []
        for cells in partitions([i for i in VERTICES if i != ray]):
            edges = tuple(INDEX[tuple(sorted(pair))] for cell in cells for pair in combinations(cell, 2))
            gain = 4 - len(cells)
            options.append((edges, sum(1 << e for e in edges), gain, len(edges) - gain))
        choices.append(options)
    seen, representatives = set(), []
    colors = [-1] * len(PAIRS)

    def visit(ray, used, duplicates, expense):
        if ray == 5:
            key = tuple(colors)
            if duplicates < loss_floor or key in seen:
                return
            for images, perm in actions:
                transformed = [-1] * len(PAIRS)
                for edge, color in enumerate(colors):
                    if color >= 0:
                        transformed[images[edge]] = perm[color]
                seen.add(tuple(transformed))
            representatives.append(key)
            return
        for edges, mask, gain, penalty in choices[ray]:
            if mask & used or expense + penalty > len(PAIRS) - loss_floor:
                continue
            if duplicates + gain + 3 * (4 - ray) < loss_floor:
                continue
            for e in edges:
                colors[e] = ray
            visit(ray + 1, used | mask, duplicates + gain, expense + penalty)
            for e in edges:
                colors[e] = -1

    visit(0, 0, 0, 0)
    return representatives


def system(colors, binary):
    """Identify signed minor variables, retain required inequalities and five Pfaffians."""
    adjacent = [[] for _ in PAIRS]

    def atom(i, j):
        return (INDEX[i, j], 1) if i < j else (INDEX[j, i], -1)

    for (i, j), ray in zip(PAIRS, colors):
        if ray < 0:
            continue
        a, x = atom(ray, i)
        b, y = atom(ray, j)
        relation = 1 if binary else x * y
        adjacent[a].append((b, relation))
        adjacent[b].append((a, relation))

    labels = [None] * len(PAIRS)
    count = 0
    for edge in range(len(PAIRS)):
        if labels[edge] is not None:
            continue
        labels[edge] = (count, 1)
        pending = [edge]
        while pending:
            u = pending.pop()
            for v, ratio in adjacent[u]:
                value = (count, labels[u][1] * ratio)
                if labels[v] is None:
                    labels[v] = value
                    pending.append(v)
                elif labels[v] != value:
                    return None
        count += 1

    distinct = set()
    for (i, j), ray in zip(PAIRS, colors):
        for other in VERTICES:
            if other in (i, j, ray):
                continue
            a, x = atom(other, i)
            b, y = atom(other, j)
            u, us = labels[a]
            v, vs = labels[b]
            sign = 1 if binary else x * y * us * vs
            if u == v and sign == 1:
                return None
            if u != v:
                distinct.add((min(u, v), max(u, v), sign))

    pfaffians = []
    for a, b, c, d in combinations(VERTICES, 4):
        terms = Counter()
        for i, j, h, l, sign in ((a,b,c,d,1), (a,c,b,d,-1), (a,d,b,c,1)):
            u, us = labels[INDEX[i, j]]
            v, vs = labels[INDEX[h, l]]
            terms[tuple(sorted((u, v)))] += us * vs * sign
        pfaffians.append(dict(terms))
    return count, labels, sorted(distinct), pfaffians


def loss(colors):
    total = 0
    for ray in VERTICES:
        nodes = {i: {i} for i in VERTICES if i != ray}
        for (i, j), color in zip(PAIRS, colors):
            if color == ray:
                nodes[i].add(j)
                nodes[j].add(i)
        total += 4 - len({frozenset(block) for block in nodes.values()})
    return total


def pattern_id(colors):
    return ''.join(str(c + 1) for c in colors)
