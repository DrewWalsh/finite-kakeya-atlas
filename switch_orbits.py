"""Compare the orbits of conic switches with the independently counted second size."""
from itertools import product
from pathlib import Path
import argparse
import json
from constructions import Field


def actions(f):
    q = f.q
    add, mul, neg, inv = f.add, f.mul, f.neg, f.inv
    normals = [(1, 0)] + [(neg[m], 1) for m in range(q)]
    direction = {v: i for i, v in enumerate(normals)}
    for a, b, c, d in product(range(q), repeat=4):
        first = next((v for v in (a, b, c, d) if v), 0)
        if first != 1 or mul[a][d] == mul[b][c]:
            continue
        image = []
        for u, v in normals:
            h = add[mul[a][u]][mul[b][v]]
            k = add[mul[c][u]][mul[d][v]]
            scale = inv[k or h]
            image.append((direction[mul[h][scale], mul[k][scale]], scale))
        yield image


def normalized(bs, f):
    add, mul, neg = f.add, f.mul, f.neg
    x, y = bs[:2]
    shifted = [0, 0] + [add[add[b][neg[y]]][mul[m][x]] for m, b in enumerate(bs[2:], 1)]
    scale = f.inv[next((v for v in shifted if v), 1)]
    return tuple(mul[scale][v] for v in shifted)


def orbit(bs, f, group):
    rows = set()
    for mapping in group:
        image = [0] * len(bs)
        for value, (target, scale) in zip(bs, mapping):
            image[target] = f.mul[scale][value]
        rows.add(normalized(image, f))
    return rows


def classify(q):
    f = Field(q)
    group = list(actions(f))
    assert len(group) == q * (q*q - 1)
    rows = json.loads((Path(__file__).parent / 'results' / f'order-{q}.json').read_text(encoding='utf-8-sig'))['results']
    second = rows[1]
    # Three additional configurations at order nine and one at order eleven.
    # The orbit accounting below independently certifies completeness.
    extra = {
        9: [
            [0,0,4,1,5,0,3,2,3,6],
            [0,0,8,1,5,6,4,2,3,6],
            [0,0,4,1,7,6,3,2,5,6],
        ],
        11: [[0,0,0,1,3,5,2,10,8,7,9,3]],
    }
    seeds = [(offset, f.conic_switch(1, offset)) for offset in range(1, q)]
    seeds.extend((None, bs) for bs in extra.get(q, []))
    classes, seen = [], set()
    for offset, bs in seeds:
        points = f.union(bs)
        if len(points) != second['size'] or normalized(bs, f) in seen:
            continue
        images = orbit(bs, f, group)
        assert not images.intersection(seen)
        seen.update(images)
        contained = []
        for d in range(q + 1):
            full = 0
            for b in range(q):
                line = ((b, t) if d == 0 else (t, f.add[f.mul[d-1][t]][b]) for t in range(q))
                full += all(point in points for point in line)
            contained.append(full)
        assert contained == [1] * (q + 1)
        classes.append(dict(offset=offset, intercepts=bs, normalized=len(images)))
    weight = q*q*(q-1)
    assert len(seen)*weight == second['presentations']
    return dict(order=q, size=second['size'], total=second['presentations'], classes=classes)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('orders', nargs='*', type=int, default=[7, 9, 11, 13])
    result = [classify(q) for q in cli.parse_args().orders]
    print(json.dumps(result, separators=(',', ':')))
