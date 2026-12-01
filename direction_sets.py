"""List projective equivalence classes of a fixed number of directions."""
from itertools import combinations, permutations
from constructions import Field


def representatives(field, count):
    q = field.q
    if not 3 <= count <= q+1:
        raise ValueError("Choose at least three available directions")
    # A fractional linear map is uniquely specified by the preimages of infinity, zero and one.
    vec = [(1,0)] + [(m,1) for m in range(q)]
    add,mul,neg = field.add,field.mul,field.neg
    determinant = [[add[mul[x][v]][neg[mul[y][u]]] for u,v in vec] for x,y in vec]
    unseen = {(0,1,2)+tail for tail in combinations(range(3,q+1),count-3)}
    rows = []
    while unseen:
        seed = min(unseen)
        images = set()
        for a,b,c in permutations(seed,3):
            scale = mul[determinant[c][a]][field.inv[determinant[c][b]]]
            transformed = [0 if d==a else 1+mul[scale][mul[determinant[d][b]][field.inv[determinant[d][a]]]] for d in seed]
            images.add(tuple(sorted(transformed)))
        assert seed in images and images <= unseen
        unseen.difference_update(images)
        rows.append(list(seed))
    return rows


def pencil_search_input(q, anchors):
    field = Field(q)
    return dict(order=q, centers=representatives(field, anchors),
                add=field.add, mul=field.mul, neg=field.neg, inv=[0]+field.inv[1:])


if __name__ == '__main__':
    import argparse, json
    from pathlib import Path
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('order', type=int)
    parser.add_argument('count', type=int)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    data = pencil_search_input(args.order, args.count)
    args.output.write_text(json.dumps(data, separators=(',', ':')), encoding='utf-8')
    print(len(data['centers']), 'direction-set classes')
