"""Construct every member of the five-line band over a specified field of order >= 36."""
from constructions import Field
from itertools import combinations
from five_patterns import system, vertices_for


def small_losses(field, p):
    q = field.q
    t = p
    one, minus = 1, p - 1
    if p == 2:
        u = field.mul[t][t]
        a = field.add[t][one]
        triples = [
            ((u,t),(t,a),(a,u)), ((u,t),(t,a),(one,u)),
            ((t,one),(t,a),(a,t)), ((t,one),(t,a),(one,t)),
            ((t,t),(t,one),(one,a)), ((t,one),(one,t),(one,a)),
            ((t,t),(t,one),(one,t)),
        ]
    elif p == 3:
        n = field.neg[t]
        triples = [
            ((t,t),(n,minus),(minus,n)), ((t,t),(t,minus),(minus,n)),
            ((t,t),(t,minus),(minus,t)), ((t,t),(t,one),(n,one)),
            ((t,t),(t,one),(one,t)), ((t,t),(t,one),(one,minus)),
            ((t,one),(one,one),(one,minus)),
        ]
    elif p in (5,7):
        if q == 49:
            t = field.add[t][one]
        n, a = field.neg[t], field.add[t][one]
        triples = [
            ((t,t),(n,minus),(minus,n)), ((t,minus),(n,minus),(minus,t)),
            ((t,one),(n,one),(minus,minus)), ((t,one),(t,minus),(minus,minus)),
            ((t,one),(one,minus),(minus,minus)), ((t,one),(one,one),(one,minus)),
            ((n,one),(one,minus),(a,minus)),
        ]
    else:
        signed = [
            ((-1,2),(2,-1),(-2,-2)), ((-1,-2),(2,-1),(-2,-1)),
            ((-1,-1),(-1,2),(2,-1)), ((-1,2),(2,2),(-2,1)),
            ((1,1),(-1,2),(2,-1)), ((-1,1),(-1,-1),(-2,1)),
            ((-1,1),(-1,-1),(-2,-1)),
        ]
        triples = [tuple((x%p,y%p) for x,y in row) for row in signed]
    return {d: [(1,0),(0,1),*row] for d,row in enumerate(triples)}


def realize(field, pattern, ratios, p):
    colors = [int(c)-1 for c in pattern]
    count, labels, _, _ = system(colors, p == 2)
    assert count == len(ratios)
    vertices = vertices_for(colors)
    pairs = combinations(vertices,2)
    minor = {pair: (ratios[u] if sign == 1 else field.neg[ratios[u]])
             for pair,(u,sign) in zip(pairs, labels)}
    first = minor[0,1]
    return [(1,0),(0,first)] + [(field.mul[field.neg[minor[1,i]]][field.inv[first]],minor[0,i])
                                 for i in vertices[2:]]


def vectors(field, p):
    add, mul, neg = field.add, field.mul, field.neg
    found = small_losses(field, p)
    if p == 2:
        t = 2
        found[7] = realize(field,'3233133543',[1,t,add[t][1],add[t][1],t],p)
        root = next((x for x in range(field.q) if add[add[mul[x][x]][x]][1] == 0), None)
        if root is not None:
            found[8] = realize(field,'5424133543',[1,add[root][1],root],p)
            found[10] = realize(field,'3524451123',[1,root],p)
    else:
        if p == 5:
            found[7] = realize(field,'5233104503',[1,3,2],p)
        elif p == 7:
            found[7] = realize(field,'3523153040',[1,4,5],p)
        else:
            root = next((x for x in range(field.q) if mul[x][x] == add[x][1]), None)
            if root is not None:
                found[7] = realize(field,'5424130540',[1,add[1][neg[root]],root],p)
        if p >= 5:
            half = field.inv[2]
            found[8] = realize(field,'3502154203',[1,mul[3][half],neg[half]],p)
    return found


def intercepts(field, vs):
    directions, offsets = [], []
    for a,b in vs:
        if b:
            directions.append(1 + field.mul[field.neg[a]][field.inv[b]])
            offsets.append(field.inv[b])
        else:
            directions.append(0)
            offsets.append(field.inv[a])
    return field.pencil(directions,offsets)


def verify(q):
    if q < 36:
        raise ValueError('This uniform construction starts at order 36.')
    field = Field(q)
    p = next((d for d in range(2,q+1) if q%d == 0))
    examples = {}
    for d, vs in vectors(field,p).items():
        bs, losses = intercepts(field,vs)
        size = q*q-5*q+25-d
        assert sum(losses) == d and len(field.union(bs)) == size
        examples[d] = dict(size=size, intercepts=bs)
    return examples


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('order', type=int, nargs='*', default=[37,41,49,64,81,125,128,243])
    args = parser.parse_args()
    for q in args.order:
        print(q, sorted(verify(q)))
