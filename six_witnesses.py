"""Build six-line witnesses over fields of order at least 49."""
import argparse
import json
from pathlib import Path
from itertools import combinations
from constructions import Field
from five_witnesses import intercepts, realize

TEMPLATES = Path(__file__).resolve().parent / 'results' / 'six-vector-templates.json'


def power(f,x,n):
    a = 1
    while n:
        if n & 1:
            a = f.mul[a][x]
        x = f.mul[x][x]
        n //= 2
    return a


def templates(f,p,t):
    data = json.loads(TEMPLATES.read_text(encoding='utf-8'))
    rows = data[str(p if p in (2,3,5,7) else 0)]
    def evaluate(coefficients):
        y = 0
        for c in reversed(coefficients):
            y = f.add[f.mul[y][t]][c%p]
        return y
    return {int(d): [(1,0),(0,1)]+[(evaluate(a),evaluate(b)) for a,b in vs]
            for d,vs in rows.items()}


def verify_templates():
    """Check all formal determinant patterns and their specialization bounds."""
    data = json.loads(TEMPLATES.read_text(encoding='utf-8'))
    for key, rows in data.items():
        p = int(key)
        required = set(range(11))
        if p != 2:
            required.add(11)
        if p != 3:
            required.add(12)
        assert {int(d) for d in rows} == required
        degree = 4 if p == 2 else (2 if p else 0)
        def determinant(v,w):
            a,b = v
            c,d = w
            out = [0]*(degree+1)
            for i,x in enumerate(a):
                for j,y in enumerate(d):
                    out[i+j] += x*y
            for i,x in enumerate(b):
                for j,y in enumerate(c):
                    out[i+j] -= x*y
            if p:
                out = [z%p for z in out]
            return tuple(out)
        for loss,coordinates in rows.items():
            vs = [([1],[0]), ([0],[1]), *coordinates]
            actual = 0
            for i, v in enumerate(vs):
                row = [determinant(v,w) for j,w in enumerate(vs) if i!=j]
                assert all(any(x) for x in row)
                actual += 5-len(set(row))
                if not p:
                    for x,y in combinations({0,*(v[0] for v in row)},2):
                        gap = abs(x-y)
                        for prime in (2,3,5,7):
                            while gap%prime==0:
                                gap //= prime
                        assert gap == 1
            assert actual==int(loss), (p,loss)


def vectors(f,p):
    q = f.q
    if q < 49:
        raise ValueError('The uniform six-line interval starts at order 49')
    t = p if q>p else 0
    seeds = templates(f,p,t)
    if q==49:
        # Check the available quadratic generator directly.
        for t in range(7,q):
            seeds=templates(f,p,t)
            try:
                if all(sum(intercepts(f,vs)[1])==d for d,vs in seeds.items()):
                    break
            except ValueError:
                continue
        else:
            raise AssertionError('No common parameter in the quadratic field')
    if p==2:
        omega = next((a for a in range(q) if f.add[f.mul[a][a]][a]==1),None)
        if omega is not None:
            c = f.add[1][f.mul[omega][t]]
            b = f.add[c][omega]
            a = f.add[omega][1]
            seeds[11] = realize(f,'542301340520111',[1,a,b,c,f.add[t][1],t],p)
    elif p==3:
        c = next((x for x in range(q) if f.add[f.add[power(f,x,3)][power(f,x,2)]][x]==1),None)
        if c is not None:
            b = f.add[power(f,c,2)][1]
            a = f.add[f.add[power(f,c,2)][c]][2]
            seeds[12] = realize(f,'450620613124350',[1,a,b,c],p)
    elif p==5:
        seeds[13] = realize(f,'423631635544234',[1,2,4],p)
    return seeds


def witnesses(q):
    f = Field(q)
    p = next(d for d in range(2,q+1) if q%d == 0)
    result = {}
    for d,vs in vectors(f,p).items():
        bs, losses = intercepts(f,vs)
        size = q*q-6*q+36-d
        assert sum(losses)==d and len(f.union(bs))==size, (q,d)
        result[d] = bs
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('orders',type=int,nargs='*',default=[49,53,64,81,125,128,243,343])
    args = parser.parse_args()
    verify_templates()
    for q in args.orders:
        print(q,sorted(witnesses(q)))
