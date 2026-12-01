"""Build small even-order Kakeya sets and count their covered affine points."""
from collections import Counter
from itertools import combinations
import argparse
import json
from constructions import Field


# Associated polynomials of published KM-arcs, in the authors' basis.
# The exponents of the coefficient of x^i are powers of u, u^5+u^2+1=0.
KM32 = [(28,29),(26,5),(24,18),(22,2),(20,2),(18,0),(16,11),(14,9),
        (12,19),(10,26),(8,29),(6,15),(4,30),(2,20),(1,6)]
KM64 = [48,34,20,16,6,4,1]


def power(f, v, n):
    result = 1
    while n:
        if n & 1:
            result = f.mul[result][v]
        v = f.mul[v][v]
        n //= 2
    return result


def km_graph(f):
    """Return the affine graph and its four points (c,1,0) at infinity."""
    q = f.q
    if q == 32:
        assert power(f,2,5) ^ power(f,2,2) == 1
        coefficients = [(i,power(f,2,e)) for i,e in KM32]
    elif q == 64:
        coefficients = [(i,1) for i in KM64]
    else:
        raise ValueError("This catalog supplies KM coordinates for 32 and 64")
    values = []
    for x in range(q):
        v = 0
        for degree, coefficient in coefficients:
            v ^= f.mul[coefficient][power(f,x,degree)]
        values.append(v)
    ratios = {f.mul[x^y][f.inv[values[x]^values[y]]]
              for x,y in combinations(range(q),2) if values[x]!=values[y]}
    w = sorted(set(range(q))-ratios)
    assert len(w)==4
    return values, w


def km_directions(f):
    """Dualize the published coordinates with a chosen member as infinity."""
    q = f.q
    values, w = km_graph(f)
    points = [(c,v,1) for c,v in enumerate(values)] + [(i,1,0) for i in w]
    directions = [[] for _ in range(q+1)]
    for a,b,c in points:
        if b:
            directions[1+f.mul[a][f.inv[b]]].append(f.mul[c][f.inv[b]])
        elif a:
            directions[0].append(f.mul[c][f.inv[a]])
        else:
            assert c==1
    assert sorted(map(len,directions))==[1]*q+[3]
    coverage = [0]*(q*q)
    for d,group in enumerate(directions):
        for b in group:
            for point in line_points(f,d,b):
                coverage[point] += 1
    assert set(coverage)=={0,2,4} and coverage.count(4)==q//4
    return directions


def line_points(f,d,b):
    if d==0:
        return range(b*f.q,(b+1)*f.q)
    return (x*f.q+(v^b) for x,v in enumerate(f.mul[d-1]))


def profile(f,bs):
    cover = [0]*(f.q*f.q)
    for d,b in enumerate(bs):
        for point in line_points(f,d,b):
            cover[point] += 1
    hist = Counter(cover)
    size = f.q*f.q-hist[0]
    odd = sum(n for m,n in hist.items() if m%2)
    penalty = sum(((m-2)**2//4)*n for m,n in hist.items() if m>=4)
    delta = size-f.q*(f.q+1)//2
    assert 4*delta==odd+4*penalty
    return delta


def three_switches(f):
    """Construct all seven offsets from moving three finite tangents."""
    q = f.q
    z = next(v for v in range(2,q) if f.mul[v][v]^v!=1)
    directions = (1,2,z+1)
    special = (z,z^1,f.mul[z][z]^z)
    h = f.conic_switch(0,0)
    result = {}
    start = 3*q//2-6
    def save(offsets):
        bs = h[:]
        for d,t in zip(directions,offsets):
            bs[d] ^= t
        delta = profile(f,bs)
        result.setdefault(delta,bs)
    for t in range(1,q):
        if t not in special:
            save((t,t,t))
        if all(start+i in result for i in range(3)):
            break
    for t in range(1,q):
        save((z,z^1,t))
        if len(result)==7:
            break
    assert set(result)==set(range(start,start+7))
    return result


def witnesses(q):
    if q<32 or q&(q-1):
        raise ValueError("A binary extension field of order at least 32 is required")
    f = Field(q)
    h = f.conic_switch(0,0)
    out = {0:h, q//2:f.conic_switch(0,1)}
    for t in range(1,q):
        bs = out[q//2][:]
        bs[2] ^= t
        out.setdefault(profile(f,bs),bs)
        if all(d in out for d in (q-2,q-1)):
            break
    out.update(three_switches(f))
    if q in (32,64):
        groups = km_directions(f)
        h = [g[0] for g in groups]
        out[3*q//4] = h
        targets = {5*q//4-3,5*q//4-2,5*q//4}
        for d in range(q+1):
            for v in range(q):
                if v in groups[d]:
                    continue
                bs = h[:]
                bs[d] = v
                delta = profile(f,bs)
                if delta in targets:
                    out.setdefault(delta,bs)
            if targets<=out.keys():
                break
        assert targets<=out.keys()
    for delta,bs in out.items():
        assert profile(f,bs)==delta and len(f.union(bs))==q*(q+1)//2+delta
    return dict(sorted(out.items()))


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('orders',nargs='*',type=int,default=[32,64])
    ap.add_argument('--json',action='store_true')
    args=ap.parse_args()
    for q in args.orders:
        rows=witnesses(q)
        print(json.dumps({'order':q,'offsets':rows}) if args.json else (q,list(rows)))
