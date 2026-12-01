"""Determine whether the affine orbits of one-line switches exhaust a second-size search."""
from math import comb
from constructions import Field
from switch_orbits import actions, normalized, orbit
from verify_larger import load, totals


def classify(q):
    evidence = load(q,'exclusions')['marked_arcs']
    census = load(q,'existence')['results']
    target = census[1]['size']
    delta = target-q*(q+1)//2
    search = next(s for s in evidence if not s['maximum_only'] and s['limit'] >= delta)
    k = search['size']
    # All smaller maximum arcs must be impossible at this size.
    for j in range(2,k):
        assert 2*(q+1-j)-j//2 > delta or any(
            s['maximum_only'] and s['size']==j and s['limit']>=delta and totals(s)[delta]==0
            for s in evidence
        )
    f, known, classes = Field(q), set(), []
    group = list(actions(f))
    assert len(group) == q*(q*q-1)
    def mask(d,b):
        return sum(1 << (q*x+y) for x,y in (
            (b,t) if d==0 else (t,f.add[f.mul[d-1][t]][b]) for t in range(q)))
    lines = [[mask(d,b) for b in range(q)] for d in range(q+1)]
    for offset in range(1,q):
        bs = f.conic_switch(1,offset)
        points = f.union(bs)
        if len(points)!=target or normalized(bs,f) in known:
            continue
        images = orbit(bs,f,group)
        assert images.isdisjoint(known)
        known.update(images)
        bitmap = sum(1 << (q*x+y) for x,y in points)
        assert all(sum((line & bitmap)==line for line in direction)==1 for direction in lines)
        classes.append(dict(offset=offset,intercepts=bs,normalized=len(images)))

    total_marked = 0
    for row in search['rows']:
        directions = row['directions']
        def covers_arc(bs):
            union = 0
            for d in directions:
                union |= lines[d][bs[d]]
            return union.bit_count() == k*q-comb(k,2)
        found = sum(covers_arc(bs) for bs in known)
        assert found==row['counts'][delta], (directions,found,row['counts'][delta])
        total_marked += found
    return dict(order=q,size=target,total=len(known)*q*q*(q-1),classes=classes,marked=total_marked)


if __name__=='__main__':
    import argparse, json
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('orders',type=int,nargs='*',default=[17])
    print(json.dumps([classify(q) for q in parser.parse_args().orders],separators=(',',':')))
