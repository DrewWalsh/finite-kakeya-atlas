"""Check the affine size counts and Frobenius classes of the moved-tangent family."""
from collections import Counter
from math import gcd
from constructions import Field


def check(q):
    f=Field(q)
    p=next(d for d in range(2,q+1) if q%d==0)
    if p==2 or q<7:
        raise ValueError('Choose an odd prime power at least seven')
    h=1
    while p**h<q:
        h+=1
    minimum=(q*q+2*q-1)//2
    sizes={c:len(f.union(f.conic_switch(1,c))) for c in range(1,q)}
    def good_count(order):
        return (order-2+(1 if order%4==1 else -1))//4
    g=good_count(q)
    first=minimum+(q-5)//2
    assert Counter(sizes.values())=={first:g,first+1:q-1-2*g,first+2:g}
    good={c for c,size in sizes.items() if size==first}
    classes=[]
    while good:
        c=min(good)
        orbit=[]
        while c in good:
            orbit.append(c)
            good.remove(c)
            a=1
            for _ in range(p):
                a=f.mul[a][c]
            c=a
        assert c==orbit[0]
        classes.append(orbit)
    count=sum(good_count(p**gcd(i,h)) for i in range(h) if (h//gcd(i,h))%2)
    assert count==len(classes)*h
    return g,len(classes)


if __name__=='__main__':
    import argparse
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('orders',nargs='*',type=int,default=[7,9,11,13,17,19,25,27,49,81])
    for q in ap.parse_args().orders:
        affine,semilinear=check(q)
        print(q,affine,'affine classes,',semilinear,'semilinear')
