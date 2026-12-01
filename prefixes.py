"""Group six selected directions under their projective stabilizer before filling the rest."""
from functools import lru_cache
from itertools import product
from pathlib import Path
import argparse,json

SUBSETS={
    5:(0,1,2,3),
    7:(0,1,2,3,4,5),
    11:(0,1,2,3,4,8),
    13:(0,1,2,3,7,10),
}


def prefixes(q):
    subset=SUBSETS[q]
    dual=[(1,0)]+[(-m%q,1) for m in range(q)]
    indices={x:i for i,x in enumerate(dual)}
    stabilizer=[]
    for a,b,c,d in product(range(q),repeat=4):
        if (a*d-b*c)%q==0 or next(x for x in (a,b,c,d) if x)!=1:continue
        image=[]
        for i in subset:
            u,v=dual[i]
            h=(a*u+b*v)%q;k=(c*u+d*v)%q
            inverse=pow(k or h,-1,q)
            j=indices[h*inverse%q,k*inverse%q]
            if j not in subset:break
            image.append((subset.index(j),inverse))
        else:stabilizer.append(image)
    def normalize(f):
        x0,y0=f[:2]
        out=[0,0]+[(b-y0+(i-1)*x0)%q for i,b in zip(subset[2:],f[2:])]
        scale=pow(next((b for b in out if b),1),-1,q)
        return tuple(b*scale%q for b in out)
    seen=set();rows=[]
    for rest in product(range(q),repeat=len(subset)-2):
        if next((j for j in rest if j),1)!=1:continue
        bs=(0,0)+rest
        if bs in seen:continue
        orbit=set()
        for action in stabilizer:
            image=[0]*len(bs)
            for b,(j,scale) in zip(bs,action):image[j]=scale*b%q
            orbit.add(normalize(image))
        assert bs in orbit and not seen.intersection(orbit)
        seen.update(orbit)
        weight=q*q*len(orbit)*(q-1 if any(bs) else 1)
        rows.append(dict(intercepts=bs,weight=weight))
    assert sum(r['weight'] for r in rows)==q**len(subset)
    return dict(order=q,directions=subset,stabilizer=len(stabilizer),prefixes=rows)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('order',choices=sorted(SUBSETS),type=int);p.add_argument('output',type=Path)
    a=p.parse_args();data=prefixes(a.order)
    a.output.write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='utf-8')
    print(len(data['prefixes']),'prefix orbits; projective stabilizer',data['stabilizer'])
