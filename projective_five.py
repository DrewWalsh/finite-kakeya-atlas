"""Test projected collisions when a five-point line is put at infinity."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import argparse
import json

from odd_non_hitting import OddPlane


def pencils(q):
    # The first pair of clique points is horizontal. In the reciprocal
    # slope coordinate (y=0 is infinity) its stabilizer acts affinely.
    reps=set()
    for a,b in combinations(range(2,q),2):
        four=(0,1,a,b)
        image=min(tuple(sorted((x-u)*pow(v-u,-1,q)%q for x in four))
                  for u in four for v in four if u!=v)
        reps.add(image)
    return sorted(reps)


def explore(q, target):
    # Use the reciprocal slope (dx/dy), with q representing horizontals.
    r=q-4
    budget=target-4*r
    minimum=r-budget
    if minimum<2: raise ValueError('At least two clique points are needed for normalization')
    n=q*q
    xs=[p//q for p in range(n)]
    ys=[p%q for p in range(n)]
    slope=[[q if ys[p]==ys[z] else (xs[p]-xs[z])*pow(ys[p]-ys[z],-1,q)%q
            for z in range(n)] for p in range(n)]
    index=[[(ys[p] if m==q else (xs[p]-m*ys[p])%q)+(m*q)
            for p in range(n)] for m in range(q+1)]
    rows=[]
    example=None
    for four in pencils(q):
        good={q,*four}
        def line(p,z):
            m=slope[p][z]
            return index[m][p]
        admissible=[set(z for z in range(n) if z!=p and slope[p][z] in good) for p in range(n)]
        a,b=0,q
        accepted=examined=leaves=0
        def extend_clique(A, choices, sizes):
            nonlocal accepted,examined,leaves,example
            if len(A)+len(choices)<minimum:return
            if len(A)>=minimum:
                examined+=1
                need=r-len(A)
                # A is assumed maximal inside the sought finite set.
                # Every outsider must have at least one bad direction to A.
                candidates=[]
                for p in range(n):
                    if p in A:continue
                    joins={line(p,z) for z in A}
                    if any(sizes.get(i,0)>=4 for i in joins if i//q in good):continue
                    bad={i for i in joins if i//q not in good}
                    if 0<len(bad)<=budget-need+1:
                        candidates.append((len(bad),p))
                candidates.sort()
                if len(candidates)>=need and sum(v for v,_ in candidates[:need])<=budget:
                    accepted+=1
                    def finish(selected, start, left, cost, loads):
                        nonlocal leaves,example
                        if left==0:
                            if cost==budget:
                                leaves+=1
                                if example is None: example=(four,selected)
                            return
                        for k in range(start,len(candidates)-left+1):
                            if cost+sum(v for v,_ in candidates[k:k+left])>budget:break
                            p=candidates[k][1]
                            lines={line(z,p) for z in selected}
                            # A direction in good already carries its infinity mark.
                            if any(loads[i]>= (4 if i//q in good else 5) for i in lines):continue
                            delta=sum(i//q not in good for i in lines)
                            if cost+delta+left-1>budget:continue
                            new=loads.copy()
                            for m in range(q+1):new[index[m][p]]+=1
                            finish(selected+[p],k+1,left-1,cost+delta,new)
                    loads=Counter(index[m][p] for p in A for m in range(q+1))
                    finish(A,0,need,0,loads)
            if len(A)>=r:return
            for j,p in enumerate(choices):
                ids={line(p,z) for z in A}
                if any(sizes.get(i,0)>=4 for i in ids):continue
                new=sizes.copy()
                for i in ids:new[i]=new.get(i,1)+1
                later=[z for z in choices[j+1:] if z in admissible[p]]
                extend_clique(A+[p],later,new)
        candidates=sorted(admissible[a] & admissible[b])
        extend_clique([a,b],candidates,{line(a,b):2})
        rows.append(dict(pencil=four,cliques=examined,admitted=accepted,leaves=leaves))
    result=dict(q=q,missed=target,budget=budget,minimumClique=minimum,rows=rows)
    if example:
        four, selected=example
        coords=[(1,xs[p],ys[p]) for p in selected]
        coords.extend((0,m,1) if m!=0 else (0,0,1) for m in four)
        coords.append((0,1,0))
        g=OddPlane(q)
        def normalize(v):
            scalar=pow(next(x for x in v if x),-1,q)
            return tuple(scalar*x%q for x in v)
        coords=list(map(normalize,coords))
        assert g.deficit([g.index[v] for v in coords])==q*(q-1)//2-target
        result['example']=coords
    return result


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('q',type=int)
    ap.add_argument('targets',nargs='+',type=int)
    ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args()
    results=[]
    for v in args.targets:
        rec=explore(args.q,v)
        print(args.q,v,len(rec['rows']),sum(r['cliques'] for r in rec['rows']),
              sum(r['admitted'] for r in rec['rows']),sum(r['leaves'] for r in rec['rows']),flush=True)
        results.append(rec)
        args.output.write_text(json.dumps(results,separators=(',',':'))+'\n',encoding='utf-8')
