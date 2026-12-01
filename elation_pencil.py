"""Constrain the four-secants of a KM-arc with two independent nucleus-centered elations."""
from itertools import combinations
from elation_moments import Equations, binary_field


def pencil_equations(q):
    f=binary_field(q)
    h=q.bit_length()-1
    pw=[]
    for x in range(q):
        row=[1]
        for _ in range(q-1):
            row.append(f.mul[x][row[-1]])
        pw.append(row)
    ordinary=list(range(2,q))
    special=[0,1,q]
    width=len(ordinary)+3*(h-1)
    e=Equations(width)
    for u,v in combinations(range(h),2):
        j=(1<<u)+(1<<v)
        if j!=min((j*(1<<r))%(q-1) for r in range(h)):
            continue
        i=q-1-j
        while True:
            rows=[0]*h
            def emit(column,x):
                while x:
                    b=x&-x
                    rows[b.bit_length()-1] |= 1<<column
                    x ^= b
            for col,a in enumerate(ordinary):
                emit(col,f.mul[pw[a][i]][pw[a][1<<u]^pw[a][1<<v]])
            for aix,a in enumerate(special):
                coefficient=(i+j==q-1) if a==q else pw[a][i]
                for k in range(1,h):
                    t=1<<k
                    emit(len(ordinary)+aix*(h-1)+k-1,
                         f.mul[coefficient][pw[t][1<<u]^pw[t][1<<v]])
            for k,row in enumerate(rows):
                e.add(row,0,(i,j,k))
            if not i:break
            i=(i-1)&(q-1-j)
    return e,ordinary


if __name__=='__main__':
    import argparse
    from collections import Counter
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('orders',nargs='*',type=int,default=[16,32,64,128])
    for q in parser.parse_args().orders:
        e,ordinary=pencil_equations(q)
        h=q.bit_length()-1
        free=e.n-len(e.rows)
        print(q,'vars',e.n,'rank',len(e.rows),'free',free,flush=True)
        if free<=25:
            n=len(ordinary)
            hist=Counter()
            ordinary_hist=Counter()
            for sol in e.solutions():
                total=(sol&((1<<n)-1)).bit_count()
                ordinary_hist[total]+=1
                high=sol>>n
                for _ in range(3):
                    total+=bool(high&((1<<(h-1))-1));high>>=(h-1)
                hist[total]+=1
            print('minimum ordinary',min(k for k in ordinary_hist if k),'minimum total',
                  min(k for k in hist if k),'solutions',sum(hist.values()),flush=True)
            if q==128:
                assert len(e.rows)==120 and free==24
                assert ordinary_hist[0]==hist[0]==1 and sum(hist.values())==1<<24
                assert min(k for k in ordinary_hist if k)==34 and min(k for k in hist if k)==37
