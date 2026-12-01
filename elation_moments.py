"""Moment equations for elation KM-arcs of type four over binary fields."""
from collections import Counter
from functools import lru_cache
from itertools import combinations
from constructions import Field


@lru_cache(maxsize=4)
def binary_field(q):
    return Field(q)


def span(basis):
    values = [0]
    for v in basis:
        values += [x^v for x in values]
    return values


def plane_representatives(f):
    """Two-dimensional binary subspaces up to field scalars and Frobenius."""
    q = f.q
    seen,result=set(),[]
    for t in range(2,q):
        if t in seen:
            continue
        result.append(t)
        for a,b in ((a,b) for a in (1,t,1^t) for b in (1,t,1^t) if a!=b):
            ratio=f.mul[b][f.inv[a]]
            for _ in range(q.bit_length()-1):
                seen.add(ratio)
                ratio=f.mul[ratio][ratio]
    assert seen==set(range(2,q))
    return result


class Equations:
    def __init__(self,n):
        self.n=n
        self.rows={}
        self.inconsistent=False
        self.tags=[]
        self.proofs={}
        self.contradiction=0

    def add(self,row,value,tag):
        proof=1<<len(self.tags)
        self.tags.append(tag)
        while row:
            j=row.bit_length()-1
            if j not in self.rows:
                self.rows[j]=row,value
                self.proofs[j]=proof
                return
            other,bit=self.rows[j]
            row ^= other
            value ^= bit
            proof ^= self.proofs[j]
        if value:
            self.inconsistent=True
            if not self.contradiction or proof.bit_count()<self.contradiction.bit_count():
                self.contradiction=proof

    def solutions(self):
        if self.inconsistent:
            return
        free=[j for j in range(self.n) if j not in self.rows]
        def lift(mask,inhomogeneous):
            result=mask
            for k in sorted(self.rows):
                row,bit=self.rows[k]
                if ((row&result).bit_count()&1)^(bit and inhomogeneous):
                    result |= 1<<k
            return result
        fixed=lift(0,True)
        generators=[lift(1<<j,False) for j in free]
        yield fixed
        for n in range(1,1<<len(free)):
            fixed ^= generators[(n&-n).bit_length()-1]
            yield fixed


class Elation:
    def __init__(self,q,t):
        self.f=f=binary_field(q)
        self.q=q
        self.h=h=q.bit_length()-1
        self.H=H=[0,1,t,1^t]
        self.C=C=[f.mul[x][x] for x in H]
        pw=[]
        for x in range(q):
            a=1;row=[a]
            for _ in range(q-1):
                a=f.mul[a][x]
                row.append(a)
            pw.append(row)
        self.pw=pw
        def trace(x):
            v=0
            for j in range(h):
                v ^= pw[x][1<<j]
            return v
        self.A=A=[a for a in range(q) if all(trace(f.mul[u][a])==0 for u in H)]
        assert len(A)==q//4
        full=H[:];B=[]
        for x in range(1,q):
            if x not in full:
                B.append(x)
                full += [v^x for v in full]
        self.complement=B
        self.reps=span(B)
        self.quot=[0]*q
        for i,z in enumerate(self.reps):
            for shift in H:
                self.quot[z^shift]=i

    def linear(self):
        q,h,A,H,C,pw=self.q,self.h,self.A,self.H,self.C,self.pw
        B=self.complement
        e=Equations((len(A)-1)*len(B))
        for bits in combinations(range(h),3):
            j=sum(1<<b for b in bits)
            # Other cyclic bit rotations are Frobenius conjugates.
            if j!=min((j*(1<<v))%(q-1) for v in range(h)):
                continue
            def moment(y):
                v=0
                for u in H:
                    v ^= pw[y^u][j]
                return v
            const=moment(0)
            linear=[moment(b)^const for b in B]
            i=q-1-j
            while True:
                target=0
                if i+j==q-1:
                    for c in C:
                        target ^= pw[c][j]
                rows=[0]*h
                for aix,a in enumerate(A):
                    scalar=pw[a][i]
                    target ^= self.f.mul[scalar][const]
                    if aix==0:
                        continue
                    for k,value in enumerate(linear):
                        v=self.f.mul[scalar][value]
                        bit=1<<((aix-1)*len(B)+k)
                        while v:
                            u=v&-v
                            rows[u.bit_length()-1] |= bit
                            v ^= u
                for k,row in enumerate(rows):
                    e.add(row,target>>k&1,(i,j,k))
                if not i:
                    break
                i=(i-1)&(q-1-j)
        return e

    def decode(self,mask):
        n=len(self.complement)
        return [0]+[self.reps[(mask>>(i*n))&((1<<n)-1)] for i in range(len(self.A)-1)]

    def check(self,values):
        """Intersect every transverse line with the candidate in coset coordinates."""
        for m in range(self.q):
            counts=Counter(self.quot[self.f.mul[m][a]^v] for a,v in zip(self.A,values))
            wanted=1 if m in self.C else 2
            if any(v!=wanted for v in counts.values()):
                return False
        return True


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('q',type=int)
    p.add_argument('--certificates',action='store_true')
    p.add_argument('--check-up-to',type=int,default=16)
    args=p.parse_args()
    summary=[]
    for t in plane_representatives(binary_field(args.q)):
        s=Elation(args.q,t)
        eq=s.linear()
        n=eq.n-len(eq.rows)
        print(args.q,t,eq.n,len(eq.rows),'free',n,'inconsistent',eq.inconsistent,flush=True)
        if eq.contradiction:
            masks={}
            for k,(i,j,bit) in enumerate(eq.tags):
                if eq.contradiction>>k&1:
                    masks[i,j]=masks.get((i,j),0)^(1<<bit)
            summary.append(dict(t=t,rank=len(eq.rows),moments=[[i,j,m] for (i,j),m in sorted(masks.items()) if m]))
            print('contradiction uses',len(masks),'field coefficients',flush=True)
        if not eq.inconsistent and n<=args.check_up_to:
            count=0
            for mask in eq.solutions():
                vals=s.decode(mask)
                if s.check(vals):
                    count+=1
                    if count==1:print('witness',s.A,vals,flush=True)
            print('total',count,flush=True)

    if args.certificates:
        import json
        print(json.dumps(summary,separators=(',',':')))
