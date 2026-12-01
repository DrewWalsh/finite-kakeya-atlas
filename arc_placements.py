"""Recover and test placements of affine four-point fibers for a proposed KM-arc."""
from arc_pencils import xor_sum
from elation_moments import Equations
from itertools import combinations
from collections import Counter


class Placement:
    """Choose one coset representative per fiber and impose the three-bit moments."""
    def __init__(self,p,A,C,planes):
        self.p=p;self.A=sorted(A);self.C=C;self.planes=planes
        self.reps=[];self.bases=[]
        for H in planes:
            full=list(H);basis=[];representatives=[0]
            for v in range(1,p.q):
                if v not in full:
                    full += [a^v for a in full]
                    basis.append(v)
                    representatives += [a^v for a in representatives]
            self.reps.append(representatives);self.bases.append(basis)

    def linear(self):
        A=self.A;p=self.p; h=p.h;q=p.q;d=h-2
        e=Equations((len(A)-1)*d)
        for bits in combinations(range(h),3):
            j=sum(1<<b for b in bits)
            if j!=min((j*(1<<k))%(q-1) for k in range(h)):
                continue
            const=[];maps=[]
            for H,B in zip(self.planes,self.bases):
                c=p.moment(H,j)
                const.append(c)
                maps.append([xor_sum(p.pw[s^v][j] for s in H)^c for v in B])
            for coef,top in p.constraints(A,j):
                # p.constraints has 2^(h-3) rows for a three-bit exponent.
                target=p.moment(self.C,j) if top else 0
                rr=[0]*h
                for n,x in enumerate(coef):
                    target ^= p.f.mul[x][const[n]]
                    if n==0:continue
                    for b,y in enumerate(maps[n]):
                        word=p.f.mul[x][y]
                        column=1<<((n-1)*d+b)
                        while word:
                            low=word&-word
                            rr[low.bit_length()-1] |= column
                            word ^= low
                for bi,row in enumerate(rr):e.add(row,target>>bi&1,(j,top,bi))
                if e.inconsistent:return e
        return e

    def values(self,sol):
        d=self.p.h-2
        return [0]+[r[sol>>((n-1)*d)&((1<<d)-1)] for n,r in enumerate(self.reps) if n]

    def check(self,ys):
        p=self.p
        for m in range(p.q):
            counts=Counter(p.f.mul[m][a]^b^v for a,b,H in zip(self.A,ys,self.planes) for v in H)
            if any(n!=(1 if m in self.C else 2) for n in counts.values()):
                return False
        return True
