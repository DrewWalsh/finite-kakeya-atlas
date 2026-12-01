"""Recover possible four-point fibers of a KM-arc from its four-secant directions."""
from itertools import combinations, product
from elation_moments import binary_field
from even_witnesses import km_graph


def xor_sum(values):
    r=0
    for x in values:
        r ^= x
    return r


class PencilFilter:
    def __init__(self,q):
        f=self.f=binary_field(q)
        self.q=q
        h=self.h=q.bit_length()-1
        self.pw=[]
        for x in range(q):
            row=[1]
            for i in range(q-1):
                row.append(f.mul[x][row[-1]])
            self.pw.append(row)
        self.planes={}
        allplanes={tuple(sorted((0,x,y,x^y))) for x,y in combinations(range(1,q),2)}
        classes=[]
        rest=allplanes.copy()
        while rest:
            H=min(rest)
            classes.append(H)
            rest.difference_update(tuple(sorted(f.mul[t][v] for v in H)) for t in range(1,q))
        self.classes=classes
        for H in allplanes:
            b,a=self.parameters(H)
            assert (b,a) not in self.planes
            self.planes[b,a]=H

    def parameters(self,H):
        a,b=H[1:3]
        f=self.f
        beta=f.mul[f.mul[a][b]][a^b]
        alpha=f.mul[a][a]^f.mul[a][b]^f.mul[b][b]
        return beta,alpha

    def moment(self,H,j):
        return xor_sum(self.pw[v][j] for v in H)

    def constraints(self,A,j):
        cap=self.q-1-j
        return [([self.pw[a][i] for a in A],int(i==cap)) for i in range(cap+1) if i&j==0]

    def weights(self,A,j):
        """Return inconsistency, or one normalized solution and its kernel dimension."""
        n=len(A)
        rows=[row+[target] for row,target in self.constraints(A,j)]
        pivot=[]
        r=0;f=self.f
        for c in range(n):
            v=next((i for i in range(r,n) if rows[i][c]),None)
            if v is None:
                continue
            rows[r],rows[v]=rows[v],rows[r]
            lead=rows[r]
            table=f.mul[f.inv[lead[c]]]
            lead=rows[r]=[table[x] for x in lead]
            for i in range(r+1,n):
                old=rows[i];factor=old[c]
                if factor:
                    t=f.mul[factor]
                    rows[i]=[a^t[b] for a,b in zip(old,lead)]
            pivot.append(c);r+=1
        free=[j for j in range(n) if j not in pivot]
        def solve(values,inhomogeneous):
            a=[0]*n
            for idx,entry in zip(free,values):a[idx]=entry
            for i in reversed(range(r)):
                row=rows[i]
                a[pivot[i]]=(row[-1] if inhomogeneous else 0)^xor_sum(
                    f.mul[row[j]][a[j]] for j in range(pivot[i]+1,n) if a[j])
            return a
        consistent=not any(row[-1] for row in rows[r:])
        base=solve([0]*len(free),True) if consistent else None
        kernel=[solve([int(j==i) for j in range(len(free))],False) for i in range(len(free))]
        return base,free,kernel


    def run(self,A,classes=None):
        """List each possible infinity plane and the unique fiber planes for its weights."""
        A=sorted(A);q=self.q;f=self.f
        assert len(A)==len(set(A))==q//4
        p1,free,_=self.weights(A,3)
        assert not free and p1 and all(p1)
        exponents=[5]
        if self.h%2 and self.h>=7:
            exponents.append(9)
        systems=[(j,self.weights(A,j)) for j in exponents]
        j,(base,free,kernel)=min(systems,key=lambda r:len(r[1][1]))
        by_symbol={(b,self.moment(H,j)):H for (b,alpha),H in self.planes.items()}
        assert len(by_symbol)==len(self.planes)
        groups={}
        for (b,sym),H in by_symbol.items():groups.setdefault(b,[]).append(sym)
        output=[]
        for C in self.classes if classes is None else classes:
            beta,_=self.parameters(C)
            target=self.moment(C,j)
            if base is None and target:
                continue
            betas=[f.mul[beta][x] for x in p1]
            fixed=[f.mul[target][x] for x in base] if base is not None else [0]*len(A)
            for selected in product(*(groups[betas[i]] for i in free)):
                weights=fixed[:]
                for vector,coefficient in zip(kernel,selected):
                    term=f.mul[coefficient]
                    weights=[a^term[b] for a,b in zip(weights,vector)]
                hs=[by_symbol.get(pair) for pair in zip(betas,weights)]
                if any(H is None for H in hs):
                    continue
                valid=True
                for gap in range(2,self.h//2+1):
                    other=1+(1<<gap)
                    if other==j:
                        continue
                    goal=self.moment(C,other)
                    vals=[self.moment(H,other) for H in hs]
                    for coeffs,top in self.constraints(A,other):
                        if xor_sum(f.mul[a][b] for a,b in zip(coeffs,vals))!=(goal if top else 0):
                            valid=False
                            break
                    if not valid:break
                if valid:output.append((C,hs))
        return output



def published(p):
    f=p.f;q=p.q
    ys,C=km_graph(f)
    A=sorted(set(ys))
    fields=[tuple(sorted(z^ys.index(a) for z,v in enumerate(ys) if v==a)) for a in A]
    origin=C[0];C=tuple(sorted(x^origin for x in C))
    return A,C,fields


def subspaces(q,d):
    spaces={(0,)}
    for dim in range(d):
        gauss=set()
        for S in spaces:
            for x in range(1,q):
                if x not in S:
                    gauss.add(tuple(sorted(S+tuple(x^v for v in S))))
        spaces=gauss
    return spaces


def period_pencils(p,dim):
    q=p.q
    all_spaces=subspaces(q,dim)
    while all_spaces:
        U=min(all_spaces)
        for k in range(p.h):
            frob=[p.pw[v][1<<k] for v in U]
            all_spaces.difference_update(tuple(sorted(p.f.mul[g][v] for v in frob)) for g in range(1,q))
        cosets={min(x^v for v in U) for x in range(q)}
        reps=sorted(cosets)
        needed=q//(4*len(U))
        num=0
        for rest in combinations(reps[1:],needed-1):
            points=(0,)+rest
            images=[tuple(sorted(x^c for x in points)) for c in points]
            if points!=min(images) or len(set(images))!=needed:
                continue
            A=sorted(x^v for x in points for v in U)
            num+=1
            yield U,A


if __name__=='__main__':
    for q in (32,64):
        p=PencilFilter(q)
        A,C,expected=published(p)
        cases=p.run(A,[C])
        assert any(planes==expected for _,planes in cases)
        print(q,'published fiber planes recovered')
