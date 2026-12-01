"""Moment matrices for an order-three rotation of the projective line over F128."""
import json
from pathlib import Path
import argparse
import subprocess
from math import comb
from arc_pencils import PencilFilter,xor_sum


def matrices(p):
    f=p.f
    def prod(v,w):
        x,y=v;a,b=w
        yb=f.mul[y][b]
        return f.mul[x][a]^yb,f.mul[x][b]^f.mul[y][a]^yb
    def power(v,n):
        z=(1,0)
        while n:
            if n&1:z=prod(z,v)
            v=prod(v,v);n//=2
        return z
    norm=[(x,y) for x in range(128) for y in range(128) if f.mul[x][x]^f.mul[x][y]^f.mul[y][y]==1]
    assert len(norm)==129
    g=next(v for v in norm if power(v,3)!=(1,0) and power(v,43)!=(1,0))
    dirs=[power(g,i) for i in range(129)]
    assert len(set(dirs))==129
    out=[]
    for j in (3,5,9):
        exps=[2*i-(127-j) for i in range(128-j) if not i&j]
        specific=sorted(n for n in exps if n>0 and n%3==0)
        assert sorted(n for n in exps if n%3==0)==sorted(specific+[-n for n in specific])
        assert len(specific)==5
        out.append([[dirs[t*n%129][k] for t in range(43)] for n in specific for k in (0,1)])
    dlog=[-1]*16384
    exp=[]
    a=next((v,1) for v in range(1,128) if all(power((v,1),16383//r)!=(1,0) for r in (3,43,127)))
    z=(1,0)
    for i in range(16383):
        word=z[0]+128*z[1]
        assert dlog[word]<0
        dlog[word]=i
        exp.append(word)
        z=prod(z,a)
    assert z==(1,0)
    dlog[0]=32766
    exp=exp*2+[0]*(32767)
    nontrivial=[]
    for j in (5,9):
        exponents=[2*i-(127-j) for i in range(128-j) if not i&j and (2*i-(127-j))%3==1]
        assert len(exponents)==11
        nontrivial.append([[dirs[t*n%129][0]+128*dirs[t*n%129][1] for t in range(43)] for n in exponents])
    return dirs,out,dlog,exp,nontrivial

def inputs(p):
    dirs,rows,logs,exp,off=matrices(p)
    sigmas=[]
    for H in p.classes:
        b,a=p.parameters(H)
        sigmas.append(p.f.mul[p.pw[a][3]][p.f.inv[p.pw[b][2]]])
    return dict(logs=logs,exp=exp,off=off,matrices=rows,dirs=dirs,sigmas=sigmas,mul=p.f.mul,inv=[0]+p.f.inv[1:])


def normalized_weights(points,rows,f):
    """Solve ten homogeneous equations with the first coordinate prescribed as one."""
    n=len(points)-1
    m=[[row[k] for k in points[1:]]+[row[points[0]]] for row in rows]
    r=0
    for c in range(n):
        top=next((i for i in range(r,len(m)) if m[i][c]),None)
        if top is None:continue
        m[r],m[top]=m[top],m[r]
        table=f.mul[f.inv[m[r][c]]]
        m[r]=[table[x] for x in m[r]]
        for i in range(r+1,len(m)):
            t=f.mul[m[i][c]]
            m[i]=[a^t[b] for a,b in zip(m[i],m[r])]
        r+=1
    return not any(row[-1] for row in m[r:])


def check_controls(p,inp):
    # The invariant and nontrivial Fourier systems must reconstruct the rank
    # of the uncompressed 32-row binary tensor representation on all 33 directions.
    # Validate directly on a deterministic selection of rank profiles.
    import random
    def rank(matrix,mul,inv):
        basis={}
        for row in matrix:
            row=row.copy()
            for i,c in enumerate(row):
                if not c:continue
                if i not in basis:
                    basis[i]=[mul(x,inv(c)) for x in row]
                    break
                v=basis[i]
                for k in range(i,len(row)):
                    row[k]^=mul(c,v[k])
        return len(basis)
    rng=random.Random(132)
    f=p.f
    fe=lambda a,b:f.mul[a][b]
    fiv=lambda a:f.inv[a]
    ex,lg=inp['exp'],inp['logs']
    xe=lambda a,b:ex[lg[a]+lg[b]] if a and b else 0
    xiv=lambda a:ex[16383-lg[a]]
    for _ in range(90):
        indices=sorted(rng.sample(range(43),11))
        units=[inp['dirs'][x+k] for x in indices for k in (0,43,86)]
        for no,j in enumerate((5,9)):
            cap=127-j
            direct=[[f.mul[p.pw[a][i]][p.pw[b][cap-i]] for a,b in units]
                    for i in range(cap+1) if not i&j]
            part0=[[row[x] for x in indices] for row in inp['matrices'][no+1]]
            part1=[[row[x] for x in indices] for row in inp['off'][no]]
            assert rank(direct,fe,fiv)==rank(part0,fe,fiv)+2*rank(part1,xe,xiv)


def published_rotation_control():
    """An order-32 KM-arc with a published automorphism group of order 24."""
    from itertools import combinations
    p=PencilFilter(32)
    f=p.f
    terms=[(24,0),(20,0),(18,18),(12,2),(10,18),(8,11),(6,23),(4,2),(2,18),(1,6)]
    values=[xor_sum(f.mul[p.pw[2][c]][p.pw[x][k]] for k,c in terms) for x in range(32)]
    slopes={f.mul[x^y][f.inv[values[x]^values[y]]] for x,y in combinations(range(32),2) if values[x]!=values[y]}
    planes={}
    for a in sorted(set(values)):
        fiber=[i for i,x in enumerate(values) if x==a]
        assert len(fiber)==4
        planes[1,a]=frozenset(v^fiber[0] for v in fiber)
    infinity=sorted(set(range(32))-slopes)
    assert len(infinity)==4
    planes[0,1]=frozenset(v^infinity[0] for v in infinity)
    found=0
    for a in range(32):
        d=1^a
        for b in range(1,32):
            c=f.mul[f.inv[b]][1^f.mul[a][d]]
            for (x,y),H in planes.items():
                u=f.mul[a][x]^f.mul[b][y]
                v=f.mul[c][x]^f.mul[d][y]
                key=(1,f.mul[f.inv[u]][v]) if u else (0,1)
                scale=f.inv[u or v]
                if planes.get(key)!=frozenset(f.mul[scale][z] for z in H):
                    break
            else:
                found+=1
    assert found>0
    for j in (3,5,9):
        cap=31-j
        for i in range(cap+1):
            if i&j:continue
            assert not xor_sum(f.mul[f.mul[p.pw[x][i]][p.pw[y][cap-i]]][p.moment(H,j)]
                               for (x,y),H in planes.items())
    return found


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--powershell',default='pwsh')
    parser.add_argument('--save',action='store_true')
    args=parser.parse_args()
    root=Path(__file__).resolve().parent
    assert published_rotation_control()
    p=PencilFilter(128)
    inp=inputs(p)
    check_controls(p,inp)
    script="""$ErrorActionPreference='Stop'
Add-Type -Path ./ArcRotations.cs -CompilerOptions '/optimize+'
$data=[Console]::ReadLine()
[ArcRotations]::Scan($data,$false,4,33)"""
    result=subprocess.run([args.powershell,'-NoProfile','-Command',script],cwd=root,
                          input=json.dumps(inp,separators=(',',':'))+'\n',text=True,
                          stdout=subprocess.PIPE,check=True)
    row=json.loads(result.stdout)
    assert row['necklaces']==comb(43,11)//43
    assert row['representatives']==(comb(43,11)//43+comb(21,5))//14
    assert not row['bothNontrivial'] and not row['survivors']
    for mask in row['singular']:
        indices=[i for i in range(43) if mask>>i&1]
        assert any(not normalized_weights(indices,m,p.f) for m in inp['matrices'][1:])
    path=root/'results'/'rotations-128.json'
    if args.save:
        path.write_text(json.dumps(row,indent=2)+'\n',encoding='utf-8',newline='\n')
    else:
        assert row==json.loads(path.read_text(encoding='utf-8'))
    print(row['representatives'],'direction sets;',len(row['singular']),
          'exceptional normalizations independently checked')


if __name__=='__main__':
    main()
