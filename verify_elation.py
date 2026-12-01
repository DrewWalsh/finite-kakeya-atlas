"""Check the obstruction to a type-four elation KM-arc of order 128.

The small certificate is a sum of parity equations. Each possible fiber
offset is checked directly, without constructing or reducing a matrix.
"""
from itertools import combinations
from pathlib import Path
import json


def multiply(a, b):
    result = 0
    while b:
        if b & 1:
            result ^= a
        b >>= 1
        a <<= 1
        if a & 128:
            a ^= 193  # X^7 + X^6 + 1
    return result


def add(values):
    answer = 0
    for x in values:
        answer ^= x
    return answer


MUL = [[multiply(x,y) for y in range(128)] for x in range(128)]
POWER = []
for x in range(128):
    row=[1]
    for i in range(127):
        row.append(MUL[x][row[-1]])
    POWER.append(row)


def trace(x):
    return add(POWER[x][1<<i] for i in range(7))


def plane(x,y):
    return tuple(sorted((0,x,y,x^y)))


def plane_types():
    planes={plane(x,y) for x,y in combinations(range(1,128),2)}
    assert len(planes)==2667
    def scalar_orbit(H):
        return {tuple(sorted(MUL[c][v] for v in H)) for c in range(1,128)}
    rest=planes.copy()
    reps=[]
    while rest:
        h=min(rest)
        rest.difference_update(scalar_orbit(h))
        reps.append(h)
    assert len(reps)==21
    return planes,reps,scalar_orbit


def minors(H):
    x,y=H[1:3]
    return tuple(MUL[POWER[x][1<<i]][POWER[y][1<<j]]
                 ^ MUL[POWER[x][1<<j]][POWER[y][1<<i]]
                 for i,j in combinations(range(7),2))


def verify():
    source=Path(__file__).parent/'results'/'elation-128.json'
    record=json.loads(source.read_text(encoding='utf-8'))
    assert record['order']==128 and record['modulus']==193
    planes,reps,scalar_orbit=plane_types()
    all_signatures={minors(h):h for h in planes}
    assert len(all_signatures)==len(planes)
    covered=set()
    for case in record['rows']:
        H=plane(1,case['t'])
        orbit=set()
        for i in range(7):
            conjugate=tuple(sorted(POWER[x][1<<i] for x in H))
            orbit.update(scalar_orbit(conjugate))
        assert orbit.isdisjoint(covered)
        covered.update(orbit)
        # Independently try each trace-annihilator shape against every possible infinity plane.
        hmin=minors(H)
        compatible=[]
        for L in reps:
            required=tuple(MUL[x][y] for x,y in zip(hmin,minors(L)))
            if required in all_signatures:
                compatible.append(L)
        assert len(compatible)==1 and H in scalar_orbit(compatible[0])
        C=tuple(sorted(MUL[x][x] for x in H))
        assert tuple(MUL[v][v] for v in hmin)==minors(C)
        A=[a for a in range(128) if all(trace(MUL[a][h])==0 for h in H)]
        assert len(A)==32 and A[0]==0
        terms=case['moments']
        goal=0
        base=0
        # At each of the 32 fibers the left side is a function of that fiber alone.
        # Set the first fiber to H by vertical translation.
        pieces=[[0]*128 for _ in A]
        for i,j,mask in terms:
            assert 0<=i<=127 and 0<j<127 and not i&j and j.bit_count()==3 and 0<mask<128
            target=add(POWER[v][j] for v in C) if i+j==127 else 0
            goal ^= (target&mask).bit_count() & 1
            for v in range(128):
                g=add(POWER[v^h][j] for h in H)
                for r,a in enumerate(A):
                    pieces[r][v] ^= (MUL[POWER[a][i]][g]&mask).bit_count()&1
        for r,values in enumerate(pieces):
            base ^= values[0]
            if r:
                assert len(set(values))==1,(H,A[r])
        assert base!=goal
        print('H =',H,'uses',len(terms),'field moments; parity',base,'required',goal)
    assert covered==planes
    print('All',len(covered),'binary two-dimensional elation groups covered.')


if __name__=='__main__':
    verify()
