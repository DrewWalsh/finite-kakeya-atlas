"""Independently check the hole-set certificates and positive binary 3-club coordinates."""
from collections import Counter
from itertools import permutations, product
import json
from pathlib import Path

from linear_arcs import subspaces
from verify_quadratic import powers


def check_order(h, record):
    q = 1 << h
    m, p = powers(q, record['modulus'])
    inverse = [row[q-2] for row in p]
    expected = {s for s in subspaces(h,3) if 1 in s}
    for case in record['cases']:
        space = case['space']
        orbit = {tuple(sorted(m[p[y][1<<j]][inverse[p[x][1<<j]]] for y in space))
                 for j in range(h) for x in space if x}
        assert len(orbit) == case['orbit'] and orbit <= expected
        expected -= orbit
        translated = {1 ^ inverse[v] for v in space if v}
        scale = inverse[min(translated - {0})]
        holes = sorted(m[v][scale] for v in translated)
        keep = case['keep']
        fixed = dict(zip((i for i in range(h) if i not in keep),case['killed']))
        assert set(fixed.values()) <= set(holes) and len(set(fixed.values())) == len(fixed)
        free = [keep[i] for i in case['pair']]
        varying = [i for i in keep if i not in free]
        poly = case['rayleigh']
        def model(values):
            coefficients = dict(zip(varying,values))
            for i,c in fixed.items():
                coefficients[i] = p[c][1 << i]
            table = []
            for s,t in product(range(2),repeat=2):
                coefficients[free[0]],coefficients[free[1]] = s,t
                value = 1
                for c in holes:
                    term = 1
                    for i in range(h):
                        term = m[term][coefficients[i] ^ p[c][1 << i]]
                    value ^= term
                table.append(value)
            return m[table[0]][table[3]] ^ m[table[1]][table[2]]
        def evaluate(values):
            x = values[0]
            y = values[-1] if len(values)>1 else 1
            value = 0
            for idx,v in enumerate(poly):
                value ^= m[v][m[p[x][idx%3]][p[y][idx//3]]]
            return value
        # Degree at most two in each variable makes this grid unisolvent.
        for values in product((0,1,2), repeat=len(varying)):
            assert model(values) == evaluate(values)
        if len(varying)==1:
            assert poly[2] and all(evaluate((x,)) for x in range(q))
            continue
        # Fix x=0 and x=1. Recover every possible bilinear pair by interpolation.
        # This check compares their product at x=2 rather than the leading coefficients.
        slices = []
        for x in (0,1):
            coeff = [poly[3*i] if x==0 else (poly[3*i]^poly[3*i+1]^poly[3*i+2]) for i in range(3)]
            roots = [z for z in range(q) if evaluate((x,z))==0]
            assert coeff[2] and len(roots) in (1,2)
            if len(roots)==1:
                roots += roots
            slices.append((set(permutations(roots)),coeff[2]))
        (first,a),(second,b) = slices
        for (l0,r0),(l1,r1),k in product(first,second,range(1,q)):
            b2 = m[b][inverse[k]]
            def predicted(y):
                left = m[3][y ^ l0] ^ m[2][m[k][y ^ l1]]
                right = m[3][m[a][y ^ r0]] ^ m[2][m[b2][y ^ r1]]
                return m[left][right]
            assert any(predicted(y)!=evaluate((2,y)) for y in (0,1,2))
    assert not expected


def point_sets(record):
    q = record['q']
    mul,pw = powers(q,record['fieldPolynomial'])
    holes = []
    for case in record['classes']:
        f = [0]
        for v in case['images']:
            f += [x ^ v for x in f]
        slopes = Counter(mul[f[x]][pw[x][q-2]] for x in range(1,q))
        assert Counter(slopes.values())=={7:1,1:q-8}
        # Move the heavy slope zero to infinity by inversion. The old infinity becomes zero.
        missed = {0} | {pw[c][q-2] for c in range(1,q) if c not in slopes}
        assert len(missed)==8 and all((a^b) in missed for a,b in product(missed,repeat=2))
        holes.append(missed)
    if q == 64:
        assert all(all(pw[x][8]==x for x in s) for s in holes)
    return holes


if __name__ == '__main__':
    report=json.loads(Path('results/binary-three-clubs.json').read_text(encoding='utf-8'))
    for row in report['small']:
        point_sets(row)
        print('Order',row['q'],len(row['classes']),'coordinate representatives verified')
    for h,rec in report['exclusions'].items():
        check_order(int(h),rec)
        print('Degree',h,len(rec['cases']),'hole-set certificates verified')
