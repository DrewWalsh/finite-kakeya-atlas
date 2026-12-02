"""Filter sparse associated polynomials by moment equations and collect the slope checks."""
import argparse
import hashlib
import json
from collections import Counter
from itertools import product
from pathlib import Path

from quadratic_arcs import LOG

P = 127
MASKS = sorted((j for j in range(1,P) if j.bit_count() >= 2
                and j == min(j * (1 << k) % P for k in range(7))), key=lambda j: (j.bit_count(),j))


def coefficients(support, j, parameters):
    """Expand f^j in logarithmic parameters. Equal monomials cancel in characteristic two."""
    factors = [[(p*d, tuple(p*t % P for t in v)) for d,v in zip(support,parameters)]
               for p in (1 << i for i in range(7) if j >> i & 1)]
    rows = {}
    for terms in product(*factors):
        e = 1 + (sum(d for d,_ in terms)-1) % P
        if e == j or e & j != j:
            continue
        monomial = tuple(sum(col) % P for col in zip(*(v for _,v in terms)))
        rows.setdefault(e,set()).symmetric_difference_update([monomial])
    return [p for p in rows.values() if p]


def kernel(rows, n):
    a = [[x % P for x in row] for row in rows]
    pivots = []
    for k in range(n):
        pos = len(pivots)
        pivot = next((j for j in range(pos,len(a)) if a[j][k]),None)
        if pivot is None:
            continue
        a[pos],a[pivot] = a[pivot],a[pos]
        inverse = pow(a[pos][k],-1,P)
        a[pos] = [b*inverse % P for b in a[pos]]
        for j,row in enumerate(a):
            if j != pos and row[k]:
                a[j] = [(x-row[k]*y) % P for x,y in zip(row,a[pos])]
        pivots.append(k)
    free = [k for k in range(n) if k not in pivots]
    return [tuple((int(j==k) if j in free else -a[pivots.index(j)][k]) % P for k in free) for j in range(n)]


def coefficient_family(support):
    n = max(0,len(support)-2)
    terms = [tuple(int(i == j+2) for j in range(n)) for i in range(len(support))]
    for weight in range(2,7):
        while True:
            rows = set()
            for j in MASKS:
                if j.bit_count() > weight:
                    break
                for poly in coefficients(support,j,terms):
                    if len(poly) == 1:
                        return None
                    if len(poly) == 2:
                        v,u = poly
                        rows.add(tuple((x-y) % P for x,y in zip(v,u)))
            if not rows:
                break
            t = kernel(sorted(rows),len(terms[0]))
            terms = [tuple(sum(x*r[j] for x,r in zip(v,t)) % P for j in range(len(t[0]))) for v in terms]
        top = max(support)
        step = top & -top
        translates = top in (76,112) and top-step in support and all(e % step == 0 for e in support)
        if len(terms[0]) <= 2 or (weight >= 3 and (len(terms[0]) == 3 or translates)):
            break
    return terms


def read(p):
    return json.loads(Path(p).read_text(encoding='utf-8-sig'))


def prepare(inputs, folder):
    scans = [read(p) for p in inputs]
    supports = sorted({tuple(s) for scan in scans for s in scan['kept']})
    numeric, translated, rejected = [], [], 0
    for es in supports:
        if all(e.bit_count() <= 2 for e in es):
            continue
        p = coefficient_family(es)
        if p is None:
            rejected += 1
        elif len(p[0]) <= 3:
            numeric.append(dict(exponents=es,parameters=p))
        else:
            translated.append(es)
    for es in translated:
        # In g(x^step), translate g to kill its next-to-leading coefficient.
        top = max(es)
        step = top & -top
        target = top - step
        assert top in (76,112) and target in es and all(e % step == 0 for e in es)
        # Translation preserves the top term, produces only multiples of step,
        # and leaves at most top/step-1 nonconstant terms after the cancellation.
        assert any(a['maxDegree'] >= top and a['maxTerms'] >= top//step-1 for a in scans)
        assert all(target in other for other in translated if max(other)==top)
    info = [dict(maxDegree=a['maxDegree'],maxTerms=a['maxTerms'],branches=a['nodes'],
                 counts=dict(sorted(Counter(map(len,a['kept'])).items())),
                 supportSHA256=hashlib.sha256(json.dumps(sorted(a['kept']),separators=(',',':')).encode()).hexdigest())
            for a in scans]
    meta = dict(scans=info, distinctSupports=len(supports), priorQuadratic=sum(all(e.bit_count()<=2 for e in es) for es in supports),
                rejectedByMoments=rejected, translations=translated, numericalFamilies=len(numeric))
    folder.mkdir(parents=True,exist_ok=True)
    (folder/'families.json').write_text(json.dumps(numeric,separators=(',',':')),encoding='utf-8')
    (folder/'metadata.json').write_text(json.dumps(meta),encoding='utf-8')
    classes = read(Path(__file__).parent/'results/quadratic-classes-128.json')['classes']
    for kind in (8,16,32):
        controls = [dict(exponents=[e for e,v in c['polynomial']], parameters=[[] for _ in c['polynomial']],
                         offsets=[LOG[v] for _,v in c['polynomial']]) for c in classes if c['type']==kind]
        (folder/f'control-{kind}.json').write_text(json.dumps(controls),encoding='utf-8')


def collect(folder, output):
    meta = read(folder/'metadata.json')
    families, rows = read(folder/'families.json'),read(folder/'tested.json')
    assert len(families)==len(rows)==meta['numericalFamilies']
    for family,row in zip(families,rows):
        assert family['exponents']==row['degrees'] and row['count']==127**len(family['parameters'][0])
    meta['assignments'] = sum(r['count'] for r in rows)
    meta['validAtOrigin'] = sum(r['origins'] for r in rows)
    meta['validGraphs'] = sum(len(r['matches']) for r in rows)
    assert meta['validGraphs'] == 0
    controls = {}
    for kind in (8,16,32):
        results = read(folder/f'tested-{kind}.json')
        assert len(results)==len(read(folder/f'control-{kind}.json'))
        assert all(x['matches']==[[]] for x in results)
        controls[kind] = len(results)
    meta['positiveControls'] = controls
    output.write_text(json.dumps(meta,indent=2)+'\n',encoding='utf-8',newline='\n')
    print(meta['assignments'],'assignments;',meta['validAtOrigin'],'pass the origin;',meta['validGraphs'],'graphs')


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest='action',required=True)
    a = sub.add_parser('prepare'); a.add_argument('folder',type=Path); a.add_argument('inputs',nargs='+',type=Path)
    a = sub.add_parser('collect'); a.add_argument('folder',type=Path); a.add_argument('output',type=Path)
    args = ap.parse_args()
    if args.action=='prepare':
        prepare(args.inputs,args.folder)
    else:
        collect(args.folder,args.output)
