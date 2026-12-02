"""Check the complete list of witnessed, excluded and undecided sizes at orders 16, 17, 19."""
from math import comb
from pathlib import Path
import argparse
import json
from constructions import Field
from direction_sets import representatives

ROOT = Path(__file__).resolve().parent / 'results'


def load(q, prefix):
    return json.loads((ROOT / f'{prefix}-{q}.json').read_text(encoding='utf-8-sig'))


def totals(search):
    return [sum(row['counts'][i] for row in search['rows']) for i in range(search['limit']+1)]


def possible_low(q, delta, searches):
    if delta < 0:
        return False
    # The weighted twenty-vertex theorem guarantees ten lines in general position.
    minimum = 10 if q == 19 and delta <= 20 else 2
    for k in range(minimum, q+2):
        if 2*(q+1-k) - k//2 > delta:
            continue
        if any(
            delta <= s['limit']
            and (k == s['size'] if s['maximum_only'] else k >= s['size'])
            and not s['totals'][delta]
            for s in searches
        ):
            continue
        return True
    return False


def possible_high(q, size, searches):
    empty = q*q-size
    fixed = {
        0: {0}, 1: {0}, 2: {0},
        3: {0,1,3} if q%2 == 0 else {0,1,2},
        4: set(range(6 if q%3 == 0 else 5)),
    }
    for maximum in range(2, q+2):
        k = q+1-maximum
        if empty < k*(q-k) or maximum*empty < q*k or empty > k*q-comb(k+1,2):
            continue
        d = q*q-k*q+k*k-size
        if k in fixed and d not in fixed[k]:
            continue
        if any(s['size'] == maximum and 0 <= d <= s['limit'] and not s['totals'][d]
               for s in searches):
            continue
        return True
    return False


def verify(q):
    f = Field(q)
    census = load(q,'existence')
    evidence = load(q,'exclusions')
    assert census['order'] == evidence['order'] == q
    known = {}
    for row in census['results']:
        n, bs = row['size'], row['intercepts']
        assert n not in known and len(bs) == q+1 and all(0 <= b < q for b in bs)
        assert len(f.union(bs)) == n, (q,n)
        known[n] = bs
    for search in evidence['marked_arcs'] + evidence['largest_pencils']:
        assert [r['directions'] for r in search['rows']] == representatives(f,search['size'])
        assert all(len(r['counts']) == search['limit']+1 and all(isinstance(n,int) and n>=0 for n in r['counts'])
                   for r in search['rows'])
        search['totals'] = totals(search)
    undecided = []
    for n in range(q*q+1):
        allowed = possible_low(q, n-q*(q+1)//2, evidence['marked_arcs']) and possible_high(q,n,evidence['largest_pencils'])
        if n in known:
            assert allowed, (q,n,'witness contradicts an exclusion')
        elif allowed:
            undecided.append(n)
    assert undecided == census['undecided'], (q,undecided)
    return len(known), undecided


def compare(q, kind, cap, limit, files):
    """Compare fresh native search output with every stored row in the requested run."""
    evidence = load(q,'exclusions')
    searches = evidence['largest_pencils'] if kind == 'pencil' else evidence['marked_arcs']
    stored = next(s for s in searches if s['size']==cap and (s['limit']==limit or kind=='arc' and s['limit']>=limit)
                  and (kind=='pencil' or s['maximum_only']==(kind=='maximum')))
    rows = []
    for file in files:
        fresh = json.loads(Path(file).read_text(encoding='utf-8-sig'))
        assert fresh['order']==q
        assert fresh.get('budget',fresh.get('limitDelta'))==limit
        if kind!='pencil':
            assert fresh.get('maximumOnly',False)==(kind=='maximum')
        for row in fresh['rows']:
            assert row.get('complete',True)
            rows.append(dict(directions=row.get('marked',row.get('centers')), counts=row['counts']))
    expected = [dict(directions=r['directions'],counts=r['counts'][:limit+1]) for r in stored['rows']]
    assert sorted(rows,key=lambda r:r['directions']) == expected
    print(q,kind,cap,'verified against',len(rows),'direction classes')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--compare',nargs=4,metavar=('ORDER','KIND','MARKED','LIMIT'))
    parser.add_argument('files',nargs='*')
    args = parser.parse_args()
    if args.compare:
        q,kind,k,d = args.compare
        compare(int(q),kind,int(k),int(d),args.files)
    else:
        from twenty_arc_bound import verify as verify_twenty_vertex_theorem
        verify_twenty_vertex_theorem()
        for q in (16,17,19):
            n, undecided = verify(q)
            print(q, 'witnessed:', n, 'undecided:', undecided)
