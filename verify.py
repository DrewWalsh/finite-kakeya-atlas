"""Verify witnesses and the first three exact incidence moments of a finite-plane census."""
import argparse
import json
from constructions import Field
from math import comb
from pathlib import Path


def verify(path):
    dataset=json.loads(path.read_text(encoding='utf-8-sig'))
    q=dataset['order']
    rows=dataset['results']
    sizes=[row['size'] for row in rows]
    if sizes!=sorted(set(sizes)):raise ValueError('size rows must be unique and sorted')
    field=Field(q)
    for row in rows:
        bs=row['intercepts']
        if len(bs)!=q+1 or any(type(b) is not int or not 0<=b<q for b in bs):
            raise ValueError('invalid intercept tuple')
        points=field.union(bs)
        if len(points)!=row['size'] or row['presentations']<=0:
            raise ValueError('incorrect witness or frequency')
    p=q*q
    total=q**(q+1)
    avoid=(q-1)**(q+1)
    avoid2=(q-1)*(q-2)**q
    cols=q*(q+1)*comb(q,3)
    triples=comb(p,3)
    three=triples*(total-3*avoid+3*avoid2)
    three-=cols*(q-1)*(q-3)**q+(triples-cols)*(q-2)**3*(q-3)**(q-2)
    expected=[total,p*(total-avoid),comb(p,2)*(total-2*avoid+avoid2),three]
    actual=[sum(comb(row['size'],k)*row['presentations'] for row in rows) for k in range(4)]
    if actual!=expected:raise ValueError(f'moments disagree: {actual} versus {expected}')
    return q,total,sizes


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('files',nargs='*',type=Path)
    a=p.parse_args()
    for name in a.files or sorted(Path(__file__).with_name('results').glob('order-*.json')):
        q,total,sizes=verify(name)
        print(f'Order {q}: {len(sizes)} attainable sizes, {total:,} line choices, all witnesses and four moments verified.')
        print(' '.join(map(str,sizes)))
