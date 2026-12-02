"""Prepare the normalized three-nucleus search, or independently check its representatives."""
import argparse
import json
from pathlib import Path

from odd_non_hitting import OddPlane


def prepare(q):
    plane = OddPlane(q)
    f = plane.f
    axes = [plane.index[p] for p in ((1, 0, 0), (0, 1, 0), (0, 0, 1))]
    rows = []
    for x in range(2, q):
        row = []
        for y in range(2, q):
            slope = f.mul[y][f.inv[x]]
            if slope != f.neg[1]:
                row.append([y, slope, plane.index[(1,x,y)]])
        rows.append(row)
    conic = [f.add[f.add[f.mul[w][x]][f.mul[w][y]]][f.neg[f.mul[x][y]]] == 0
             for w, x, y in plane.points]
    return dict(q=q, lines=plane.lines, rows=rows, axes=axes, conic=conic)


def verify(record):
    q = record['q']
    g = OddPlane(q)
    ceiling = q * (q-1) // 2
    for entry in record['cases']:
        pts = set(entry['example'])
        assert len(pts) == q+1
        hits = [len(pts.intersection(line)) for line in g.lines]
        nuclei = sum(max(hits[i] for i in g.pencils[p]) <= 2 for p in pts)
        assert (nuclei, ceiling-hits.count(0)) == (entry['nuclei'],entry['deficit'])
    assert sum(e['count'] for e in record['cases']) == record['sets']
    assert sum(e['count'] for e in record['cases'] if e['deficit']==0)==1
    print(q, record['sets'], 'normalized sets;', len(record['cases']), 'checked classes of counts')


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    sub=ap.add_subparsers(dest='mode',required=True)
    a=sub.add_parser('prepare')
    a.add_argument('order',type=int);a.add_argument('output',type=Path)
    a=sub.add_parser('verify');a.add_argument('files',nargs='+',type=Path)
    args=ap.parse_args()
    if args.mode=='prepare':
        args.output.write_text(json.dumps(prepare(args.order),separators=(',',':'))+'\n',encoding='utf-8')
    else:
        for p in args.files:
            data=json.loads(p.read_text())
            for row in (data if isinstance(data,list) else [data]):verify(row)
