from odd_non_hitting import OddPlane
from itertools import combinations
from pathlib import Path
import json
def prepare(q, first_size):
    g = OddPlane(q)
    f = g.f
    def representatives(k):
        remaining = set(combinations(range(q),k))
        reps = []
        while remaining:
            row = min(remaining)
            reps.append(row)
            remaining.difference_update(tuple(sorted(f.add[f.mul[a][x]][b] for x in row))
                                        for a in range(1,q) for b in range(q))
        return reps
    triples = representatives(3)
    first = triples if first_size == 3 else representatives(4)
    seeds = [[g.index[(0,1,a)] for a in t] + [g.index[(1,0,b)] for b in u]
             for i,t in enumerate(first) for u in (triples[i:] if first_size == 3 else triples)]
    return dict(q=q, lines=g.lines, seeds=seeds)

if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser(description="Prepare normalized isolated secants in odd projective planes.")
    ap.add_argument('q', type=int)
    ap.add_argument('output', type=Path)
    ap.add_argument('--first-size', type=int, choices=(3,4), default=3)
    args = ap.parse_args()
    args.output.write_text(json.dumps(prepare(args.q,args.first_size),separators=(',',':')),encoding='utf-8')
