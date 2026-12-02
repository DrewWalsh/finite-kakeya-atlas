from odd_non_hitting import OddPlane
from itertools import combinations
from pathlib import Path
import json
def prepare(q, first_size, second_size=3):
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
    first = representatives(first_size)
    second = first if first_size == second_size else representatives(second_size)
    seeds = [[g.index[(0,1,a)] for a in t] + [g.index[(1,0,b)] for b in u]
             for i,t in enumerate(first) for u in (second[i:] if first_size == second_size else second)]
    return dict(q=q, lines=g.lines, seeds=seeds)

if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser(description="Prepare normalized isolated secants in odd projective planes.")
    ap.add_argument('q', type=int)
    ap.add_argument('output', type=Path)
    ap.add_argument('--first-size', type=int, choices=(3,4), default=3)
    ap.add_argument('--second-size', type=int, choices=(3,4), default=3)
    args = ap.parse_args()
    args.output.write_text(json.dumps(prepare(args.q,args.first_size,args.second_size),separators=(',',':')),encoding='utf-8')
