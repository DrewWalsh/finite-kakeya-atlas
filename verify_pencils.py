"""Independently enumerate small losses using whole-plane integer point masks."""
from itertools import combinations
from constructions import Field


def fixed(field, centers, budget):
    q = field.q
    free = [d for d in range(q+1) if d not in centers]
    maximum = len(centers)
    def mask(d, b):
        return sum(1 << (q*x+y) for x, y in (
            (b,t) if d == 0 else (t,field.add[field.mul[d-1][t]][b]) for t in range(q)))
    pencil = 0
    for d in centers:
        pencil |= mask(d, 0)
    candidates = [[(line, line & ~pencil) for line in (mask(d,b) for b in range(1,q))] for d in free]
    counts = [0] * (budget+1)
    def visit(left, coverage, levels, lost):
        if not left:
            counts[lost] += 1
            return
        best = None
        remaining = budget-lost
        group = []
        for d in left:
            valid = [(full, rays, (rays & coverage).bit_count()) for full,rays in candidates[d]
                     if not (full & levels[-1])]
            if not valid:
                return
            least = min(item[2] for item in valid)
            remaining -= least
            if remaining < 0:
                return
            group.append((d, valid, least))
        for d,valid,least in group:
            options = [entry for entry in valid if entry[2] <= least+remaining]
            if best is None or len(options) < len(best[1]):
                best = d,options
        d,options = best
        rest = [j for j in left if j != d]
        for full,rays,cost in options:
            layer = (levels[0] | full,) + tuple(levels[i] | (levels[i-1]&full) for i in range(1,maximum))
            visit(rest,coverage|rays,layer,lost+cost)
    # All central lines share only the origin. Scale the first noncentral intercept to one.
    full,rays=candidates[0][0]
    origin_bit=1
    levels=(pencil|full, (pencil&full)|origin_bit) + (origin_bit,)*(maximum-2)
    visit(list(range(1,len(free))),rays,levels,0)
    return counts


if __name__ == '__main__':
    import argparse, json
    from pathlib import Path
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path)
    parser.add_argument('budget',type=int)
    args=parser.parse_args()
    data=json.loads(args.input.read_text(encoding='utf-8-sig'))
    field=Field(data['order'])
    for index,centers in enumerate(data['centers']):
        print(index,fixed(field,centers,args.budget),flush=True)
