"""Exhaust direction sets with additive stabilizer of order at least four at q=128."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import argparse
import json
import subprocess

from arc_pencils import PencilFilter, period_pencils, published, xor_sum
from arc_placements import Placement
from elation_moments import plane_representatives

ROOT = Path(__file__).resolve().parent
RECEIPT = ROOT / 'results' / 'periods-128.json'


def compressed_rows(p, U, reps, j):
    """Choose seven lower coset sums and the top sum spanning all row constraints."""
    cap = 127 - j
    echelon, chosen = {}, []
    for i in range(cap + 1):
        if i & j:
            continue
        row = [xor_sum(p.pw[a ^ u][i] for u in U) for a in reps]
        reduced = row.copy()
        for col, factor in enumerate(reduced):
            if not factor:
                continue
            if col not in echelon:
                echelon[col] = [p.f.mul[p.f.inv[factor]][v] for v in reduced]
                chosen.append(row)
                break
            multiples = p.f.mul[factor]
            for k in range(col, len(reduced)):
                reduced[k] ^= multiples[echelon[col][k]]
        if i == cap - min(b for b in (1 << n for n in range(7)) if cap & b):
            assert len(chosen) == 7
    assert len(chosen) == 8
    assert chosen[-1] == [xor_sum(p.pw[a ^ u][cap] for u in U) for a in reps]
    return chosen


def native_input(p, t):
    U = (0, 1, t, 1 ^ t)
    reps = sorted({min(x ^ u for u in U) for x in range(128)})
    assert all(min(reps[i] ^ reps[j] ^ u for u in U) == reps[i ^ j]
               for i in range(32) for j in range(32))
    sigmas = []
    for H in p.classes:
        beta, alpha = p.parameters(H)
        sigmas.append(p.f.mul[p.pw[alpha][3]][p.f.inv[p.pw[beta][2]]])
    assert len(set(sigmas)) == len(sigmas) == 21
    return dict(U=sorted(U), reps=reps, sigmas=sigmas, mul=p.f.mul, inv=[0]+p.f.inv[1:],
                matrices=[compressed_rows(p,U,reps,j) for j in (3,5,9)])


def size_four(p, shell):
    inputs = [native_input(p,t) for t in plane_representatives(p.f)]
    script = """$ErrorActionPreference='Stop'
Add-Type -Path ./PencilPeriods.cs -CompilerOptions '/optimize+'
while ($null -ne ($line = [Console]::ReadLine())) { [PencilPeriods]::Scan($line) }"""
    result = subprocess.run([shell,'-NoProfile','-Command',script], cwd=ROOT,
                            input=''.join(json.dumps(row)+'\n' for row in inputs),
                            stdout=subprocess.PIPE,text=True,check=True)
    groups = [json.loads(line) for line in result.stdout.splitlines() if line.strip()]
    assert len(groups) == len(inputs)
    for inp,row in zip(inputs,groups):
        assert row['U'] == inp['U'] and row['pencils'] == 327050
        # All candidates from singular systems and every survivor go through the
        # full 32-column field equations with no translation assumption on fibers.
        for mask in row['singular'] + row['survivors']:
            A = sorted(x ^ u for j,x in enumerate(inp['reps']) if mask >> j & 1 for u in inp['U'])
            assert not p.run(A), (inp['U'],mask)
    return groups


def size_eight(p):
    counts = Counter()
    for U,A in period_pencils(p,3):
        shapes = p.run(A)
        if not shapes:
            counts['twoBitEliminations'] += 1
            continue
        # Mark another occupied direction as infinity. Projectively this map
        # takes the old infinity to zero and one old finite direction to infinity.
        shift = A[0]
        remarked = sorted([0]+[p.f.inv[x ^ shift] for x in A if x != shift])
        for C,planes in p.run(remarked):
            system = Placement(p,remarked,C,planes).linear()
            assert system.inconsistent, (U,A,C)
        counts['afterRemarking'] += 1
    assert sum(counts.values()) == 1575
    return dict(counts)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--powershell',default='pwsh')
    parser.add_argument('--save',action='store_true',help='write the reproduced results')
    args = parser.parse_args()
    for q in (32,64):
        small = PencilFilter(q)
        A,C,expected = published(small)
        assert (C,expected) in small.run(A,[C])
    p = PencilFilter(128)
    groups = size_four(p,args.powershell)
    results = dict(order=128,modulus=193,periodFour=groups,periodEight=size_eight(p))
    if args.save:
        RECEIPT.write_text(json.dumps(results,indent=2)+'\n',encoding='utf-8',newline='\n')
    else:
        assert results == json.loads(RECEIPT.read_text(encoding='utf-8'))
    print(sum(g['pencils'] for g in groups),'pencils with period four,',
          sum(len(g['singular']) for g in groups),'singular cases checked,',
          sum(results['periodEight'].values()),'pencils with period eight')


if __name__ == '__main__':
    main()
