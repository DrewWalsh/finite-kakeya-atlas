"""Truth-table controls for the cubic density step in the type-four pencil theorem."""
import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path

from verify_quadratic import powers


def six_variable_census():
    mul, pw = powers(4, 7)
    table = 0
    for v in range(64):
        x, y, z = v & 3, (v >> 2) & 3, v >> 4
        product = mul[mul[x][y]][z]
        trace = product ^ mul[product][product]
        table |= trace << v
    basis = [(1 << 64) - 1]
    basis += [sum(((v >> i) & 1) << v for v in range(64)) for i in range(6)]
    basis += [basis[i+1] & basis[j+1] for i,j in combinations(range(6),2)]
    weights = Counter({table.bit_count(): 1})
    samples = {table.bit_count(): format(table, "016x")}
    current = table
    for i in range(1, 1 << len(basis)):
        current ^= basis[(i & -i).bit_length() - 1]
        weight = current.bit_count()
        weights[weight] += 1
        if weight not in samples:
            samples[weight] = format(current, "016x")
    assert min(weights) == 18 and max(weights) == 46 and sum(weights.values()) == 1 << 22
    assert all(weights[w] == weights[64-w] for w in weights)
    return dict(sorted(weights.items())), samples


def translated_plane_moments():
    """Independently check the equal-residue and mixed-residue obstructions in extension degree six."""
    q, d = 64, 2
    mul, pw = powers(q,97)
    t = next(t for t in range(2,q) if pw[t][4] == t)
    plane = [0,1,t,1^t]
    def moment(offset, bits):
        exponent = sum(1 << k for k in bits)
        value = 0
        for u in plane:
            value ^= pw[u ^ offset][exponent]
        return value
    for size in range(2,7):
        for digits in combinations(range(6),size):
            pair = next((p for p in combinations(digits,2) if p[0] % d != p[1] % d), None)
            if pair:
                test = pair
            elif len(digits) >= 3:
                test = digits[:3]
            else:
                assert all(moment(v,digits) == 0 for v in range(q))
                continue
            values = {moment(v,test) for v in range(q)}
            assert len(values) == 1 and 0 not in values
    return t


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--output', type=Path)
    args = cli.parse_args()
    weights, samples = six_variable_census()
    t = translated_plane_moments()
    report = dict(fieldOrder=4, binaryVariables=6, quadratics=sum(weights.values()),
                  weights=weights, samples=samples, testedRatioAt64=t)
    if args.output:
        args.output.write_text(json.dumps(report,separators=(',',':'))+'\n',encoding='utf-8')
    print(sum(weights.values()), 'quadratic perturbations; weights', weights)
