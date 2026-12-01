"""Small independent controls for the binary linear-set gap theorem."""
import argparse
from collections import Counter
from itertools import product
import json
from pathlib import Path
from random import Random

from verify_quadratic import powers

MODULI = {4: 7, 8: 13, 16: 19, 32: 37, 64: 97, 128: 193, 256: 285}


def graph(images):
    values = [0]
    for y in images:
        values += [v ^ y for v in values]
    return values


def slopes(images, mul, inv):
    return Counter(mul[y][inv[x]] for x, y in enumerate(graph(images)) if x)


def census(q):
    """Shear to f(1)=0, then scale the first nonzero binary basis image to 1."""
    h = q.bit_length() - 1
    mul, pw = powers(q, MODULI[q])
    inverse = [r[q-2] for r in pw]
    distribution = Counter({q: q})
    examples = {q: [0] * h}
    for first in range(1, h):
        for tail in product(range(q), repeat=h-first-1):
            images = [0]*first + [1] + list(tail)
            missing = q + 1 - len(slopes(images, mul, inverse))
            distribution[missing] += q * (q - 1)
            examples.setdefault(missing, images)
    assert sum(distribution.values()) == q**h
    assert all(k % 2 == 0 and (k == 2 or k >= h) for k in distribution)
    return dict(q=q, modulus=MODULI[q], maps=q**h, counts=dict(sorted(distribution.items())),
                examples=dict(sorted(examples.items())))


def determinant(matrix, mul, inv):
    rows = [r.copy() for r in matrix]
    value = 1
    for col in range(len(rows)):
        pivot = next((i for i in range(col, len(rows)) if rows[i][col]), None)
        if pivot is None:
            return 0
        rows[col], rows[pivot] = rows[pivot], rows[col]
        diag = rows[col][col]
        value = mul[value][diag]
        for i in range(col+1, len(rows)):
            scalar = mul[rows[i][col]][inv[diag]]
            if scalar:
                rows[i] = [x ^ mul[scalar][y] for x,y in zip(rows[i],rows[col])]
    return value


def check_polynomials():
    """Compare every formal coefficient with its principal minor on independent test maps."""
    rng = Random(296074)
    cases, comparisons = 0, 0
    for q, modulus in MODULI.items():
        mul, pw = powers(q, modulus)
        inv = [r[q-2] for r in pw]
        h = q.bit_length() - 1
        for trial in range(12):
            coefficients = [rng.randrange(q) for _ in range(h)]
            if trial == 0:
                coefficients = [0, 1] + [0]*(h-2)
            images = []
            for bit in range(h):
                y = 0
                for i, c in enumerate(coefficients):
                    y ^= mul[c][pw[1 << bit][1 << i]]
                images.append(y)
            missed = set(range(q)) - set(slopes(images, mul, inv))
            matrix = [[pw[coefficients[(j-i) % h]][1 << i] for j in range(h)] for i in range(h)]
            for mask in range(q):
                kept = [i for i in range(h) if not (mask >> i) & 1]
                minor = determinant([[matrix[i][j] for j in kept] for i in kept], mul, inv)
                target = int(mask == 0)
                for c in missed:
                    target ^= pw[c][q-1-mask]
                assert minor == target, (q, trial, mask)
                comparisons += 1
            cases += 1
    return cases, comparisons


def check_factorizations():
    """Multiply every pair of bilinears over GF(4), then look for the three-parameter forms."""
    mul, _ = powers(4,7)
    polynomials = list(product(range(4),repeat=4))
    def multiply(p, r):
        coeff = [0]*9
        for i, c in enumerate(p):
            for j, d in enumerate(r):
                index = 3*((i >> 1)+(j >> 1)) + ((i & 1)+(j & 1))
                coeff[index] ^= mul[c][d]
        return tuple(coeff)
    attainable = {multiply(p, r) for i,p in enumerate(polynomials) for r in polynomials[i:]}
    found = []
    for a,b,c in product(range(1,4),repeat=3):
        coeff = (c,c,0, c,a^b^c,a, 0,a,a)
        if coeff in attainable:
            found.append((a,b,c))
    assert found == [(i,i,i) for i in range(1,4)]
    return found


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--output', type=Path)
    args = cli.parse_args()
    rows = [census(q) for q in (4,8,16,32)]
    p, n = check_polynomials()
    controls = check_factorizations()
    report = dict(censuses=rows, determinantMaps=p, comparedCoefficients=n,
                  factorableTriplesOverFour=controls)
    if args.output:
        args.output.write_text(json.dumps(report,separators=(',',':'))+'\n', encoding='utf-8')
    for row in rows:
        print(row['q'], row['maps'], row['counts'])
    print(p,'determinants,',n,'principal minors, factorizations',controls)
    native = Path('results/binary-direction-gap-64.json')
    if native.exists():
        large = json.loads(native.read_text(encoding='utf-8-sig'))
        m, pw = powers(64, MODULI[64])
        inv = [row[62] for row in pw]
        assert sum(large['counts'].values()) == 64**6
        assert all(65-len(slopes(f,m,inv)) == int(k) for k,f in large['examples'].items())
        print('Verified every order-64 histogram representative.')
