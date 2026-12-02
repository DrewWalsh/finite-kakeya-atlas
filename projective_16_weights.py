"""Count small binary line-code words in PG(2,16) by fixing two toggles."""
from collections import Counter
from itertools import combinations
from math import comb
import json
from pathlib import Path

from odd_non_hitting import OddPlane


def run():
    g = OddPlane(16)
    n = len(g.points)
    masks = [sum(1 << line for line in pencil) for pencil in g.pencils]
    census = {0: 1, 17: n}
    for r in (2, 3, 4):
        observed = Counter()
        for extension in combinations(range(2, n), r - 2):
            word = masks[0] ^ masks[1]
            for p in extension:
                word ^= masks[p]
            observed[word.bit_count()] += 1
        # The projective group is transitive on point pairs. A set is
        # counted once for each choice of its distinguished pair.
        for weight, count in observed.items():
            count, remainder = divmod(count * comb(n, 2), comb(r, 2))
            assert remainder == 0 and weight not in census
            census[weight] = count
    expected = {0:1,17:273,32:37128,45:3168256,49:185640,56:178214400,
                60:47523840,64:649740}
    assert census == expected
    records = json.loads(Path("results/projective-spectra.json").read_text())
    sixteen = next(row for row in records if row["order"] == 16)
    small = 0
    for coords in sixteen["witnesses"].values():
        word = 0
        for p in coords:
            word ^= masks[g.index[tuple(p)]]
        if word.bit_count() >= 65:
            continue
        assert word.bit_count() in census
        steps = 0
        while word:
            pencil = max(masks, key=lambda m: (word & m).bit_count())
            assert (word & pencil).bit_count() >= 12
            word ^= pencil
            steps += 1
        assert steps <= 4
        small += 1
    f = g.f
    def power(x, n):
        value = 1
        for _ in range(n):
            value = f.mul[value][x]
        return value
    conjugate = [power(x, 4) for x in range(16)]
    norm = [f.mul[x][conjugate[x]] for x in range(16)]
    base = [x for x in range(16) if conjugate[x] == x]
    hermitian = sum(1 << i for i, (x, y, z) in enumerate(g.points)
                    if norm[x] ^ norm[y] ^ norm[z] == 0)
    assert hermitian.bit_count() == 65
    line_sizes = Counter((hermitian & mask).bit_count() for mask in masks)
    assert line_sizes == {1: 65, 5: 208}
    # Row reduction provides a separate binary-code membership check.
    pivots = {}
    def reduce_word(word):
        while word and word.bit_length() in pivots:
            word ^= pivots[word.bit_length()]
        return word
    for mask in masks:
        word = reduce_word(mask)
        if word: pivots[word.bit_length()] = word
    assert reduce_word(hermitian) == 0
    # Count nonsingular Hermitian matrices up to a nonzero F4 scalar.
    matrices = 0
    from itertools import product
    for u, v, w in product(range(16), repeat=3):
        h = f.mul[f.mul[u][w]][conjugate[v]]
        trace = h ^ conjugate[h]
        for a,b,c in product(base, repeat=3):
            determinant = (f.mul[f.mul[a][b]][c] ^ f.mul[a][norm[w]]
                           ^ f.mul[b][norm[v]] ^ f.mul[c][norm[u]] ^ trace)
            matrices += determinant != 0
    unitals, remainder = divmod(matrices,len(base)-1)
    assert remainder == 0 and unitals == 68544
    five_arcs = census[56] * (n - (6*16-5)) // 5
    return dict(order=16, wordsByWeight=dict(sorted(census.items())),
                weight65=dict(fiveArcs=five_arcs, hermitianUnitals=unitals,
                              total=five_arcs+unitals),
                checkedSpectrumExamples=small)



if __name__ == "__main__":
    print(json.dumps(run(), separators=(",", ":")))
