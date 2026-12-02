"""Count binary words built from at most six lines by fixing a projective frame."""
from collections import Counter
from itertools import combinations
from math import comb
from operator import xor
from functools import reduce
from pathlib import Path
import json

from odd_non_hitting import OddPlane


def pencil_counts(q):
    plane = OddPlane(q)
    n = len(plane.points)
    masks = [sum(1 << j for j in pencil) for pencil in plane.pencils]
    frame = tuple(plane.index[p] for p in ((1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)))
    outside = [p for p in range(n) if p not in frame]
    all_frames = n * (n - 1) * q**2 * (q - 1)**2 // 24
    a_line = plane.lines[0]
    off_line = next(p for p in range(n) if p not in a_line)
    frame_bits = reduce(xor, (masks[p] for p in frame))

    def weight(points):
        return reduce(xor, (masks[p] for p in points), 0).bit_count()

    counts = {0: 1, q + 1: n, 2*q: comb(n, 2)}
    collinear = n * comb(q + 1, 3)
    counts[weight(a_line[:3])] = collinear
    counts[weight(frame[:3])] = comb(n, 3) - collinear
    base_joins = tuple(plane.join[p][t] for p, t in combinations(frame, 2))
    added_joins = {p: tuple(plane.join[p][t] for t in frame) for p in outside}
    for k in (4, 5, 6):
        observed = Counter()
        # Only a line containing at least three points can spoil a four-frame.
        loss = {comb(j, 2): comb(j, 4) + (k-j)*comb(j, 3) for j in range(3, k+1)}
        for extra in combinations(outside, k-4):
            word = frame_bits
            pairs = list(base_joins)
            for p in extra:
                word ^= masks[p]
                pairs.extend(added_joins[p])
            if len(extra) == 2:
                pairs.append(plane.join[extra[0]][extra[1]])
            frames = comb(k, 4) - sum(loss.get(t, 0) for t in Counter(pairs).values())
            observed[word.bit_count(), frames] += 1
        by_weight = Counter()
        for (w, frames), multiplicity in observed.items():
            total, rest = divmod(multiplicity * all_frames, frames)
            assert not rest
            by_weight[w] += total
        by_weight[weight(a_line[:k])] += n * comb(q+1, k)
        by_weight[weight([*a_line[:k-1], off_line])] += n * comb(q+1, k-1) * q**2
        assert sum(by_weight.values()) == comb(n, k)
        for w, total in by_weight.items():
            counts[w] = counts.get(w, 0) + total

    if q == 32:
        conic = [plane.index[1, t, plane.f.mul[t][t]] for t in range(8)]
        assert weight(conic[:7]) == 189 and weight(conic) == 208
    return dict(sorted(counts.items()))


if __name__ == "__main__":
    result = dict(order=32, oddBelow=189, evenBelow=208, wordsByWeight=pencil_counts(32))
    path = Path(__file__).parent / "results" / "weights-32.json"
    if path.exists():
        assert json.loads(path.read_text()) == json.loads(json.dumps(result))
    print(json.dumps(result, separators=(",", ":")))
