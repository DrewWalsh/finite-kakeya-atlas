"""Verify projective non-hitting spectra with homogeneous point coordinates."""
import argparse
import json
from fractions import Fraction
from math import comb
from pathlib import Path

from odd_non_hitting import OddPlane


def arithmetic_candidates(q, missed):
    """Return all possible maximum line sizes after counting pairs and projections."""
    maximum = q * (q - 1) // 2
    candidates = []
    for k in range(2, q + 2):
        r = q + 1 - k
        base = r * (q - r)
        if not base <= missed <= base + comb(r, 2):
            continue
        if k * (missed + q) < q * (q + 1) or missed > maximum - comb(k - 1, 2):
            continue
        # At each point, the q others partition into groups of sizes 1,...,k-1.
        # A group of size j receives that point's share of its line's deficit.
        best = [Fraction(0)]
        for total in range(1, q + 1):
            best.append(max(best[total - j] + Fraction(comb(j, 2), j + 1)
                            for j in range(1, min(k - 1, total) + 1)))
        if maximum - missed <= (q + 1) * best[q]:
            candidates.append(k)
    return candidates


def verify(row):
    q = row["order"]
    plane = OddPlane(q)
    maximum = q * (q - 1) // 2
    found = set()
    for value, points in row["witnesses"].items():
        indices = {plane.index[tuple(p)] for p in points}
        assert len(indices) == len(points) == q + 1
        missed = sum(indices.isdisjoint(line) for line in plane.lines)
        assert missed == int(value)
        found.add(missed)
    possible = {v for v in range(maximum + 1) if arithmetic_candidates(q, v)}
    assert found <= possible
    if q == 16:
        # projective-sixteen.md classifies all changes through deficit eleven.
        allowed = {0, 7, 8, 9, 10}
        first_gap = {maximum - d for d in range(12) if d not in allowed}
    else:
        # The host/certificate argument in odd-non-hitting.md proves the first gap.
        first_gap = set(range(maximum - (q - 3) // 2 + 1, maximum))
    if q == 17:
        from verify_deficit_nine import verify as verify_nine
        assert verify_nine()
        first_gap.add(maximum - 9)
    assert not found.intersection(first_gap)
    five_line_gaps = set()
    if q in (17, 19):
        from projective_five import explore
        proposed = (59,) if q == 17 else (67, 68, 69)
        for value in proposed:
            assert arithmetic_candidates(q, value) == [5]
            records = explore(q, value)
            assert not any(pencil["leaves"] for pencil in records["rows"])
            five_line_gaps.add(value)
    undecided = sorted(possible - found - first_gap - five_line_gaps)
    assert undecided == row["undecided"]
    print(f"Order {q}: {len(found)} coordinate witnesses; outstanding: {undecided}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("path", type=Path, nargs="?",
                    default=Path("results/projective-spectra.json"))
    for record in json.loads(ap.parse_args().path.read_text()):
        verify(record)
