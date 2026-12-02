"""Verify all complete nonconic arc hosts of size at least twelve at order 17."""
import json
from itertools import combinations
from pathlib import Path

from odd_non_hitting import OddPlane, check_host


def verify():
    plane = OddPlane(17)
    certificate = json.loads((Path(__file__).parent / "results/deficit-nine-17.json").read_text())
    for size, expected in ((12, 553), (13, 8), (14, 1)):
        signatures = set()
        totals = [0, 0, 0]
        for arc in certificate["representatives"][str(size)]:
            assert len(set(arc)) == len(arc) == size
            secants = {plane.join[x][y] for x, y in combinations(arc, 2)}
            assert len(secants) == size * (size - 1) // 2
            costs = [len(secants.intersection(pencil)) for pencil in plane.pencils]
            assert min(costs) >= 1  # Every remaining point is on a bisecant.
            line_types = {l: tuple(sorted(costs[x] for x in plane.lines[l])) for l in secants}
            signature = tuple(sorted(tuple(sorted(line_types[l] for l in plane.pencils[p]
                                                 if l in secants)) for p in arc))
            assert signature not in signatures
            signatures.add(signature)
            tested, admitted, leaves, witnesses = check_host(plane, arc, 12, 9)
            assert leaves == 0 and not witnesses
            totals = [a + b for a, b in zip(totals, (tested, admitted, leaves))]
        assert len(signatures) == expected
        assert totals == certificate["hostTotals"][str(size)]
    return True


if __name__ == "__main__":
    verify()
    print("All 562 distinct complete nonconic arc hosts verified. No extension has deficit nine.")
