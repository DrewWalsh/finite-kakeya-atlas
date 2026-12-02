"""Sharp weighted arc bound on twenty vertices in a linear hypergraph.

Every arrangement with sum C(r-1,2) <= 20 over its blocks has a ten-set
containing at most two vertices from each block. No finite field is needed.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb, lcm


SIZES = tuple(range(3, 8))
COSTS = tuple(comb(r - 1, 2) for r in SIZES)
CAP = Fraction(1, 9)


def keep_probability(profile):
    # In y=1-x the factor for one incident r-block is y^(r-2) ((r-1)-(r-2)y).
    coefficients = [1]
    shift = 0
    for r, copies in zip(SIZES, profile):
        for _ in range(copies):
            next_coefficients = [0] * (len(coefficients) + 1)
            for i, a in enumerate(coefficients):
                next_coefficients[i] += (r - 1) * a
                next_coefficients[i + 1] -= (r - 2) * a
            coefficients = next_coefficients
            shift += r - 2
    return sum(Fraction(a, i + shift + 1) for i, a in enumerate(coefficients))


def profile_lists():
    options = []
    tested = 0
    bounds = [min(19 // (r - 1), 20 // cost) for r, cost in zip(SIZES, COSTS)]
    for profile in product(*(range(k + 1) for k in bounds)):
        if sum(m * (r - 1) for m, r in zip(profile, SIZES)) > 19:
            continue
        if sum(m * c for m, c in zip(profile, COSTS)) > 20:
            continue
        tested += 1
        charge = sum(Fraction(m * c, r) for m, c, r in zip(profile, COSTS, SIZES))
        defect = keep_probability(profile) - Fraction(2, 3) + Fraction(2, 9) * charge
        assert defect >= 0
        if defect <= CAP:
            options.append((profile, defect))
    assert tested == 121 and len(options) == 18
    unit = lcm(CAP.denominator, *(d.denominator for _, d in options))
    # Use the zero-defect types last so each other multiplicity is bounded immediately.
    options = sorted(((p, int(d * unit)) for p, d in options), key=lambda pair: -pair[1])
    return options, unit // 9


def incidence_histograms():
    options, limit = profile_lists()
    counts = []

    def visit(index, left, remaining):
        if index == len(options):
            if left:
                return
            types = [(p, m) for (p, _), m in zip(options, counts) if m]
            incidences = [sum(p[j] * m for p, m in types) for j in range(5)]
            if any(n % r for n, r in zip(incidences, SIZES)):
                return
            blocks = tuple(n // r for n, r in zip(incidences, SIZES))
            if sum(n * c for n, c in zip(blocks, COSTS)) != 20:
                return
            for j, count in enumerate(blocks):
                if any(p[j] > count for p, _ in types):
                    return
                if sum(m * comb(p[j], 2) for p, m in types) > comb(count, 2):
                    return
                for i in range(j):
                    if sum(m * p[i] * p[j] for p, m in types) > blocks[i] * count:
                        return
            yield blocks, types, remaining == 0
            return
        _, defect = options[index]
        maximum = min(left, remaining // defect) if defect else left
        minimum = left if index + 1 == len(options) else 0
        for count in range(minimum, maximum + 1):
            counts.append(count)
            yield from visit(index + 1, left - count, remaining - count * defect)
            counts.pop()

    yield from visit(0, 20, limit)


def verify_assignments(multiplicities, types):
    blocks = [r for r, m in zip(SIZES, multiplicities) for _ in range(m)]
    groups = []
    isolated = sum(m for p, m in types if not any(p))
    for profile, copies in types:
        if sum(profile) < 2:
            continue
        choices = []
        for incident in combinations(range(len(blocks)), sum(profile)):
            if any(sum(blocks[b] == r for b in incident) != z for r, z in zip(SIZES, profile)):
                continue
            pair_mask = sum(1 << (i * len(blocks) + j) for i, j in combinations(incident, 2))
            choices.append((incident, pair_mask))
        groups.append((copies, choices))
    groups.sort(key=lambda item: Fraction(len(item[1]), item[0]))
    used = [0] * len(blocks)
    shared = []

    def ten_exists():
        private = [r - k for r, k in zip(blocks, used)]
        slots = [0] * len(blocks)

        def select(i, chosen):
            if chosen + sum(min(2 - k, p) for k, p in zip(slots, private)) >= 10:
                return True
            if i == len(shared):
                return False
            group = shared[i]
            if all(slots[j] < 2 for j in group):
                for j in group:
                    slots[j] += 1
                success = select(i + 1, chosen + 1)
                for j in group:
                    slots[j] -= 1
                if success:
                    return True
            return select(i + 1, chosen)

        return select(0, isolated)

    def assign(group_index, placed, start, used_pairs):
        if group_index == len(groups):
            assert ten_exists(), (blocks, shared)
            return 1
        copies, choices = groups[group_index]
        if placed == copies:
            return assign(group_index + 1, 0, 0, used_pairs)
        count = 0
        for i in range(start, len(choices) - (copies - placed) + 1):
            incident, pairs = choices[i]
            if pairs & used_pairs or any(used[j] >= blocks[j] for j in incident):
                continue
            for j in incident:
                used[j] += 1
            shared.append(incident)
            count += assign(group_index, placed + 1, i + 1, used_pairs | pairs)
            shared.pop()
            for j in incident:
                used[j] -= 1
        return count

    return assign(0, 0, 0, 0)


def verify():
    totals = Counter()
    for blocks, profiles, equality in incidence_histograms():
        if equality and any(sum(p) >= 2 for p, _ in profiles):
            # Two intersecting blocks give permutations with different retained sizes.
            totals['nonconstant at nine'] += 1
            continue
        totals['enumerated histograms'] += 1
        totals['labeled assignments'] += verify_assignments(blocks, profiles)
    assert totals == {'nonconstant at nine': 7, 'enumerated histograms': 9, 'labeled assignments': 47517}, totals
    return dict(totals)


if __name__ == '__main__':
    print(verify())
