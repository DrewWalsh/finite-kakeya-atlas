"""Reproduce the exceptional counts at the end of the six-ray band."""
from collections import Counter
from five_elimination import classify, describe, prime_factors
from five_patterns import loss
from pencil_patterns import representatives


def check():
    high = representatives(6,12)
    assert len(high)==811
    assert sum(loss(colors)>=13 for colors in high)==40
    pivots = set()
    rational = classify(high,0,pivots)
    special = sorted(set([2]+prime_factors(pivots)))
    assert special == [2,3,5,7,13,139,2999]
    print('generic elimination requires separate reductions at',special)
    for p,answers in [(0,rational)]+[(p,classify(high,p,set())) for p in special]:
        counts = Counter(d for d,_,_ in answers)
        expected = {2:{12:4}, 3:{12:1}, 5:{12:4,13:2}, 7:{12:4}}.get(p,{12:2})
        assert counts==expected, (p, counts)
        print('characteristic',p,'patterns by loss',dict(counts))
        for d,label,basis in answers:
            print(d,label,' | '.join(describe(g) for g in basis if not any(m[0] for m in g)))

    all_types = representatives(6,11)
    assert len(all_types)==5967
    binary = classify([r for r in all_types if loss(r)==11],2,set())
    assert [(d,label) for d,label,_ in binary] == [(11,'542301340520111')]
    for d,label,basis in binary:
        print('binary eleven',label,' | '.join(describe(g) for g in basis if not any(m[0] for m in g)))


if __name__=='__main__':
    check()
