"""Affine line constructions over the small fields used in the atlas."""


class Field:
    """Elements use polynomial coefficients in ascending order, encoded in base p."""

    def __init__(self, order):
        self.q = order
        binary = {4: 0b111, 8: 0b1101, 16: 0b10011, 32: 0b100101}
        if order in binary:
            polynomial = binary[order]

            def add(a, b):
                return a ^ b

            def multiply(a, b):
                result = 0
                while b:
                    if b & 1:
                        result ^= a
                    b >>= 1
                    a <<= 1
                    if a & order:
                        a ^= polynomial
                return result
        elif order in (9, 25):
            p = 3 if order == 9 else 5
            # t^2 = -1 in F9, t^2 = 2 in F25.
            square = p - 1 if p == 3 else 2

            def add(a, b):
                return (a % p + b % p) % p + p * ((a // p + b // p) % p)

            def multiply(a, b):
                return ((a % p) * (b % p) + square * (a // p) * (b // p)) % p + p * (
                    ((a % p) * (b // p) + (a // p) * (b % p)) % p)
        else:
            if order < 2:
                raise ValueError("The order must be a prime power")
            p = next((i for i in range(2,int(order**0.5)+1) if order%i == 0), order)
            power, degree = p, 1
            while power < order:
                power *= p
                degree += 1
            if power != order:
                raise ValueError("The order must be a prime power")
            if degree == 1:
                def add(a,b):
                    return (a+b) % p
                def multiply(a,b):
                    return a*b % p
            else:
                from itertools import product
                def remainder(poly, divisor):
                    out = list(poly)
                    for i in range(len(out)-1, len(divisor)-2, -1):
                        lead=out[i]; start=i-len(divisor)+1
                        for j,coeff in enumerate(divisor):
                            out[start+j]=(out[start+j]-lead*coeff)%p
                    return out[:len(divisor)-1]
                divisors=[c+(1,) for n in range(1,degree//2+1)
                          for c in product(range(p),repeat=n)]
                polynomial=next(c+(1,) for c in product(range(p),repeat=degree) if c[0]
                                and all(any(remainder(c+(1,),d)) for d in divisors))
                weights=[p**i for i in range(degree)]
                digits=[[v//w%p for w in weights] for v in range(order)]
                def add(a,b):
                    return sum(w*((x+y)%p) for w,x,y in zip(weights,digits[a],digits[b]))
                def multiply(a,b):
                    coeff=[0]*(2*degree-1)
                    for i,x in enumerate(digits[a]):
                        for j,y in enumerate(digits[b]):
                            coeff[i+j]+=x*y
                    return sum(w*(v%p) for w,v in zip(weights,remainder(coeff,polynomial)))
        self.add = [[add(a, b) for b in range(order)] for a in range(order)]
        self.mul = [[multiply(a, b) for b in range(order)] for a in range(order)]
        self.neg = [row.index(0) for row in self.add]
        self.inv = [None] + [self.mul[a].index(1) for a in range(1, order)]

    def meeting(self, d, b, e, c):
        """Direction 0 is vertical. Direction m+1 means y = mx + intercept."""
        if d == e:
            raise ValueError("Parallel directions")
        if d == 0:
            x = b
        elif e == 0:
            x = c
        else:
            denominator = self.add[d - 1][self.neg[e - 1]]
            x = self.mul[self.add[c][self.neg[b]]][self.inv[denominator]]
        m, h = (e - 1, c) if d == 0 else (d - 1, b)
        return x, self.add[self.mul[m][x]][h]

    def union(self, intercepts):
        if len(intercepts) != self.q + 1:
            raise ValueError("One intercept is required for every direction")
        points = {(intercepts[0], y) for y in range(self.q)}
        for m, b in enumerate(intercepts[1:]):
            points.update((x, self.add[self.mul[m][x]][b]) for x in range(self.q))
        return points

    def pencil(self, directions, intercepts):
        """Move the indicated lines of a pencil to noncentral parallels."""
        if len(set(directions)) != len(directions) or not all(intercepts):
            raise ValueError("The shifted lines must have distinct directions and miss the origin")
        if len(directions) != len(intercepts):
            raise ValueError("Each shifted direction needs an intercept")
        bs = [0] * (self.q + 1)
        for d, b in zip(directions, intercepts):
            bs[d] = b
        losses = []
        for d in directions:
            hits = {self.meeting(d, 0, e, b) for e, b in zip(directions, intercepts) if e != d}
            losses.append(len(directions) - 1 - len(hits))
        return bs, losses

    def conic_switch(self, slope, offset):
        bs = [0] + [self.mul[m][m] for m in range(self.q)]
        bs[slope + 1] = self.add[bs[slope + 1]][offset]
        return bs


# Direction numbers in the table begin with vertical, horizontal, and slope one.
# For the four-ray rows, the last direction is slope 2 (t in the binary field).
PENCILS = [
    (7, 36, (1, 1, 2), (0, 0, 1)),
    (8, 44, (1, 1, 1, 1), (2, 1, 1, 0)),
    (8, 45, (1, 1, 1, 4), (1, 1, 1, 0)),
    (8, 47, (1, 1, 2, 5), (0, 0, 1, 0)),
    (9, 56, (1, 1, 1, 1), (2, 1, 1, 1)),
    (9, 58, (1, 1, 1, 3), (1, 0, 1, 1)),
    (9, 59, (1, 1, 3, 2), (0, 0, 2, 0)),
    (9, 60, (1, 1, 3, 4), (0, 0, 1, 0)),
    (9, 62, (1, 1, 3), (0, 0, 1)),
]


def starred_examples():
    examples = []
    for q, size, offsets, expected_losses in PENCILS:
        field = Field(q)
        bs, losses = field.pencil(range(len(offsets)), offsets)
        k = len(offsets)
        assert tuple(losses) == expected_losses
        assert size == q*q - k*q + k*k - sum(losses) == len(field.union(bs))
        examples.append(dict(order=q, size=size, recipe="pencil", intercepts=bs, losses=losses))
    for q, size, offset in ((7, 32, 5), (9, 51, 3)):
        field = Field(q)
        bs = field.conic_switch(1, offset)
        assert len(field.union(bs)) == size
        examples.append(dict(order=q, size=size, recipe="parabola", intercepts=bs, offset=offset))
    return sorted(examples, key=lambda entry: (entry['order'], entry['size']))


if __name__ == '__main__':
    import json
    print(json.dumps(starred_examples(), separators=(',', ':')))
