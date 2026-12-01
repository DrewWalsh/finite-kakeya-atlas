"""Certify the two remaining extension degrees in the binary 3-club problem."""
import argparse
import json
from itertools import combinations, permutations
from pathlib import Path

from constructions import Field
from linear_arcs import census
from verify_quadratic import powers

MODULI = {7: 131, 8: 285}


class HoleTest:
    def __init__(self, h):
        self.h = h
        self.q = 1 << h
        self.mul, self.pw = powers(self.q, MODULI[h])
        self.inv = [row[self.q-2] for row in self.pw]
        self.trace = []
        for x in range(self.q):
            value = 0
            for i in range(h):
                value ^= self.pw[x][1 << i]
            self.trace.append(value)

    def spaces(self):
        """All scalar/Frobenius classes of binary three-spaces, normalized to contain 1."""
        subspaces = {tuple(sorted((0,1,a,a^1,b,b^1,a^b,a^b^1)))
                     for a,b in combinations(range(2,self.q),2) if b != a^1}
        count = len(subspaces)
        while subspaces:
            space = min(subspaces)
            orbit = set()
            for y in space[1:]:
                image = tuple(sorted(self.mul[v][self.inv[y]] for v in space))
                for _ in range(self.h):
                    orbit.add(image)
                    image = tuple(sorted(self.mul[v][v] for v in image))
            assert orbit <= subspaces
            subspaces -= orbit
            yield space, len(orbit)
        assert count == ((1 << (self.h-1))-1)*((1 << (self.h-1))-2)//6

    def normalized(self, space):
        # Inversion sends zero to infinity. Map two other holes to 0 and 1.
        holes = sorted(1 ^ self.inv[y] for y in space[1:])
        scale = self.inv[holes[1]]
        return sorted(self.mul[y][scale] for y in holes)

    def coefficients(self, conjugates, keep, killed):
        removed = [i for i in range(self.h) if i not in keep]
        coeff = [1]+[0]*((1 << len(keep))-1)
        for row in conjugates:
            weight = 1
            for i, label in zip(removed, killed):
                weight = self.mul[weight][row[i] ^ conjugates[label][i]]
            if weight == 0:
                continue
            for mask in range(len(coeff)):
                value = weight
                for j,i in enumerate(keep):
                    if not (mask >> j) & 1:
                        value = self.mul[value][row[i]]
                coeff[mask] ^= value
        return coeff

    def rayleigh(self, coef, variables, a, b):
        """Expand B*C+A*D for P=Auv+Bu+Cv+D in the remaining one or two variables."""
        others = [1 << j for j in range(variables) if 1 << j not in (a,b)]
        monomials = [0]
        for bit in others:
            monomials += [m | bit for m in monomials]
        result = [0]*(3**len(others))
        for i, v in enumerate(monomials):
            for j, w in enumerate(monomials):
                target = (i & 1)+(j & 1) + 3*((i >> 1)+(j >> 1))
                result[target] ^= self.mul[coef[a|v]][coef[b|w]] ^ self.mul[coef[v]][coef[a|b|w]]
        return result

    def split_quadratic(self, r):
        c,b,a = r
        return not (a and b and self.trace[self.mul[self.mul[a][c]][self.pw[b][self.q-3]]])

    def split_biquadratic(self, ray):
        # Two quadratic slices determine both bilinears up to one relative scalar and root order.
        slices = []
        for x in range(self.q):
            sq = self.mul[x][x]
            vals = [ray[3*j] ^ self.mul[ray[3*j+1]][x] ^ self.mul[ray[3*j+2]][sq] for j in range(3)]
            if not vals[2]:
                continue
            roots = [y for y in range(self.q) if not (
                vals[0] ^ self.mul[y][vals[1]] ^ self.mul[self.mul[y][y]][vals[2]])]
            if not roots:
                return False
            if len(roots) == 1:
                roots *= 2
            slices.append((x, vals[2], roots))
            if len(slices) == 2:
                break
        if len(slices) < 2:
            return True   # Inconclusive slice choice.
        (x0,c0,r0),(x1,c1,r1) = slices
        delta = self.mul[x0 ^ x1][x0 ^ x1]
        target = [self.mul[ray[3*j+2]][delta] for j in range(3)]
        for p0,s0 in sorted(set(permutations(r0))):
            for p1,s1 in sorted(set(permutations(r1))):
                for scale in range(1,self.q):
                    other = self.mul[c1][self.inv[scale]]
                    l0,l1 = p0 ^ self.mul[scale][p1], 1 ^ scale
                    m0,m1 = self.mul[c0][s0] ^ self.mul[other][s1], c0 ^ other
                    if [self.mul[l0][m0], self.mul[l0][m1] ^ self.mul[l1][m0],
                        self.mul[l1][m1]] == target:
                        return True
        return False

    def certificate(self, space):
        holes = self.normalized(space)
        conjugates = [[self.pw[c][1 << i] for i in range(self.h)] for c in holes]
        for free in (3, 4):
            trials = 0
            for keep in combinations(range(self.h), free):
                for killed in permutations(range(len(holes)),self.h-free):
                    coeff = self.coefficients(conjugates, keep, killed)
                    for i,j in combinations(range(free),2):
                        r = self.rayleigh(coeff,free,1 << i,1 << j)
                        splits = self.split_quadratic(r) if free == 3 else self.split_biquadratic(r)
                        if not splits:
                            return dict(keep=keep, killed=[holes[k] for k in killed], pair=[i,j],
                                        rayleigh=r)
                    trials += 1
                    if free == 3 and trials >= 80:
                        break
                if free == 3 and trials >= 80:
                    break
        raise ValueError(f'Unresolved hole set {space}')


def equivalences(f, g, field):
    """Count semilinear maps on subspaces with the unique heavy direction horizontal."""
    q = field.q
    h = q.bit_length()-1
    mul = field.mul
    kernel = {x for x in range(q) if f[x] == 0}
    image = set(f)
    target_kernel = {x for x in range(q) if g[x] == 0}
    target_image = set(g)
    xs, ys = list(range(q)), list(f)
    total = linear = 0
    for power in range(h):
        multipliers = [d for d in range(1,q) if {mul[d][v] for v in image} == target_image]
        for a in range(1,q):
            if {mul[a][v] for v in kernel} != target_kernel:
                continue
            for d in multipliers:
                for b in range(q):
                    if all(g[mul[a][x] ^ mul[b][y]] == mul[d][y] for x,y in zip(xs,ys)):
                        total += 1
                        linear += power == 0
        xs,ys = [mul[v][v] for v in xs], [mul[v][v] for v in ys]
        kernel = {mul[v][v] for v in kernel}
        image = {mul[v][v] for v in image}
    return total,linear


def small_orders():
    result = []
    for q in (16,32,64):
        field = Field(q)
        search, = census(q,[3])
        classes, mapping = [], []
        for form in search['forms']:
            f = form['values']
            index = next((i for i,g in enumerate(classes) if equivalences(f,g,field)[0]),None)
            if index is None:
                index = len(classes)
                classes.append(f)
            mapping.append(index+1)
        records = []
        for f in classes:
            full,linear = equivalences(f,f,field)
            basis = [f[1 << j] for j in range(q.bit_length()-1)]
            records.append(dict(images=basis, stabilizer=full, linearStabilizer=linear))
        result.append(dict(q=q, fieldPolynomial={16:19,32:37,64:97}[q], forms=mapping,
                           kernelOrbits=search['kernels'], imageOrbits=search['images'], classes=records))
    return result


def report():
    exclusions = {}
    for h in MODULI:
        test = HoleTest(h)
        rows = [dict(space=space, orbit=orbit, **test.certificate(space)) for space,orbit in test.spaces()]
        exclusions[h] = dict(modulus=MODULI[h], cases=rows)
        print(h,len(rows),'certificates',flush=True)
    return dict(small=small_orders(), exclusions=exclusions)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('output',type=Path)
    args = cli.parse_args()
    args.output.write_text(json.dumps(report(),separators=(',',':'))+'\n',encoding='utf-8')
