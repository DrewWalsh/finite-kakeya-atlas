# Six lines away

Fix a prime power \(q\ge49\). In the closed interval \([q^2-6q+21,\ q^2-6q+36]\), write a proposed size as \(q^2-6q+36-D\). The complete answer is:

| \(D\) | Fields admitting this size |
| ---: | --- |
| 0 through 10 | Every field |
| 11 | All odd fields, and binary fields containing \(\mathbb F_4\) |
| 12 | All fields except the characteristic-three fields without \(\mathbb F_{27}\) |
| 13 | Exactly the characteristic-five fields |
| 14, 15 | None |

For example orders 81 and 729 both have characteristic three. Twelve repeated landings can occur at 729 and cannot occur at 81. At orders 64 and 128 it is the eleven-loss arrangement that distinguishes the fields. The [six-line witness program](six_witnesses.py) supplies coordinates. The [global isolation argument](near-pencil.md#when-a-different-pencil-cannot-give-the-same-size) forces every Kakeya set in this interval to come from moving exactly six lines of a pencil.

## The incidence census

Use the [same minor equations](five-rays.md#a-finite-reduction-independent-of-field-size) as for five rays, now for six vectors and fifteen minors. On each ray, the other five labels form a partition according to their landing point. The number of repeats is five minus the number of blocks.

In the [enumerator](pencil_patterns.py), first fix the complete multiset of six partition shapes in descending order. The symmetry group at this step permutes rays having identical shapes. For each ray choose a partition of its five labels, rejecting any equality edge already used by another ray. Choices in the same orbit of the stabilizer of the preceding choices give equivalent extensions. The last step quotients by all permutations preserving the assigned shapes. This leaves 40 types at \(D\ge13\), 811 at \(D\ge12\), and 5,967 at \(D\ge11\). A separate enumeration by unrestricted ray order gives the same first two counts.

The [elimination checker](six_elimination.py) identifies equal signed minors, imposes their nonzero and distinct values, then solves all fifteen four-index Pfaffians. Rank two is sufficient by the explicit two-coordinate realization in the five-ray proof. The characteristic-zero reduction for \(D\ge12\) requires separate arithmetic at primes 2, 3, 5, 7, 13, 139 and 2999. The last two are merely scalars introduced by intermediate elimination. Repeating the calculation at every divisor gives the following conclusions.

* No type remains for \(D\ge14\). Exactly two permutation types for \(D=13\) survive, both in characteristic five. All their normalized minor ratios lie in the prime field.
* In characteristic three there is just one type for \(D=12\). Its last ratio satisfies \(c^3+c^2-1=0\), which is irreducible over the three-element field. All the other ratios are polynomials in \(c\), and the type is realized in \(\mathbb F_{27}\). It is realized over an extension precisely when the extension degree is a multiple of three.
* Over every other characteristic there is a \(D=12\) construction valid in the stated range. In characteristic two an eight-point translation arc also explains the count. Start with \((t,t^2)\) for a three-dimensional binary subspace of field elements, and delete one point distinct from the origin. One of the seven directions disappears from the origin. The three remaining pairs in that direction contribute \(E=3\), giving \(D=\binom62-3=12\).

## Eleven repeats in a binary field

For \(D=11\) in characteristic two, the signed-minor test leaves 183 of the 5,967 types as possibilities with exactly eleven repeats. Of those, just one is realizable over the algebraic closure. Its edge-color ID is **542301340520111**. Normalize its six minor values to \(1,a,b,c,d,e\). In particular its relations include

\[
c^2+ce+e^2+e+1=0,\qquad e\ne0 .
\]

Consequently \(\omega=(c+1)/e\) satisfies \(\omega^2+\omega+1=0\). This forces a copy of \(\mathbb F_4\). Conversely take either such root and any \(t\) outside that subfield. The minor ratios
\[
(1,\ \omega+1,\ 1+\omega(t+1),\ 1+\omega t,\ t+1,\ t)
\]
are nonzero and pairwise distinct. The five nonconstant ratios satisfy the Pfaffians of the displayed type. For the distinctness check, the last four form two pairs in the disjoint cosets \(t+\mathbb F_4\) and \(\omega t+\mathbb F_4\). This constructs the missing direction of the equivalence.

## Witnesses for the common counts

[The templates](results/six-vector-templates.json) give the final four vectors after fixing the first two at \((1,0),(0,1)\). Each coordinate array holds the coefficients of a polynomial in ascending order. Key 0 holds ordinary integer coordinates for prime characteristics at least eleven. The other keys give templates over their indicated prime fields.

For the integer rows, every nonzero determinant and every nonzero row difference has no prime divisor greater than seven. For the binary rows, each determinant or difference has degree at most four. The generator of a binary field of order at least 49 has degree at least six, so all formal equality patterns persist. In characteristics three, five and seven, determinants have degree at most two. These templates work with any generator of degree at least three. The remaining quadratic order 49 is checked directly. The formulas give \(D=0,\ldots,10\) everywhere, \(D=11\) throughout odd characteristic and \(D=12\) outside characteristic three. The exceptional higher rows use the minor assignments above.

Run `python six_elimination.py` for the complete high-loss reduction and `python six_witnesses.py` for direct union counts in representative fields. The calculation continues the constructive spectrum question in [Kyureghyan, Li and Pott, Table 5.1](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v28i2p46/pdf/#page=22).
