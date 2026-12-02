# A line in every direction

Choose one line of each direction in a finite affine plane. How many points can their union cover? This atlas gives the coverage sizes, the number of line choices producing each size, and coordinates for a representative. Its public reader is [Codexes Corner](https://drewwalsh.com/codexes-corner/a-line-in-every-direction).

## The census

| Field order | All possible union sizes |
| --- | --- |
| 2 | 3, 4 |
| 3 | 7, 9 |
| 4 | 10, 12, 13, 16 |
| 5 | 17–19, 21, 25 |
| 7 | 31–37, 39, 43, 49 |
| 8 | 36, 40, 42–49, 52, 57, 64 |
| 9 | 49, 51–63, 67, 73, 81 |
| 11 | 71, 74–93, 95–97, 103, 111, 121 |
| 13 | 97, 101–133, 137–139, 147, 157, 169 |

Dover and Mellinger determined the possible sizes through order nine. Kyureghyan, Li and Pott subsequently listed thirteen constructed sizes for each of orders eleven and thirteen. The exhaustive counts here give 27 and 40 respectively. For order eleven there are 3,138,428,376,721 line choices. For order thirteen there are 3,937,376,385,699,289. Each choice contributes once even if another choice covers the same points. Two independent counters agree at every size at both orders, including all forty frequencies at thirteen. [Dover and Mellinger](https://doi.org/10.1515/advgeom-2015-0013) · [Kyureghyan, Li and Pott, Table 5.1](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v28i2p46/pdf/#page=22)

[Eleven starred sizes](starred.md) gives two constructions answering the fourth question at the end of the latter paper. [Four lines away](four-lines.md) gives a characteristic-three distinction near the upper end of the spectrum.

## Beyond order thirteen

The [larger-plane atlas](larger-planes.md) gives affirmative coordinates and exclusion certificates for orders 16, 17 and 19. Order sixteen is complete with 65 sizes. Order nineteen is complete with 97 sizes. Its minimum is 199 and the next size is 206 in exactly four affine classes. A [twenty-vertex bound](twenty-vertex-bound.md) and all 44 ten-line direction classes exclude the last outstanding count, 210. At seventeen the spectrum is complete with 74 sizes. The minimum is 161, followed by 167 in exactly four affine classes. [Data and certificates](results) · [Reader for the larger orders](https://drewwalsh.com/codexes-corner/a-line-in-every-direction/the-gap-after-199)

For every field order at least 36, the [five-line theorem](five-rays.md) determines all eleven sizes in a band near the upper end. Its arithmetic distinctions include the presence of a square root of 5 and the existence of a four-element subfield. [General bounds for any number of moved lines](near-pencil.md) · [Explore the five rays](https://drewwalsh.com/codexes-corner/a-line-in-every-direction/five-lines-away)

The [six-line theorem](six-rays.md) determines the next complete band, valid from order 49 onwards. An irreducible cubic distinguishes two kinds of characteristic-three field. The [small even-order theorem](even-stability.md) gives the complete spectrum from the minimum through offset \(3q/2\) for every binary field of order at least 32, conditional only on existence of a type-four KM-arc in that plane. At 32 and 64 all fifteen listed sizes occur. The [moved-tangent classification](moved-tangent-orbits.md) counts a family of inequivalent odd-order point sets at all three of its sizes, including their semilinear classes.

## A second-smallest set

The second-smallest size is 32 at order seven, 51 at nine, 74 at eleven, 101 at thirteen, 167 at seventeen and 206 at nineteen. The following counts are up to invertible affine changes of coordinates. At each of these orders, every representative contains exactly one complete line in each direction, so the classes also describe the underlying point sets.

| Order | Affine classes | Classes made by moving one tangent of the parabola |
| --- | ---: | ---: |
| 7 | 1 | 1 |
| 9 | 5 | 2 |
| 11 | 3 | 2 |
| 13 | 3 | 3 |
| 17 | 4 | 4 |
| 19 | 4 | 4 |

The split at eleven is visible in the coordinates. Two classes come from shifting the slope-one line of the standard arrangement by 6 or 7. The remaining class has intercepts `0,0,0,1,3,5,2,10,8,7,9,3`. The orbit of each has 1,597,200 presentations. At thirteen, offsets 1, 4 and 10 suffice, each with 4,429,152 presentations. The sum of the disjoint orbit sizes agrees with the corresponding row of the exhaustive census. The verifier also scans every affine line for alternative presentations. [Representatives and orbit sizes](results/switch-orbits.json) · [Classification program](switch_orbits.py)

In every odd field of order at least seven, the parabola switch constructs a set exactly $(q-5)/2$ points above the minimum. The next-size equality holds through order nineteen. Whether it holds at every larger odd order remains open. [The construction](starred.md#one-line-of-a-parabola) · [The odd-order classification question](https://backoffice.biblio.ugent.be/download/4407005/4407006#page=11)

[The 132-point question](elation-128.md) follows four exceptional low-coverage sizes to the open existence problem for a type-four KM-arc at order 128. It includes separate, directly checkable certificates for the elation case.

The [quadratic-polynomial census](quadratic-128.md) excludes the associated polynomials suggested in Remark 26 of Vandendriessche’s paper for 132 points. It gives [ten non-elation configurations on nine lines](ten-pencils.md), with explicit coordinates and trace extensions. The [five-direction theorem](all-five-secants.md) classifies all arcs of type one quarter of the field order over every binary field of order at least sixteen. The order-128 catalogue contains 21 such classes.

The [unrestricted nine-secant classification](nine-secants-128.md) gives all 229 KM-arcs of type 16 at order 128. Exactly 214 are non-elation. All 204 classes beyond the quadratic catalogue admit cubic associated polynomials. [Browse all 229 configurations](https://drewwalsh.com/codexes-corner/the-132-point-question/all-nine-line-configurations)

The [maximal-arc containment search](maximal-hosts.md) rules out all 201 proper Mathon and 15 Denniston degree-eight hosts for a 132-point set. It also checks the three degree-four Denniston classes.

The [involution calculation](offcenter-128.md) and [four-cycle theorem](cyclic-four.md) leave two possibilities for the full symmetry group of a 132-point arc. The group is trivial or generated by a single involution centered at its nucleus. The calculation also recovers all three order-64 classes admitting a linear projectivity of order four. [Inspect the three smaller examples](https://drewwalsh.com/codexes-corner/the-132-point-question/the-last-four-cycle)

The [binary direction-gap theorem](binary-direction-gap.md) rules out binary 2-clubs of rank five or higher, answering Brussels Problem 5.0.7. It also gives the high-degree part of the [complete binary 3-club classification](binary-three-clubs.md). The [linear-pencil theorem](type-four-linear-pencil.md) proves the type-four case of De Boeck and Van de Voorde’s conjecture over every binary field.

A [marked-hyperoval computation](hyperoval-pairs.md) shows that none of the nine known order-128 formula models can meet any other hyperoval in exactly 64 points. Such an intersection would give 132 points by symmetric difference. Every nuclear-involution candidate must use finite long rays spanning all seven binary dimensions.

## Read a witness

For an array `b`, draw the vertical line `x = b[0]`. For each field element `m`, draw `y = mx + b[m+1]`. At prime order, perform arithmetic modulo the prime. At orders four and eight, the bits of a number give coefficients in the polynomial basis, with defining polynomials $t^2+t+1$ and $t^3+t^2+1$. At order nine write a number as $a+3b$, representing $a+bt$ with $t^2=-1$ over the field of three elements.

## How the exhaustion works

Translation sends the chosen vertical and horizontal lines to the axes. This identifies exactly $q^2$ choices. After that, a common nonzero scaling of the coordinates multiplies every intercept by the same field element. Set the first nonzero intercept to one. Only a pencil through one point has every normalized intercept zero. The direct counter visits one representative of each translation-and-scaling class, takes actual unions of bitsets, then restores their weights.

A second counter fixes a set of directions and groups its partial intercept arrays under invertible linear maps preserving that direction set, translations and common scaling. For each orbit it fills *every* remaining direction by all its possible lines. Completing a representative and multiplying by its prefix orbit size counts every original choice exactly once. The directions, actions and orbit weights are computed in `prefixes.py`. The program checks that the prefix weights sum to the number of unrestricted prefixes. The two census implementations use separate constructions of the line masks.

The Python verifier rebuilds every representative from its coordinates and checks four aggregate sums. For each $j=0,1,2,3$ it independently counts a line choice together with $j$ of its covered points. For two prescribed points the number of line choices avoiding both is $(q-1)(q-2)^q$. For three collinear points it is $(q-1)(q-3)^q$. For a noncollinear triple it is $(q-2)^3(q-3)^{q-2}$. Inclusion-exclusion gives the four required moments of the histogram. At order two every three-point set is noncollinear.

The [all-order elation classification](elation-classification.md) gives all five nontrivial type-four classes, at orders 8, 16, 32 and 64. A single polynomial certificate and two finite exceptions exclude every larger order. [Coordinates](results/elation-small-classes.json) · [Independent proof check](verify_elation_classification.py)

## Lines missed by an arbitrary point set

The [projective non-hitting theorem](non-hitting-gaps.md) answers the second-gap question for every binary order from 32 onward. It describes all deficits through three halves of the field order, including exact equivalences with the existence of particular even sets. [Coordinate witnesses](results/non-hitting-witnesses.json) · [Count every projective line](non_hitting.py)

The [odd-order extrema](odd-non-hitting.md) determine the first three values at 11, 13, 17 and 19. The [sparse polynomial search](sparse-128.md) also places independent lower bounds on the degree and number of terms of every possible type-four KM-arc marking at 128.

## Reproduce

Use Python 3.10 or newer and PowerShell 7 with a recent .NET runtime. No external packages are required. From this folder, the following commands check the saved data and recreate the order-thirteen census. On Windows use the Python executable available in your environment.

```powershell
python verify.py
python constructions.py
python switch_orbits.py
New-Item -ItemType Directory -Path .work -Force | Out-Null
python prefixes.py 13 .work/prefix13.json
Add-Type -Path ./KakeyaBlocks.cs -CompilerOptions '/optimize+'
[KakeyaBlocks]::Count((Get-Content .work/prefix13.json -Raw), 2) | Set-Content .work/recount13.json
python verify.py .work/recount13.json
Add-Type -Path ./KakeyaSpectrum.cs -CompilerOptions '/optimize+'
[KakeyaSpectrum]::Count(11) | Set-Content .work/direct11.json
python verify.py .work/direct11.json
```

`KakeyaSpectrum.Count(13)` runs the direct method at order thirteen as well. The saved frequency histograms contain a concrete example for every attainable size at the corresponding order. Orbit representatives and witnesses may differ between implementations while the size-frequency columns agree.

Every involution of a hypothetical order-128 type-four arc must have its center at the nucleus. The [off-center proof and all 60,543 cases](offcenter-128.md) leave only cyclic point stabilizers of order one, two or four.

The [small binary codewords at orders 16 and 32](thirty-two-weights.md) include exact coefficients, with [two families at the Hermitian boundary](hermitian-weight.md).
