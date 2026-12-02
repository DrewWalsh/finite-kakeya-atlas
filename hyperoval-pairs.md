# Can two hyperovals share 64 points at order 128?

**Result.** No hyperoval in \(\mathrm{PG}(2,128)\) meets a member of the nine formula families tested here in exactly 64 points. The second hyperoval may be arbitrary. The input list consists of the regular and two further translation formulas, Segre, Glynn I, Glynn II, Cherowitzo, Payne and Subiaco. It covers the known families at this order. A classification of all hyperovals at order 128 remains open. [Families and field restrictions](https://doi.org/10.1007/s10623-024-01385-y) · [Coordinates and enumeration](hyperoval_pairs.py)

**A restriction on every possible nuclear involution.** Suppose a 132-point KM-arc is invariant under an elation centered at its four-nucleus. Put its fixed axis at infinity and let its action on each finite vertical line be \(z\mapsto z+1\). The finite coordinates of its four-secants must span the whole seven-dimensional binary affine space. In particular they cannot all lie in an affine trace hyperplane. This applies whether its fixed axis is occupied or empty.

## Where a hyperoval intersection would put the long lines

A hyperoval has 130 points and every line meets it in zero or two. The symmetric difference of two hyperovals sharing 64 points would have 132 points. Every intersection would be even and at most four. The 33 four-secants would concur at the four-nucleus \(N\). This is the concurrency theorem of Korchmáros and Mazzocca. [Original theorem](https://www.cambridge.org/core/journals/mathematical-proceedings-of-the-cambridge-philosophical-society/article/abs/on-q-tarcs-of-type-0-2-t-in-a-desarguesian-plane-of-order-q/CCC297187F57838AA0BDAF1DB7DA611B)

Every point of the difference lies on its unique four-secant, so each ray through \(N\) meets the difference in zero or four. The nucleus is external to both hyperovals. It cannot belong to the difference, since every point of the difference lies on just one four-secant. If it belonged to both, there would be at most two points of their difference on each ray. Consequently the original two hyperovals have the same 65 secant rays at \(N\). On each they have identical pairs or disjoint pairs.

Write the two points of the first hyperoval on ray \(a\) as \(z_a,z_a+d_a\) in the coordinate with \(N\) at infinity. Every four-point fiber of a type-four KM-arc has sum zero in this coordinate. Indeed the one-bit transverse moment on 33 homogeneous rays gives 64 consecutive Vandermonde rows after taking a square root. Move an empty direction to infinity so there are 33 finite unknowns. The first 33 rows force every fiber sum to vanish. Thus the second pair must have the same difference \(d_a\), even where it is disjoint. We can write it as \(z_a+d_at_a,z_a+d_a(t_a+1)\), with \(t_a\in F/\langle1\rangle_2\). [Moment coordinates](arc-directions.md#recovering-the-four-point-shapes)

## Testing the 65 pairs

On the symmetric difference, the fiber moment at exponent \(j=1+2^g\), for \(g=1,2,3\), is \(d_a^j(t_a+t_a^{2^g})\). The first-pair position cancels on expansion. All the required transverse parity coefficients are therefore linear in the \(65\cdot6=390\) binary unknowns. For each \(i\) disjoint from \(j\), \(0\le i\le127-j\), multiply this expression by \(a^i\) and sum over finite rays. At \(i=127-j\) include the infinity-ray expression when that ray is present. The result must vanish. These are 672 binary equations.

The centered shears \(z\mapsto z+\ell+ma\), with infinity shift \(m\), always give solutions by taking projective images of the first hyperoval. At every ordinary marked projection the matrix has rank 376 and the shear image has dimension 14. It follows that these shears give every possible completion. Enumerating the \(128^2\) shifts then gives the following largest proper intersections in that radial model. The six exceptional projections already have an elation centered at \(N\).

| First hyperoval | Marked representatives | Exceptional at the nucleus | Largest ordinary-model intersection |
| --- | ---: | ---: | ---: |
| Regular | 2 | 2 | No ordinary marks |
| Translation \(x^4\) | 2 | 1 | 10 |
| Translation \(x^8\) | 2 | 1 | 8 |
| Segre | 21 | 0 | 14 |
| Glynn I | 21 | 0 | 14 |
| Glynn II | 21 | 0 | 14 |
| Cherowitzo | 2,343 | 0 | 20 |
| Payne | 2,343 | 1 | 16 |
| Subiaco | 2,343 | 1 | 20 |

Each formula accounts for all 16,383 external points of the plane. The input generator verifies each hyperoval in coordinates. For additive monomials it uses translations along the graph and diagonal scalings. For the other monomials it uses diagonal scalings and Frobenius. The remaining three formulas use only Frobenius. The [native replay](HyperovalPairs.cs) builds moment columns, counts the full shear stabilizer, and counts intersections. Its 7,098 marked projections comprise 7,092 ordinary and six exceptional cases. The table gives bounds under the common radial-pair conditions forced by an intersection of 64.

## Why the six exceptional projections are covered

Normalize a nonidentity elation of the first hyperoval to vertical shift by one with axis at infinity. Every finite occupied ray then contains a pair of difference one. The common-pair condition gives the same symmetry to the second hyperoval and to their difference.

The first hyperoval has two points on the fixed axis. Otherwise it has 65 finite pairs. Project the intercepts in any transverse direction to the 64 cosets of \(\langle1\rangle\). Every multiplicity in this quotient would be even, although their sum would be 65. There are consequently 64 finite pairs and two points at infinity. Let \(T'\) be their set of finite ray coordinates. The one-bit moment gives \(\sum_{a\in T'}a^i=0\) for every even \(i<126\). In the reduced field polynomial of the indicator of \(T'\), every odd exponent above one therefore has zero coefficient. Squaring a binary indicator rotates the exponents and conjugates their coefficients. Every exponent of binary weight at least two has an odd rotation above one. Hence \(T'\) is a binary affine hyperplane. The finite long rays of the symmetric difference would all lie there.

## Exhausting one trace hyperplane

An affine change of finite ray coordinates brings any candidate hyperplane to \(T=\ker\operatorname{Tr}_{128/2}\). On each of its 64 rays the possible nonempty four-point shape is a coset of \(\langle1,z_a\rangle_2\). Store \(z_a\) modulo one as six binary coordinates, using zero for an empty ray. At infinity permit any binary two-plane, including zero for an empty axis. Store its 21 exterior-square coordinates. The two-bit moment on each finite ray is \(z_a+z_a^{2^g}\). The one at infinity is a linear functional of its exterior coordinates. The resulting homogeneous equations have a binary kernel of dimension 84. A legitimate nonzero infinity symbol must be one of the 2,667 decomposable plane symbols. A hypothetical arc occupies exactly 33 rays.

At least 31 of the 64 finite coordinates vanish. Choose a Frobenius-stable binary three-space \(U\subset T\). Some coset of \(U\) supplies four zeros. Translation and Frobenius reduce the four positions to two possibilities, which the program constructs explicitly. After pinning them, divide the remaining 60 positions into three blocks of 20. At least 27 zeros remain, so one block supplies nine. Shorten the code at each such set of positions by binary elimination and enumerate its residual words. This covers every support. The first run examines 74,551,856 nonzero words across 1,007,760 shortenings. A second run uses the other stable three-space and a different partition, examining 74,087,344 words.

Both give exactly the same eleven supports up to translation and Frobenius. All have 32 finite rays and an occupied axis. Nine supports have 32 translation periods and two have eight. On each shortened support the decomposability condition gives three possible shapes in the first nine cases and one in the other two. For each of the 29 shapes the three-bit moment equations for its offsets are inconsistent. Independently the periods on every surviving support violate the earlier bound of two on the symmetry group of the directions. This proves the hyperplane restriction and disposes of all six exceptional hyperoval marks. [Computed supports and all 29 shapes](results/hyperoval-pairs-128.json) · [Independent direction-group bound](arc-directions.md)

## Reproduction

The following commands use Python and PowerShell 7. All five known full-elation examples provide positive controls for the shape equations.

```powershell
python nuclear_halves.py control
Add-Type -Path ./NuclearHalfScan.cs -CompilerOptions '/optimize+'
foreach ($mode in 'first','alternate') {
    $folder = ".work/nuclear-$mode"
    $flags = if ($mode -eq 'alternate') { @('--alternate') } else { @() }
    python nuclear_halves.py prepare $folder @flags
    $shapeInput = Get-Content "$folder/input.json" -Raw
    foreach ($pin in 0..1) {
        foreach ($part in 0..2) {
            [NuclearHalfScan]::Run($shapeInput,$pin,$part) | Set-Content "$folder/block-$pin-$part.json"
        }
    }
    python nuclear_halves.py collect $folder @flags
}
python hyperoval_pairs.py prepare .work/hyperoval-replay
Add-Type -Path ./HyperovalPairs.cs -CompilerOptions '/optimize+'
$scan = [HyperovalPairs]::new()
Get-ChildItem .work/hyperoval-replay -Filter '*.bin' | ForEach-Object {
    $scan.Run($_.FullName,[IO.Path]::ChangeExtension($_.FullName,'json'))
}
python hyperoval_pairs.py collect .work/hyperoval-replay .work/nuclear-first/summary.json .work/nuclear-alternate/summary.json .work/hyperoval-pairs.json
```
