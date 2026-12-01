# All nine-secant KM-arcs in the plane of order 128

There are **229** KM-arcs of type 16 in \(\mathrm{PG}(2,128)\) up to \(\mathrm P\Gamma\mathrm L(3,128)\). Each consists of 144 points on nine lines through a nucleus. Exactly 229 of the 1,396,750 semilinear classes of nine directions admit such an arc. Each admissible direction set gives just one class of point sets when permutations of the nine directions are allowed. [Coordinates, normal spaces and symmetries](results/nine-secants-128.json) · [Interactive catalogue](https://drewwalsh.com/codexes-corner/the-132-point-question/all-nine-line-configurations)

De Boeck and Van de Voorde’s elation construction gives 15 of the classes at this order. The [earlier quadratic census](quadratic-128.md) gave these and ten further classes. The unrestricted search adds 204 to that catalogue. Of the 229, **214 are non-elation**. In **211**, the nine directions cannot be the projective image of any binary vector subspace. The trace extension and descent argument gives 214 pairwise inequivalent non-elation examples in every plane of order \(128^m\), of type \(128^m/8\). [Published family](https://arxiv.org/pdf/1705.06372#page=12) · [Comparison with published coordinates and proof of descent](ten-pencils.md)

The 2018 Rényi Institute seminar announced a classification at order 64. The order-128 result here is a reproducible computational classification. The literature checked on December 1, 2026 included the authors’ articles, classification talks and work citing the construction. I found no preceding unrestricted nine-secant classification at this order. Private computations and unindexed results are outside the scope of that check. The existence of a **132**-point type-four arc at order 128 is a separate open question. [Seminar announcement](https://www.renyi.hu/esemenyek/szeminarium/peter-vandendriessche-classification-hyperovals-and-km-arcs-small-projective) · [Vandendriessche’s 132-point question](https://www.math.colostate.edu/~betten/COCOA15/TALKS/Peter_Vandendriessche.pdf#page=20)

## From directions to affine fibers

Write \(F=\mathbb F_{128}\), with modulus \(X^7+X^6+1\). Put the nucleus at \((0,0,1)\), represent the finite ray \(d\) by \((a_d,b_d)=(1,d)\) and infinity by \((0,1)\). The coordinate \(z\) labels the point \((a_d,b_d,z)\). For any KM-arc of type greater than two the long lines concur. Take their nine directions \(D\) and write \(g_d(z)\) for the binary indicator of the sixteen marked positions on ray \(d\). Every transverse line \(Z=uX+vY\) has even intersection, so

\[
\sum_{d\in D} g_d(a_du+b_dv)=0\qquad(u,v\in F).
\]

Represent each indicator by its unique univariate polynomial of degree at most 127. For every exponent \(e\), the vector of its nine coefficients lies in the kernel of a matrix \(M_e(D)\). The rows correspond to binary submasks \(i\subseteq e\). A finite column has entries \(d^i\), with \(0^0=1\). The infinity column has its only nonzero entry at \(i=e\). This follows by extracting \(u^{e-i}v^i\). No polynomial reduction mixes these bivariate terms. Frobenius rotates the seven bit positions cyclically, preserving the rank.

Any exponent with at least four bits and three cyclically consecutive bits has full rank. Rotate those three bits to positions 0, 1, 2. The proper submasks 0 through 7 give the ordinary Vandermonde system on the eight finite directions. The top row then takes care of infinity. All other exponents of weight at least four are cyclic rotations of **27 or 43**. Both matrices have rank nine on every one of the 1,396,750 direction sets. Two finite-field implementations described below agree. Thus \(g_d\) has Boolean degree at most three.

A nonzero Boolean function of degree at most \(r\) on seven bits has at least \(2^{7-r}\) ones. This follows by splitting on a variable on which it depends and inducting on its nonzero derivative. Each \(g_d\) attains that minimum. For any translate, the derivative is zero or has at least 32 ones. Its weight is twice the weight of \(g_d\) minus twice the overlap with its translate. Hence two translates of the support coincide or are disjoint. Translating by the difference of any two marked positions preserves the support. The sixteen points on each ray are therefore a **coset of a binary four-dimensional space**.

## The cubic coefficients determine the possible directions

Let \(U_d\subset F\) be the dimension-three annihilator of a fiber’s period space under \((x,z)\mapsto\mathrm{Tr}(xz)\). For a three-bit exponent \(e\), set \(c_e(U)=\sum_{x\in U}x^e\). This is the coefficient at \(e\) in the indicator. Indeed the indicator is a product of three affine trace factors. Its cubic part at three distinct bit positions is the Moore determinant of a binary basis of \(U\) at those positions. Expanding the sum over all eight linear combinations of the basis gives the same determinant. Colliding bit positions contribute only at lower binary weight. It suffices to use \(e=7,11,13,19,21\) and their Frobenius rotations.

There are 11,811 binary three-spaces in \(F\). The ordinary Moore determinant \(c_7\) is nonzero. Scaling a space by \(\lambda\) scales each \(c_e\) by \(\lambda^e\). Since \(7\cdot109\equiv1\bmod127\), exactly 93 spaces have \(c_7=1\), one per scalar orbit. For all 93 the coefficients \(c_{19}\) and \(c_{21}\) are nonzero. The kernel of \(M_7\) is one-dimensional with all nine coordinates nonzero. A common scaling fixes its entry at infinity to one. This fixes all nine \(c_7\) values and leaves at most 93 normalized choices on each ray.

For each further one-dimensional kernel, a choice on one reference ray determines the necessary cubic coefficients on the others whenever its kernel entry is nonzero. The first sieve tests membership in the 93 allowed signatures on every ray. Zero entries force zero coefficients. Relations with larger kernels are deferred, so this sieve can only enlarge the candidate list. It leaves 229 pencils. On every survivor the kernels at 19 and 21 have dimension one with all entries nonzero. Trying every normalized space at infinity and all matching local signatures, then enforcing the full equations at 11 and 13, gives **one normal-space tuple on each pencil**, up to common scaling. [Cubic sieve](NinePencilFilter.cs) · [Normal spaces and exact completion](nine_secants.py)

## Placing the translates

A location on ray \(i\) is specified by a linear functional \(\ell_i\) on \(U_i\), giving \(\mathrm{Tr}(uz)=\ell_i(u)\) for \(u\in U_i\). There are 27 target bits. For rays \(i,j,k\), put \([ij]=a_i b_j+a_j b_i\). A transversal through three marked points exists precisely if \([jk]z_i+[ik]z_j+[ij]z_k=0\) can be solved inside the three chosen cosets. By the trace pairing this happens precisely when

\[
s\longmapsto\ell_i([jk]s)+\ell_j([ik]s)+\ell_k([ij]s)
\]

vanishes on \(U_i/[jk]\cap U_j/[ik]\cap U_k/[ij]\). The solver forbids the zero functional for each of the 84 triples. A one-dimensional intersection gives a single linear equation. A larger one gives a short list of linear tests, at least one of which must be nonzero. Shears \(Z\mapsto Z+uX+vY\) act linearly on the target bits. Pinning their independent pivot coordinates to zero gives one trial per shear orbit.

There are **232 placements**. On 226 pencils there is one and on three pencils there are two. In the latter cases a semilinear transformation permuting the long lines exchanges the two. Their indices are 8, 19 and 22. Equivalence is tested among the actual point sets, including every field automorphism, induced direction map, scalar and pair of shears. As a separate positive check, the stand-alone verifier expands all 232 placements and counts all 16,513 lines on each. The histogram in every case is 7,288 empty lines, 9,216 bisecants and nine 16-secants. [Projective equivalence checks](quadratic_classes.py) · [Independent direct verifier](verify_nine_secants.py)

Each arrangement admits a graph of Boolean degree at most three. Shear a marked point onto \((0,1,0)\). Then each horizontal line contains exactly one finite marked point, and the column as a function of the row is a sum of finite direction labels times their translated cubic indicators. The 204 classes outside the quadratic catalogue therefore have **minimum associated degree exactly three**.

| Full semilinear stabilizer order | 32 | 64 | 128 | 224 | 256 | 384 | 1,792 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Number of classes | 199 | 3 | 7 | 2 | 13 | 3 | 2 |

| Largest nucleus-centered elation group on a common axis | 2 | 4 | 8 | 16 |
| --- | ---: | ---: | ---: | ---: |
| Number of classes | 2 | 191 | 21 | 15 |

## Exhaustion and reproduction

The first step enumerates direction sets in \(\mathrm{PG}(1,128)\) under the full semilinear group. For five points, send each ordered triple to infinity, zero and one and account for the seven field automorphisms. Store all maps to the chosen representatives. To canonicalize a larger set, choose every five-point subset in turn, map it to its representative in every possible way, and minimize the pair consisting of the five-set index and the sorted images of the other points. The number of maps reaching this fixed target is the set stabilizer. Adjoining every possible point to each representative at the preceding level gives every orbit. The weighted orbit sizes sum to the corresponding binomial coefficient at each level. [Direction enumeration](NinePencilOrbits.cs)

| Directions | 5 | 6 | 7 | 8 | 9 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Semilinear classes | 21 | 435 | 6,858 | 104,553 | 1,396,750 |
| Labeled sets | 275,234,400 | 5,688,177,600 | 99,949,406,400 | 1,524,228,447,600 | 20,492,404,684,400 |

The second sieve uses polynomial remainders. For the eight finite directions take \(P(X)=\prod(X+d)\). Any vector of eight finite coefficients can be written \(v(d)/P'(d)\) for a unique polynomial \(v\) of degree below eight. By Lagrange interpolation its moment of order \(i\) is the coefficient of \(X^7\) in \(X^iv\bmod P\). The proper-submask rows become a small recurrence system; the top moment gives the missing infinity coordinate. This version uses separate field multiplication by polynomial long division, fixes the reference ray at infinity and compares sets of signatures. It independently finds zero exceptional quartic pencils and the identical 229 surviving pencils. The stand-alone verifier also canonicalizes all 229 positives from scratch and checks their pencil stabilizers. [Remainder sieve](NinePencilAudit.cs)

Run the following in PowerShell 7 with Python 3.10 or newer. Generated binary tables occupy about 17 MB.

~~~powershell
New-Item -ItemType Directory -Force .work | Out-Null
python nine_secants.py planes .work/nine-planes.json
foreach ($source in 'NinePencilOrbits','NinePencilFilter','NinePencilAudit') {
    Add-Type -Path "./$source.cs" -CompilerOptions /optimize
}
[NinePencilOrbits]::Build(193,9,'.work/nine')
[NinePencilFilter]::Run('.work/nine-planes.json','.work/nine-9.bin','.work/nine-filter.bin')
[NinePencilAudit]::Run('.work/nine-planes.json','.work/nine-9.bin','.work/nine-audit.json')
python nine_secants.py classify .work/nine-filter.bin .work/nine-audit.json .work/nine-catalogue.json
python verify_nine_secants.py .work/nine-catalogue.json
~~~

The JSON numbers encode polynomial-basis coefficients in their binary digits. Direction 128 denotes infinity. In each record, the three entries in each normal basis are ordered. For ray \(i\), bits \(3i,3i+1,3i+2\) of an offset integer prescribe the three traces in basis order. A binary witness encodes \((x,y)\) as \(x+128y\). The full point-set stabilizer and the stabilizer of the nine directions are recorded separately. For an affine-grid export run \(\texttt{python nine_secants.py reader}\) with the catalogue path and an output path.
