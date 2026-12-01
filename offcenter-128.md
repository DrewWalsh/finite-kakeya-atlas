# Every involution must be centered at the four-nucleus

If a type-four KM-arc exists in \(\mathrm{PG}(2,128)\), every involution in its projective semilinear stabilizer has its center at the nucleus. Consequently its full group is trivial, cyclic of order two, or cyclic of order four. The unrestricted existence problem remains open. [Earlier bound on the group](arc-directions.md) · [All 60,543 normalized cases](results/offcenter-128.json)

## The two fixed points on the axis

An involution is linear since the field automorphism group has odd order seven. In characteristic two, a nonidentity projective involution in dimension three is an elation. Its fixed points constitute the axis, a line containing its center \(P\). Suppose \(P\ne N\), where \(N\) is the nucleus common to the 33 four-secants. The involution fixes \(N\) and permutes those 33 lines. Their unique possible fixed member is the line \(PN\), so that line is a four-secant. The center \(P\) cannot be a marked point. Each other line through \(P\) would then have to contain exactly one further point, but all its points away from the axis occur in pairs.

Choose this axis as infinity, with \(P\) vertical and \(N\) horizontal. Normalize the elation to \((x,z)\mapsto(x,z+1)\). Every occupied vertical line is a bisecant, so the 128 affine marks have the form
\[
  (x,t_x),\ (x,t_x+1),\qquad x\in B,\quad |B|=64 .
\]
The four marked slopes at infinity form a set \(C\subset F^\times\), for \(F=\mathbb F_{128}\). A horizontal line holds either zero or four marks. On every four-secant the normalized last coordinates of the four marks add to zero, by the Vandermonde argument in the [maximal-host calculation](maximal-hosts.md#necessary-restrictions-on-an-even-subset). In particular the four column positions on an occupied horizontal line form an affine binary plane. On the axis at infinity, coordinates measured from the horizontal nucleus are \(1/c\), so \(\sum_{c\in C}1/c=0\).

## Why the 64 columns are a hyperplane

For binary-disjoint \(i,j\), with \(j>0\) and \(i+j\le127\), parity on nonvertical lines implies
\[
 \sum_{x\in B} x^i \big(t_x^j+(t_x+1)^j\big)
  =\begin{cases}\sum_{c\in C}c^j & i+j=127,\\0 & i+j<127.\end{cases}
\]
This follows by expanding the power sums of intercepts at each slope. [Detailed coefficient identity](elation-128.md#the-coordinates-forced-by-an-elation-group)

Take \(j=1\). For \(0\le k\le62\), \(\sum_B x^{2k}=0\). Squaring is injective, so \(\sum_B x^k=0\). In the unique degree-at-most-127 indicator polynomial of \(B\), the coefficient at exponent \(127-k\) is that power sum. Thus its degree is at most 64. The indicator is Boolean. Squaring modulo \(X^{128}-X\) rotates the seven bits of every positive exponent. Any exponent with at least two bits has a rotation exceeding 64. Its coefficient must vanish. Only a constant and powers of two remain, so the indicator is affine binary linear. A translation and scaling of \(x\) put \(B=\ker\operatorname{Tr}\).

The normalized indicator is \(1+\operatorname{Tr}(X)\), with coefficient one at exponent 64. Hence \(\sum_B x^{63}=1\). The top \(j=1\) equation now gives \(\sum_C c=\sum_B x^{126}=1\). Exactly 651 four-subsets of the 127 nonzero elements meet the sum and reciprocal-sum requirements. Frobenius reduces them to 93 representatives. Translate a marked affine point to \((0,0)\) while preserving \(B\). Its horizontal row contains a binary plane \(H\subset B\) through zero. There are 651 such planes. Fix a representative of \(C\), and retain every \(H\). If \(1/c\in H\), then the line from \((0,0)\) to \((1/c,1)\) also meets the mark of slope \(c\) at infinity. This is impossible on a transverse bisecant.

## Local moments at a marked point

Use even integer representatives for \(t_x\) in the polynomial field basis with modulus \(X^7+X^6+1\). The six-bit labels are \(t_x/2\) in integer encoding, which selects one representative from each pair. At \(j=3,5,9\) the global power identity is affine binary linear in these labels. The dimensions are 161, 77 and 63. The local equations at the same exponents preserve dimension 63. Summing the coordinate XORs of the horizontal rows whose labels have a given bit set reduces the dimension to 62. Pinning \(t_0=0\) leaves 56.

From \((x,t_x)\), the two marks in another column \(a\) have slopes
\[
  (t_x+t_a)/(x+a),\quad(t_x+t_a+1)/(x+a).
\]
Each finite slope outside \(C\) occurs once, with horizontal slope occurring three times. Every slope in \(C\) is absent. The two extra horizontal contributions cancel. For each of \(j=7,11,13,19,21\) the sum of the \(j\)-th powers of these 126 slopes is \(\sum_C c^j\), since the field-wide power sum is zero. Taking a first difference of a binary-weight-three power leaves a polynomial of binary degree at most two in the labels. Summing \((1,x)\) over the horizontal rows having two specified label bits set gives additional quadratic equations from cardinality parity and coordinate XOR. Altogether there are 2,360 binary output coordinates.

On the 56 parameters, the constant, linear and mixed coefficients are recovered exactly by evaluation at zero, single basis vectors and pairs. The mixed terms span 320 output dimensions. Across the 93 cases all coefficients span 356. The Python implementation computes two actual slopes and raises them to powers. A separate C# implementation factors out the denominator before taking powers. The full 2,018,107-byte coefficient files agree.

## Exhaustive elimination

For each surviving \((H,C)\) require \(t_x=0\) for \(x\in H\). This leaves 38 parameters. Write the resulting quadratic equation as a binary vector \(b+Lu+Q(u)=0\). Project \(b+Lu\) modulo the span of the mixed coefficients. Every solution must lie in the resulting affine linear solution space. Substitute this entire space into the original quadratic equation, retaining all mixed terms, then repeat. An inconsistent projection is a contradiction. In the table, the number is the count of successful dimension reductions before an inconsistent projection.

| Reason | Normalized cases |
| --- | ---: |
| A marked infinity direction already meets two affine marks | 5,450 |
| Contradiction after two reductions | 42,998 |
| Contradiction after three reductions | 11,557 |
| Contradiction after four reductions | 538 |
| Total | 60,543 |

All cases terminate with a geometric or algebraic contradiction. The record gives one symbol per case and names every infinity set and horizontal plane. A second pass reverses the 56 generators and produces the same symbol at every position. At order 16 a genuine 20-point example with an off-center elation passes the normalization, the global moments and every individual slope check. Direct incidence gives 108 empty lines, 160 bisecants and five four-secants.

The previous group bound is four and the subgroup of nucleus-centered elations has order at most two. A group of order four with three involutions is therefore impossible. This proves the stated cyclic alternatives.

## Reproduction

Python 3.10 or later suffices. The second scan is an optional basis-order check. [Field equations](offcenter_moments.py) · [Elimination](offcenter_elations.py) · [Direct checks](verify_offcenter.py)

~~~sh
python offcenter_elations.py prepare .work/offcenter-run
python offcenter_elations.py scan .work/offcenter-run
python offcenter_elations.py scan .work/offcenter-run --reverse
python offcenter_elations.py collect .work/offcenter-run .work/offcenter-record.json
python verify_offcenter.py --record .work/offcenter-record.json --folder .work/offcenter-run
~~~

To compare the two complete coefficient files, add the following in PowerShell 7.4 or later.

~~~powershell
python verify_offcenter.py --folder .work/offcenter-run --native-input .work/offcenter-run/native.json
Add-Type -Path ./OffcenterMoments.cs -CompilerOptions /optimize
[OffcenterMoments]::Build('.work/offcenter-run/native.json','.work/offcenter-run/native.bin')
Get-FileHash .work/offcenter-run/quadrics.bin,.work/offcenter-run/native.bin
~~~
