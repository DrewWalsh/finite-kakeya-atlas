# No 132-point even subset of a Mathon maximal eight-arc at order 128

A maximal eight-arc in \(\mathrm{PG}(2,128)\) is a set of 904 points on which every projective line cuts out zero or eight points. **None of the 201 proper Mathon classes or the 15 Denniston classes contains a 132-point set meeting every line evenly.** The three Denniston maximal four-arcs also contain no such subset. This rules out a construction of a type-four KM-arc by selecting points inside any member of these families. Unrestricted existence remains open. [All host parameters and counts](results/maximal-hosts-128.json) · [The original existence question](elation-128.md)

At smaller orders this construction can work. The degree-four maximal arc used as a control at order eight contains 63 subsets of twelve points. Each has precisely three four-secants. De Clerck, De Winter and Maes previously classified the proper degree-eight Mathon hosts at order 128, including two exceptional Singer arcs and 199 normal arcs. Their theorem counts the hosts themselves. The calculation here tests all their even subsets of the specified size. [Published classification, Lemmas 4.1–4.2 and Theorem 4.1](https://arxiv.org/pdf/1010.1279#page=11) · [Positive controls](verify_maximal_hosts.py)

## Necessary restrictions on an even subset

Suppose \(S\) is an even set of 132 points. Through any marked point every one of the 129 lines contains at least one more mark. There are 131 other marks to distribute, and each count of other marks is odd. Exactly one of the 129 counts is three and all the others are one. Thus \(S\) is a type-four KM-arc. Its 33 four-secants meet in the nucleus \(N\), which is outside the arc. [Concurrence theorem](https://www.dma.unina.it/Fq13/Presentations/Media/DeBoeck_Fq13.pdf#page=5)

Coordinate positions on each ray from \(N\) sum to zero in the field. To see this, choose one occupied ray as infinity and take unit representatives \((1,d)\) on the other 32 occupied rays and \((0,1)\) on infinity. For ray \(i\) let \(g_i(z)\) indicate membership at the normalized last coordinate \(z\). Parity gives \(\sum g_i(a_i u+b_i v)=0\) for all transverse lines. The coefficient of \(z^{126}\) in \(g_i\) equals the field sum of its marked positions, by expanding \(1+(z+w)^{127}\) for each marked \(w\). The binary submasks \(0,2,\ldots,62\) of 126 give an invertible Vandermonde system on the squares of the 32 finite directions. The row at 126 gives the remaining infinity coordinate. All 33 sums therefore vanish. In particular the four positions in any occupied row form a coset of a binary plane.

The membership bits at the 904 host points obey one binary parity equation per line. For each proposed nucleus add seven binary equations per ray for the field-valued coordinate sum and set the membership of the nucleus to zero. Every desired subset survives these linear restrictions. When the resulting space is small, expand every word and count its marked points directly.

## Obtaining every proper host

Use \(F=\mathbb F_2[X]/(X^7+X^6+1)\). In homogeneous coordinates \((X,Y,Z)\) write the seven conics as

\[
  \alpha_\lambda X^2+XY+Y^2+\lambda Z^2=0
  \qquad(\lambda\in W\setminus\{0\}).
\]

Here \(W\) is a binary three-space. Choose a binary two-space \(H\subset W\), put \(\alpha_\lambda=1\) on \(H\setminus\{0\}\), and put \(\alpha_\lambda=1+c/\lambda\) on the other four elements. The nonzero parameter \(c\) satisfies \(\mathrm{Tr}(c/\lambda)=\mathrm{Tr}(c/\mu)\) for those four elements. Indeed, two conics intersect on a ray exactly if the quadratic in \(Y/X\) obtained by eliminating \(Z^2\) has a root. Its trace test gives precisely these equalities. The program also checks the 904 distinct points and every projective line against the maximal-arc property.

There are three choices of \(H\) up to scaling and Frobenius. For each, the program finds 465 marked extensions. To recognize a change of the marked four-arc, try every two-space \(H'\subset W\). Write \(L(\lambda)=\lambda(\alpha_\lambda+1)\). On \(H'\), interpolate \(L(\lambda)=p\lambda+v\lambda^2\). The three conics are disjoint, so \(\mathrm{Tr}(p)=0\). The change \(Y\mapsto Y+AX,\ Z\mapsto Z+BX\), with \(A^2+A=p\) and \(B^2=v\), removes these two terms. A field automorphism and scalar put \(H'\) back on its chosen representative. The residual linear map vanishes on \(H'\) and has one constant value on \(W\setminus H'\).

These identifications exhaust equivalences. The seven conics are intrinsic, since any different conic can meet their union in at most 28 points, plus the common nucleus. The common nucleus and the intersection of the seven Denniston lines are fixed by every equivalence. Once the marked four-arc is standardized these are \((0,0,1)\) and \((0,1,0)\), and its external pencil line is \(Z=0\). A map fixing these data acts, after Frobenius and a common scalar, by \(Y\mapsto A X+Y,\ Z\mapsto BZ\). The coefficient of \(Y^2\) and the fixed conic coefficient give \(A^2+A=0\). Its effect on the parameters is exactly the stated scaling. Equivalently the computation produces 201 distinct semilinear classes, the full published number. Two canonical records occur once among the marked extensions and 199 occur seven times. Substitution of the authors’ independently tabulated Singer equations gives exactly records 138 and 201. [Geometric characterization of the hosts](https://arxiv.org/pdf/1003.2080) · [Construction and normalization code](maximal_hosts.py)

## The 201 searches

Each full even subcode has binary dimension 105. Use an exterior line \(Z=kX\) through the distinguished point \(P=(0,1,0)\) as the affine line at infinity. The elation \((x,y)\mapsto(x,y+x)\) preserves the host and pairs equivalent proposed nuclei. The table counts the nuclei with their full orbit sizes. It covers \(201\cdot16,513=3,319,113\) cases.

| Dimension after radial equations | Nuclei across the 201 hosts | Treatment |
| ---: | ---: | --- |
| 0 | 3,114,528 | Only the empty word |
| 1 | 24,288 | All words checked |
| 8 | 180,096 | All words checked |
| 53 | 201 | The distinguished point \(P\) in each host |

At \(P\), precisely 113 rays meet the host, with eight available points on each. A 132-point subset can occupy only 33 of them. Divide the rays into four groups of 29, 28, 28 and 28. At least one group has at most eight occupied rays. For each group the program constructs a list of 17-ray erasures such that every eight-subset of the group is disjoint from some listed erasure. The completeness check indexes **every eight-subset**, including those never used to generate a new erasure. A smaller occupied set extends to an eight-subset. There are 61,687 erasures for 29 rays and 109,418 for 28.

Set all membership bits on the erased rays to zero, take the binary kernel and examine its remaining words. Erasures with a shared prefix reuse the same linear elimination. A sufficiently small intermediate kernel is checked immediately. Over all 201 hosts the search expanded **449,231,700** nonzero parameter vectors with repetitions across erasures. None has weight 132. Four separate weight-132 words were also planted in a copy of one code, chosen so that each forces the search to use a different one of the four groups. All four were recovered. [Nucleus search](MathonNuclei.cs) · [Erasure cover and weight search](MathonCenter.cs)

## Denniston hosts

Choose a binary subspace \(U\) of the field, and take all \((x,y)\) with \(x^2+xy+\delta y^2\in U\), where \(\mathrm{Tr}(\delta)=1\). The three scalar-and-Frobenius representatives give the degree-four hosts when \(\dim U=2\). There are 15 representatives when \(\dim U=3\). For each degree-four host the full even code has dimension 17, so all its words can be checked immediately. [Denniston construction and equivalence criterion](https://arxiv.org/pdf/1003.2080#page=3)

For degree eight the code has dimension 133. The displayed quadratic form is a norm from the quadratic field extension. Its norm-one multipliers act transitively on every nonzero norm layer, and transitively on the points at infinity. The points \((x,0)\) therefore represent every finite nucleus orbit, and one extra trial covers the line at infinity. The finite radial codes have dimension at most one and contain no word of weight 132.

At the remaining nucleus the radial code has dimension 95. Each of the 113 nonempty rows is an affine binary three-space. Indeed fixing \(y\) leaves the binary linear map \(x\mapsto x^2+xy\), with an affine preimage of \(U+\delta y^2\). Parity and the zero coordinate sum force the restriction of a word to each row to be empty, full, or an affine plane of size four. Its indicator is thus affine linear on the row. Dropping its constant leaves a three-bit linear part, nonzero exactly on the rows of size four. These row symbols form a binary code of dimension 66. One of four groups contains at least 20 of the 80 zero rows. Shortening on every such 20-subset and testing all remaining row-symbol words gives 290,089,800 terminal spaces and 19,475,356,792 nonzero trials across the 15 hosts. No word has 33 nonzero symbols. [Three-bit row search](DennistonShapes.cs)

## Reproduction

PowerShell 7.4 or later and Python 3.10 or later suffice. An empty output directory gives a fresh run. The native searches save completed host results individually, so an interrupted run can continue in the same directory with unchanged inputs.

~~~powershell
python maximal_hosts.py prepare .work/hosts
foreach ($source in 'MathonNuclei','MathonCenter','DennistonShapes') {
    Add-Type -Path "./$source.cs" -CompilerOptions /optimize
}
[MathonNuclei]::ScanDirectory('.work/hosts','.work/hosts/field.json',0,201)
[MathonCenter]::Run('.work/hosts',0,201)
[DennistonShapes]::Run('.work/hosts',0,15)
python maximal_hosts.py collect .work/hosts .work/host-results.json
python verify_maximal_hosts.py --catalogue .work/host-results.json
python verify_maximal_hosts.py --plant .work/hosts .work/host-controls
[MathonCenter]::Run('.work/host-controls',0,1)
python verify_maximal_hosts.py --check-planted .work/host-controls
~~~
