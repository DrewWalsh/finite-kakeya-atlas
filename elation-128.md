# Can 132 points meet every line zero, two or four times?

In the Desarguesian projective plane of order 128, can one choose 132 points so that every projective line meets the set in zero, two or four points? Such a set is a KM-arc of type four. **The unrestricted existence question remains open in this investigation. There is no such arc of elation type.** In particular there is no translation example, or binary rank-seven 2-club in the corresponding projective line.

Vandendriessche explicitly proposed an order-128 search using an order-four elation group and an additive set of directions. His published construction settles existence at order 64. De Boeck and Van de Voorde later constructed two type-eight arcs at order 128 and proposed a structural conjecture about the directions of elation KM-arcs. Napolitano, Polverino, Santonastaso and Zullo ask whether the degree-five nonexistence of rank-\(n\) 2-clubs extends to all \(n\ge5\). The argument here gives the binary degree-seven case and excludes a larger symmetry class. [Order-128 research question, slide 20](https://www.math.colostate.edu/~betten/COCOA15/TALKS/Peter_Vandendriessche.pdf#page=20) · [Order-64 solution](https://doi.org/10.37236/6057) · [Elation KM-arcs, Remark 3.11 and §5](https://arxiv.org/pdf/1705.06372#page=10) · [The club question, §9](https://arxiv.org/pdf/2209.13339#page=26)

A December 2026 check of the original papers, their indexed citing articles and recent preprints located the proposed search, but no published resolution of unrestricted existence at 128. The 2015 slides report a search in progress. The 2017 journal paper states its existence result through 64. The later work on polar coordinates develops power-sum criteria and examples. The October 2026 covering-radius paper treats binary club computations at degree six. These are prior contributions to the problem. [Power sums for KM-arcs](https://arxiv.org/abs/2007.05908) · [Rank-metric applications and the degree-six computations](https://arxiv.org/abs/2610.11926) · [2026 review of regular fat linear sets](https://doi.org/10.1007/s10623-026-01926-7)

## The coordinates forced by an elation group

Write \(F=\mathbb F_{2^h}\), \(q=|F|\). Four-secants to a KM-arc of type four concur at its nucleus \(N\). A full elation group acts transitively on the four affine members of each four-secant distinct from its axis. Its axis can be chosen as the line at infinity, with \(N\) the vertical direction. In coordinates its elements add \(s\) to \(z\) in the affine plane \((a,z)\), for \(s\) in one fixed two-dimensional binary space \(H\subset F\). The affine fibers are
\[
 \{(a,B_a+s):s\in H\},\qquad a\in A,\qquad |A|=q/4.
\]
Four additional points at infinity have nonvertical slopes forming a set \(C\subset F\). This coordinate description is De Boeck and Van de Voorde's Lemma 2.1. [Elation coordinates](https://arxiv.org/pdf/1705.06372#page=4)

Write \(p_i(x)=x^{2^i}\) for \(0\le i<h\). If \(I\) is a set of indices, write \(e(I)=\sum_{i\in I}2^i\). Every nonvertical line meets the projective set evenly. Hence the polynomial
\[
 \sum_{a\in A}\ \sum_{s\in H}(B_a+s+ma)^k
\]
is zero for \(0\le k<q-1\), and equals the indicator of \(C\) at \(m\) for \(k=q-1\). Indeed, summing the intercept to the \(k\)-th power counts each intercept value an even number of times for \(m\notin C\), and an odd number of times for \(m\in C\). The sum of those powers over the field is zero below \(q-1\) and one at \(q-1\). Take the coefficient of \(m^i\) for disjoint bit masks \(i,j\) with \(i+j=k\). It is
\[
 \sum_{a\in A}a^i\sum_{s\in H}(B_a+s)^j
 =\begin{cases}
 0&i+j<q-1,\\
 \sum_{c\in C}c^j&i+j=q-1,\quad j>0 .
 \end{cases} \tag{1}
\]
The top-degree case uses the reduced indicator polynomial \(\sum_{c\in C}[1+(m+c)^{q-1}]\). Binomial coefficients with disjoint bit masks are one in characteristic two.

For two indices \(u,v\), the sum of \((B+s)^{2^u+2^v}\) over \(s\in H\) is independent of \(B\). In a binary basis \(s,t\) of \(H\) it equals
\[
 D_{uv}(H)=p_u(s)p_v(t)+p_v(s)p_u(t).
\]
At a single-bit exponent the sum is zero. Equation (1) at the top degree gives \(\sum_{c\in C}c=0\). Thus \(C\), having four distinct elements, is a coset of a binary plane. A shear \(z\mapsto z+ma\) makes it a subspace.

The [all-degree proof](type-four-linear-pencil.md) now establishes the linear pencil for every type-four elation arc and shows that the ratio field must have index at most two. The following direct argument handles that index range. Let \(d=[\mathbb F_2(t/s):\mathbb F_2]\), and suppose \(h/d\le2\). Then \(A\) is a coset of a codimension-two binary subspace. Once translated to a subspace, its annihilator \(L=A^\perp\) under the absolute trace pairing is a scalar multiple of \(H\).

To prove the first assertion, take any exponent \(i\) of binary weight at most \(h-3\). Its complement contains three indices. Among them are two \(u,v\) incongruent modulo \(d\), so \(D_{uv}(H)\ne0\). Using these two indices for \(j\) in (1) gives \(\sum_{a\in A}a^i=0\). The reduced indicator polynomial of \(A\) now has no coefficient with binary weight three or more, by the same coefficient formula with complementary exponents. It is a Boolean quadratic in any binary coordinate system on \(F\). Its weight is \(q/4\). For a translate, the difference of the two indicator functions is affine linear. A nonzero difference has weight at most \(q/2\) by the sizes of the two supports, and at least \(q/2\) by linearity. Hence each translate of \(A\) either equals \(A\) or is disjoint from it. After translating a member to zero this says exactly that \(A\) is a subspace. This proves the linear-pencil assertion from Remark 3.11 of De Boeck and Van de Voorde for type four under the stated degree condition.

For \(L=\langle l_1,l_2\rangle\), the indicator of \(A\) is \((1+\operatorname{Tr}(l_1a))(1+\operatorname{Tr}(l_2a))\). Its coefficient at exponent \(2^u+2^v\) is \(D_{uv}(L)\). Taking the top-degree case of (1) gives
\[
 D_{uv}(C)=D_{uv}(H)\,D_{uv}(L) \quad(u\ne v). \tag{2}
\]
Choose bases for \(H,L\) with ratios \(b,e\), respectively. After invertible diagonal scalings, the matrix on the right of (2) has entries \((p_u(b)+p_v(b))(p_u(e)+p_v(e))\). It is the product \(MJM^\mathsf{T}\), where \(M\) has columns the Frobenius vectors of \(1,b,e,be\), and \(J\) pairs the first column with the fourth and the second with the third. The matrix \(J\) is invertible. Four independent binary field elements would give \(M\) column rank four by the Moore determinant, hence product rank four. The left side of (2) has rank two. Thus \(1,b,e,be\) are binary dependent, and \(e\) is a fractional linear transform of \(b\) over \(\mathbb F_2\). The transform is nonsingular since each ratio is outside \(\mathbb F_2\). This identifies \(L\) up to a scalar with \(H\).

We can scale the first coordinate to make \(A=H^\perp\). Now (2) says \(D_{uv}(C)=D_{uv}(H)^2\) for every pair. Thus \(C=H^2=\{s^2:s\in H\}\). In detail, these are the two-row minors of a matrix whose rows are the Frobenius vectors of a binary basis. Equal minors identify its row space over \(F\); the Moore rank test recovers the same binary span. Finally a vertical translation puts \(B_0=0\).

## Three impossibilities instead of a search over placements

At \(h=7\), every ratio outside the binary prime field has degree seven. The preceding result therefore covers every possible elation group. With field modulus \(x^7+x^6+1\) and binary polynomial coefficients encoded as integers, all 2,667 binary planes lie in three orbits under scalar multiplication and Frobenius. Representatives are \(\langle1,2\rangle,\langle1,6\rangle,\langle1,14\rangle\). After normalizing, 31 offset cosets remain, with five free bits apiece.

Use exponents \(j\) having exactly three bits in (1). Expansion over the four points of \(H\) shows that its inner sum is affine linear in \(B_a\). Terms containing two or three factors involving \(B_a\) leave at most one power-of-two factor of \(s\) and sum to zero. Over the binary field the resulting systems have coefficient rank 145 on 155 unknowns for all three groups. In every case the augmented rank is 146.

A separate, shorter check dispenses with linear elimination. For each group the [certificate](results/elation-128.json) lists 22 or 23 equations of (1), each with a bit mask specifying a binary linear functional on its field value. Their sum must be one, whereas its value is zero for *every* choice of the offsets. The [independent checker](verify_elation.py) verifies the value by trying each possible offset at each individual fiber. This suffices because each term is a sum of independent one-fiber contributions. It also enumerates the possible groups, the trace-annihilator planes, and the minors in (2) directly in the field.

Run **python verify_elation.py** to check all three contradictions. The checker uses ordinary polynomial multiplication modulo the displayed polynomial and has no package dependencies. The [equation generator](elation_moments.py) regenerates the result with **python elation_moments.py 128 --certificates**. At 32 and 64 the same program returns actual arcs on compatible choices of \(A,H,C\), checking every transverse line. Its test there is restricted to the stated normalization; the order-128 argument proves why every elation candidate at that order has the normalization.

## Testing a pencil without a symmetry assumption

There is also a converse at order 128. Suppose any type-four KM-arc has a four-secant which, as the line at infinity, makes its other 32 four-secants an affine binary subspace of directions. It would have to be an elation KM-arc. Consequently **no 132-point solution has such a pencil**, even if no symmetry was assumed in the choice of directions.

In fact let the extension degree be arbitrary, and let \(A\) be an affine binary subspace of codimension two. Translate it through zero and let \(L=A^\perp\). It suffices that the ratio of a basis of \(L\) is outside \(\mathbb F_4\). Write \(V_a\) for the four ordinates on a selected vertical line. First use the single-bit exponent \(j=1\) and \(i=0,2,\ldots,2(|A|-1)\) in (1), with \(V_a\) in place of \(B_a+H\). The top exponent is less than \(q-1\). The Vandermonde matrix on the distinct \(a^2\) is invertible, so \(\sum_{z\in V_a}z=0\) for every \(a\). Thus each \(V_a\) is a coset of a binary plane \(H_a\). This first step works for arbitrary sets of vertical directions.

For \(j=2^u+2^v\), the remaining \(h-2\) coordinate forms \(a\mapsto a^{2^w}\) are linearly independent on \(A\) over \(F\) whenever \(D_{uv}(L)\ne0\). To see this, embed a field element as its row of conjugates. The spans of the rows for \(A,L\) over \(F\) are orthogonal complements, by the trace pairing and the Moore determinant. Projection of the former span onto the remaining columns is invertible precisely when the indicated two-column minor of the latter span is invertible.

Products of all subsets of these \(h-2\) independent linear forms are a basis of the \(F\)-valued functions on the binary space \(A\). In binary coordinates the square of a coordinate equals itself. In each degree the highest-degree terms of the products transform by an exterior power of the invertible change-of-basis matrix, hence invertibly. Ordering by degree proves the claim.

Equation (1) prescribes the sum against \(D_{uv}(H_a)\) for every one of these basis functions. All sums are zero except possibly the product of all the forms. A constant function has just this pattern: all lower-degree sums vanish and the sum of the top product is the nonzero determinant of the forms. Hence \(D_{uv}(H_a)\) is independent of \(a\).

The hypothesis on \(L\) makes both \(D_{01}(L)\) and \(D_{02}(L)\) nonzero. These two minors already determine a binary plane \(H\), since its four elements are exactly the roots of
\[
 X^4+\frac{D_{02}(H)}{D_{01}(H)}X^2+D_{01}(H)X .
\]
All \(H_a\) therefore coincide. This gives the required order-four elation group. At degree seven there is no four-element subfield, so every possible trace annihilator satisfies the hypothesis.

## Two axes through the same nucleus

At order 128 the stabilizer of a candidate can contain at most one nonidentity projective elation centered at the nucleus. Two elations centered there commute. If they have the same axis, their subgroup of order four is the case excluded above. For clarity, that common axis must meet the arc. Otherwise its 33 finite four-point orbits, projected along any transverse slope and taken modulo the translation group, would give 33 entries with every multiplicity even.

If the axes differ, a change of the two homogeneous coordinates transverse to the nucleus puts the generators in the form \(Z\mapsto Z+X,\ Z\mapsto Z+Y\). At an ordinary direction \(a=Y/X\) outside \(\{0,1,\infty\}\) an occupied fiber is a translate of \(\langle1,a\rangle\). At any of the three exceptional directions it is empty or a translate of \(\langle1,t_e\rangle\) in its local coordinate. The four-point zero-sum assertion above applies on every four-secant after a change of coordinates. Encode an empty exceptional direction by \(t_e=0\), and any occupied one by its nonzero class modulo \(\mathbb F_2\).

Now the two-bit instances of (1) are homogeneous **linear** constraints on 126 ordinary membership bits and three six-bit exceptional parameters. For an ordinary \(a\) the minor of its fiber is its membership bit times \(a^{2^u}+a^{2^v}\). The exceptional minor at \(e\) is \(t_e^{2^u}+t_e^{2^v}\). For infinity it goes on the right of the equation only at total degree 127. The [direction-code program](elation_pencil.py) obtains rank 120 on 144 variables. Among its \(2^{24}\) solutions, the all-zero one is empty, and every other solution uses at least **34 ordinary directions**. Including the exceptional directions, the minimum is **37**. An arc would have exactly 33 in total. This rules out the two-axis case.

The [direction-set calculation](arc-directions.md) further bounds the whole direction stabilizer by two and the whole point stabilizer by four. A single involution and a trivial stabilizer both remain possible. The unrestricted existence question is unresolved.
