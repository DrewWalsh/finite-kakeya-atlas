# Five lines determine the arc

Let \(F=\mathbb F_{2^h}\), with \(h\ge5\) prime. Fix five lines through a point \(N\) in \(\mathrm{PG}(2,F)\). **There is exactly one KM-arc of type \(q/4\) on those lines up to projectivities fixing each of the five lines**, where \(q=2^h\). Consequently the full classification of these arcs is the classification of unordered five-point sets of the projective line under \(\mathrm P\Gamma\mathrm L(2,q)\).

At order 128 this gives **21 classes of 160-point sets**. Three are translation arcs. At order 2,048 it gives **3,193 classes of 2,560-point sets**. Existence on prescribed directions already follows from De Boeck and Van de Voorde's two-parameter construction. They classified the translation cases and subsequently the elation cases. The result here gives uniqueness without a symmetry hypothesis. At 32 it recovers Vandendriessche's three classes. [Original construction, Theorem 4.6](https://arxiv.org/pdf/1512.04818#page=17) · [Elation classification, Theorem 3.12](https://arxiv.org/pdf/1705.06372#page=10) · [Order-32 census, Result 20](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v24i1p51/pdf/#page=7)

The subsequent [classification over every binary field](all-five-secants.md) removes the prime-degree hypothesis and includes the exceptional subline of order four.

## Parity forces affine subspaces

Write the five directions as distinct projective vectors \(v_i=(a_i,b_i)\), with a fixed representative for each. A marked point on line \(i\) is \((a_i,b_i,z)\). Its possible last coordinates form a set \(S_i\) of size \(q/4\). The nucleus is \((0,0,1)\). Every line away from the nucleus has equation \(Z=uX+vY\). Writing \(g_i\) for the indicator of \(S_i\), even intersection gives the field identity
\[
             \sum_i g_i(a_i u+b_i v)=0 \qquad (u,v\in F).                 \tag{1}
\]
Represent each indicator by its unique polynomial of degree below \(q\). Substituting into (1) keeps both variable degrees below \(q\), so every coefficient vanishes. In total degree \(e\) only the five coefficients \(c_{i,e}=[z^e]g_i(z)\) enter.

Send one direction to \((0,1)\) and write the other four as \((1,d_i)\). If \(e\) has at least three binary digits equal to one, choose two of their positions \(r,s\). The proper submasks \(0,2^r,2^s,2^r+2^s\) give a four-by-four matrix with columns
\[
         (1,d_i^{2^r},d_i^{2^s},d_i^{2^r+2^s})^T.
\]
It is nonsingular. Indeed a dependence of its rows would put the four pairs \((d_i^{2^r},d_i^{2^s})\) on a fractional linear graph. A degenerate bilinear equation splits into a vertical and a horizontal line and could cover at most two of these pairs. A fractional linear graph would make the cross-ratio of the four \(d_i\) invariant under the difference of the two Frobenius powers. In prime degree that fixed field is binary, and a cross-ratio of four distinct points is outside \(\{0,1\}\). The four finite coefficients therefore vanish. The coefficient of \(v^e\) then kills the fifth.

Thus each \(g_i\) is a Boolean quadratic of weight \(q/4\). Its support is an affine subspace of codimension two. For a short proof, the character sum of \(g_i\) is \(q-2(q/4)=q/2\). Squaring the sum and changing variables to the difference of its two inputs gives \(q\) times the signed sum on the radical of the polar form. Nonzero bias forces the character on this radical to be constant and the radical to have size \(q/4\). The support is a union of its cosets and has precisely the size of one.

## The five normal spaces

Write \([ij]=a_i b_j+a_j b_i\). For each \(i\), partition the other four indices \(j,k,l,m\) into pairs in all three ways. The three values
\[
                 [jk][lm],\quad [jl][km],\quad [jm][kl]
\]
are distinct, nonzero and sum to zero. Together with zero they form a binary plane \(K_i\) in \(F\). Let \(U_i\) be the two-dimensional annihilator of \(S_i-S_i\) under the absolute trace pairing. We will show \(U_i=\lambda K_i\) with one common scalar \(\lambda\).

For a binary plane \(U=\langle x,y\rangle\) put \(D_s(U)=xy^{2^s}+x^{2^s}y\). This is independent of binary basis. Since an affine subspace indicator is a product of two affine trace forms, its coefficient at \(z^{1+2^s}\) is \(D_s(U_i)\). Equation (1) says the five values form a relation on the columns \(v_i\otimes v_i^{2^s}\). For \(s=1,2,3\) the rank is four by the cross-ratio argument. The four-column minor omitting \(i\) is \(D_s(K_i)\). One can expand the determinant, or normalize three of the other four vectors to \((1,0),(0,1),(1,1)\) and the fourth to \((1,t)\), when both expressions reduce to \(t+t^{2^s}\). Rescaling one vector multiplies both sides by its scalar to the power \(1+2^s\). A change of the two-coordinate basis multiplies both sides by its determinant to the power \(2(1+2^s)\). Hence
\[
                   D_s(U_i)=r_sD_s(K_i)\quad(s=1,2,3)                  \tag{2}
\]
for three scalars independent of \(i\).

Set \(A=D_1(U)\), \(B=D_2(U)\). The elements of \(U\) are precisely the four roots of \(X^4+(B/A)X^2+AX\). Squaring at these roots gives
\[
                        D_3(U)=B^3/A^2+A^3 .
\]
Therefore, with \(A_i=D_1(K_i)\), \(B_i=D_2(K_i)\), equation (2) implies
\[
 (r_3+r_2^3/r_1^2)J_i+(r_3+r_1^3)=0,\qquad J_i=B_i^3/A_i^5.          \tag{3}
\]

The five \(J_i\) cannot all agree. For a plane proportional to \(\langle1,t\rangle\), the invariant equals \((t^2+t+1)^3/(t^2+t)^2\). Its values identify the six possible cross-ratios of the underlying four points. In this field those six are distinct. They give the same invariant by changing binary basis, and clearing the denominator gives a degree-six equation, so they account for every possibility.

Normalize the five directions to \(\infty,0,1,u,v\). If all \(J_i\) agreed, \(v\) would be a distinct member of the six-element orbit of \(u\) generated by \(t\mapsto1+t\) and \(t\mapsto1/t\). Permuting the first three points conjugates the corresponding element in \(S_3\). For a transposition we can take \(v=u+1\). The cross-ratio of \(0,1,u,u+1\) belongs to the orbit of \(u^2\), forcing \(u^2\) into the orbit of \(u\). Equating it to any of the six rational functions gives a nonzero polynomial of degree at most three over the binary field. For a three-cycle we can take \(v=1/(1+u)\). The quadruple \(\infty,0,u,v\) then requires \(1/(u+u^2)\) to belong to the same orbit. Again each equality yields a nonzero polynomial of degree at most three. Both alternatives contradict the degree of \(u\).

Equation (3) now gives \(r_3=r_1^3\) and \(r_2^3=r_1^5\). Put \(\lambda=r_1^2/r_2\). Then \(\lambda^3=r_1\) and \(\lambda^5=r_2\). The root polynomial above proves \(U_i=\lambda K_i\) for every \(i\). Rescaling the last coordinate removes \(\lambda\).

## Exactly one placement

The remaining choice on line \(i\) is a binary linear functional \(b_i:K_i\to\mathbb F_2\). Its points obey \(\mathrm{Tr}(kz)=b_i(k)\) for all \(k\in K_i\). For distinct \(i,j,k\), let \(l,m\) be the remaining indices. Three points on the three lines are collinear precisely when their three scaled coordinates have zero sum, with multipliers \([jk],[ik],[ij]\).

The intersection of the three scaled annihilators has exactly one nonzero element, \([lm]\). To check uniqueness, normalize the three directions to \(\infty,0,1\) and the others to \(u,v\). The three multipliers are one and the planes are
\[
 \langle u+v,u(1+v)\rangle,\quad \langle u+v,1+v\rangle,\quad
 \langle u+v,v\rangle .
\]
Equality of the last two would force \(u+v=1\). Equality with the first then gives \(\langle1,u^2\rangle=\langle1,u\rangle\), requiring a four-element subfield. Thus exactly one trace test excludes the collinear triple. It is
\[
 b_i([jk][lm])+b_j([ik][lm])+b_k([ij][lm])=1.                        \tag{4}
\]
This equation holds for each of the ten triples. The coefficients involve only the combinatorics of five labels. Number the rows \(0,\ldots,4\), use the first two pairings in lexicographic order as the local basis and pack each \(b_i\) in bits \(2i,2i+1\). The ten row masks, written in hexadecimal, are
\[
 015,\ 04a,\ 10f,\ 0a3,\ 232,\ 3c1,\ 0fc,\ 328,\ 284,\ 150.
\]
They have binary rank five. The right side is consistent, for example with \(b=\mathtt{01d}\). Thus precisely 32 placements remain for the common scalar. These equations suffice. Each point has \(q\) points outside its own long line. The \(q\) other lines through it each contain at most one of those points, so each contains precisely one.

The shears \(Z\mapsto Z+eX+fY\) act transitively on these 32 choices. Their image on the ten bits has rank at most five by (4). The dual space of that image is spanned by the vectors \(v_i K_i\) in \(F^2\) using the trace pairing. The directions \(0,\infty\) already contribute four binary dimensions. If the rank were still four, then each finite nonzero \(d\) would have \(K_d=K_0\) and \(dK_d=K_\infty\). Taking \(d=1\) gives \(K_0=K_\infty\), and taking \(d=u\) forces \(uK_0=K_0\). A two-dimensional binary space has no such scalar stabilizer in odd degree except one. This proves transitivity and uniqueness.

## Counting the classes

Write \(G=\mathrm{PGL}(2,q)\). For odd \(h\), a nonidentity projectivity stabilizing five directions must be an involution. An odd-order element is split with two fixed points and cycles of common length dividing \(q-1\), or nonsplit with cycles of length dividing \(q+1\). Order three is nonsplit, order five divides neither \(q-1\) nor \(q+1\), and the longer cycles cannot occur. Every involution fixes one point and exchanges the other \(q\) points in pairs. There are \(q^2-1\) involutions. Burnside's lemma gives
\[
 \frac{\binom{q+1}{5}+(q^2-1)\binom{q/2}{2}}{q(q^2-1)}
                    =\frac{(q-2)(q+12)}{120}
\]
projective linear classes. If \(h\ge7\) is prime, Frobenius acts freely on these classes. Otherwise a five-set stabilizer in the semilinear group would have order divisible by \(h\). An element of order \(h\) would fix all five points, since \(h>5\). Fixing three directions makes it a field automorphism in normalized coordinates, which fixes only three directions. Thus the semilinear count is \((q-2)(q+12)/(120h)\).

An involution-stable five-set consists of its fixed head and four other points forming an affine binary plane. Its linear stabilizer has order four. Indeed a finite subgroup in which all nonidentity elements are involutions is elementary abelian, and the four non-head points bound its order by four. There are \((q-2)/(6h)\) such classes for prime \(h\ge7\). They are the translation cases in the published characterization. The kernel on directions has size \(q^2/32\) by the shear calculation. The corresponding stabilizers on points have orders \(q^2/8\) and \(q^2/32\).

[Direct constructor](five_secants.py) · [Independent order-128 enumeration](verify_five_secants.py) · [All 21 order-128 direction classes](results/five-secants-128.json)
