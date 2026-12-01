# A gap below the maximum size of a binary linear set

**Theorem.** Let \(F=\mathbb F_{2^h}\) and let \(U\) be an \(h\)-dimensional binary subspace of \(F^2\). Let \(K\) be the number of points of the projective line \(\mathrm{PG}(1,F)\) missed by the nonzero vectors of \(U\). Then \(K=2\) or \(K\ge h\). In the first case the linear set is scattered. In every case \(K\) is even.

**Corollary.** A binary \(s\)-club of rank \(h\), for \(s\ge2\), requires \(h\le 2^s\). In particular there is no binary 2-club of rank \(h\) for any \(h\ge5\). Equivalently, there are no translation KM-arcs of type four in \(\mathrm{PG}(2,2^h)\) for \(h\ge5\).

Geertrui Van de Voorde asked for the binary 2-club result in Problem 5.0.7 of the 2019 Brussels finite-geometry lecture notes, attributing the equivalent translation-arc conjecture to Limbupasiriporn. De Boeck and Van de Voorde proved the degree-five case for every base field. Napolitano, Polverino, Santonastaso and Zullo asked about all extension degrees and all base fields. The proof here addresses the binary base field at every degree. The unrestricted existence of a 132-point KM-arc at order 128 remains open. [Original binary problem, p. 207](https://euclides.ugent.be/fgaf/resources2019/notes/FGaF-complete-lecture-notes.pdf#page=215) · [Degree-five theorem](https://doi.org/10.1016/j.ffa.2022.102034) · [Broader question, §9](https://arxiv.org/pdf/2209.13339#page=26) · [Club–arc correspondence](https://arxiv.org/abs/1512.04818)

## The determinant records exactly the missing directions

A projective point of weight \(w\) contains \(2^w-1\) nonzero vectors of \(U\). These counts partition \(2^h-1\), and every nonzero count is odd. Thus the number of occupied directions is odd and at most \(2^h-1\). It equals \(2^h-1\) precisely when every occupied direction has weight one. This proves the parity assertion and identifies \(K=2\).

Suppose \(K\ge4\). Choose three missing directions, and send them by a projectivity to \(0,1,\infty\). The vertical direction is missing, so projection onto the first coordinate identifies \(U\) with the graph of a binary linear map \(f:F\to F\). Write \(Q=2^h\) and \(M\subset F\) for the finite missing slopes. Its size \(K-1\) is odd. For each \(m\in F\), the binary determinant of \(f+mI\) is one if \(m\in M\) and zero otherwise. Here \(mI\) denotes multiplication by the field element \(m\).

For completeness choose a binary basis \(v_0,\ldots,v_{h-1}\) of \(F\). The matrix \(V=(v_j^{2^i})_{i,j}\) is invertible by the Moore determinant. In this basis of conjugates multiplication by \(m\) is diagonal with entries \(m^{2^i}\). If \(B\) represents \(f\) in the binary basis, put \(A=VBV^{-1}\). The polynomial
\[
 P(x_0,\ldots,x_{h-1})=\det(A+\operatorname{diag}(x_0,\ldots,x_{h-1}))
\]
is multiaffine, meaning degree at most one separately in each variable. Substituting \(x_i=m^{2^i}\) gives a polynomial in \(m\) of degree at most \(Q-1\). Its value at every field element equals
\[
 \sum_{c\in M}\bigl(1+(m+c)^{Q-1}\bigr).
\]
The two polynomials agree at \(Q\) inputs, so they agree as polynomials. Binary expansion sends the \(2^h\) squarefree monomials in the \(x_i\) to *distinct* powers \(m^0,\ldots,m^{Q-1}\), making the substitution injective on multiaffine polynomials. Since \(|M|\) is odd, we obtain the formal identity
\[
 P(x)=1+\sum_{c\in M}\prod_{i=0}^{h-1}(x_i+c^{2^i}). \tag{1}
\]

## Four variables force three coefficients to agree

For a multiaffine polynomial \(P\) put
\[
 \Delta_{12}(P)=(\partial_1P)(\partial_2P)-P\,\partial_1\partial_2P.
\]
For a determinant with independent diagonal variables this is the product of the two cross minors obtained by deleting row 1 and column 2, or row 2 and column 1. This is the Desnanot–Jacobi identity. Each cross minor has degree at most one in each remaining variable. These facts persist under assigning constants to any other variables, including values in a field extension. This standard necessary condition for determinantal representation applies to general matrices. [Al Ahmadieh and Vinzant](https://arxiv.org/abs/2205.05267)

Consider a four-variable specialization over a field of characteristic two with nonzero \(A_0,B_0,C_0\),
\[
 S(u,v,x,y)=A_0uvxy+B_0(u+1)(v+1)(x+1)(y+1)+C_0 .
\]
If \(\Delta_{uv}(S)\) factors into two polynomials of degree at most one in \(x\) and \(y\) separately, then \(A_0=B_0=C_0\).

To see this, write \(a=A_0B_0,\ b=A_0C_0,\ c=B_0C_0\). Direct expansion gives
\[
 R=\Delta_{uv}(S)=a x(x+1)y(y+1)+bxy+c(x+1)(y+1).
\]
Suppose \(R=LM\) has the required factorization. Look first at the coefficient of \(x^2\). After swapping factors and rescaling by a nonzero constant, the coefficients of \(x\) in \(L,M\) must be \(y,a(y+1)\). At \(x=0\) their constant terms multiply to \(c(y+1)\). If the constant term of \(M\) is a multiple of \(y+1\), its value at \(x=1\) is also a multiple of \(y+1\), impossible because \(R(1,y)=by\). The constant terms therefore have the form \(\ell(y+1),r\), with \(\ell r=c\). At \(x=1\) the factor \(y+\ell(y+1)\) divides \(by\) and has nonzero constant term. It must be constant, so \(\ell=1\). The other factor \(a(y+1)+r\) must vanish at \(y=0\), giving \(r=a\). Thus \(a=b=c\), which proves the assertion. When all three are equal the displayed factorization really exists, so the test includes its boundary case.

## Remove one term per variable

Suppose \(4\le K<h\). For each \(c\in M\setminus\{0,1\}\), choose a different index \(i(c)\) and set \(x_{i(c)}=c^{2^{i(c)}}\) in (1). This kills exactly the term labeled by \(c\). We have spent \(K-3\) variables, leaving \(d=h-K+3\ge4\). The remaining polynomial is
\[
 A_0\prod x_i+B_0\prod(x_i+1)+1,\qquad
 A_0=\prod_{c} c^{2^{i(c)}},\quad B_0=\prod_{c}(1+c)^{2^{i(c)}}. \tag{2}
\]
The products defining \(A_0,B_0\) are nonzero. The determinant condition continues to hold.

If \(d>4\), assign independent indeterminates to \(d-4\) variables and work over their rational function field. The coefficient of \(\prod x_i\) in the resulting four-variable expression of form (2) acquires the product of those indeterminates. It cannot equal the constant coefficient parameter \(1\) required by the four-variable lemma.

If \(d=4\), (2) must have \(A_0=1\) for **every** injection \(i\). Fix one of the removed directions \(c\). Give it index zero and leave index one unused. Keep all the other assignments fixed and switch this one index from zero to one. The two products \(A_0\) differ by the factor \(c^2/c=c\). They cannot both be one since \(c\notin\{0,1\}\). This eliminates the last possibility \(K<h\) with \(K\ge4\).

An \(s\)-club has one weight-\(s\) point. Its other \(Q-2^s\) nonzero vectors each occupy a distinct point of weight one. It misses exactly \(2^s\) projective directions, so the theorem gives the corollary. At degree four, examples of binary 2-clubs exist. The cutoff at degree five is exact. [Small-order controls and polynomial checks](verify_binary_gap.py)

The proof is algebraic and uses no finite enumeration. The independent checker enumerates small binary linear maps, tests the determinantal identity on coefficients, and checks the four-variable factorization boundary over a small field. The general-base-field extension asked in 2022 remains separate.

For comparison, among all 68,719,476,736 binary linear maps at degree six the two smallest missing-direction counts are two and eight. This finite census sharpens the uniform bound at this one degree. [Complete order-64 counts](results/binary-direction-gap-64.json) · [Native enumerator](BinarySlopeCensus.cs) · [The resulting 3-club classification](binary-three-clubs.md)
