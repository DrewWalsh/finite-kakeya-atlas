# All full-elation KM-arcs of type four

**Theorem.** In a Desarguesian plane of binary order \(q>4\), a KM-arc of type four admitting a full elation group exists exactly for \(q=8,16,32,64\). Up to projective semilinear equivalence there are respectively one, two, one and one such arcs. Thus there are five classes across all field orders. In particular none exists for \(q\ge128\).

A KM-arc of type four has \(q+4\) points and meets each line in zero, two or four points. A full elation group acts transitively on the four points of each long line off its axis. The unrestricted 132-point existence question at \(q=128\) remains open.

The five positive classes are consistent with the known small-order results. Vandendriessche constructed the example at 64 and later announced a classification there. De Boeck and Van de Voorde classified the elation arcs of type \(q/4\) and constructed examples of types \(q/8\) and \(q/16\). The result here fixes the type at four and ranges over every field order. A search of those papers and their later citing literature found no previous all-order exclusion. [Vandendriessche's construction](https://doi.org/10.37236/6057) · [Order-64 classification announcement](https://www.renyi.hu/esemenyek/szeminarium/peter-vandendriessche-classification-hyperovals-and-km-arcs-small-projective) · [De Boeck and Van de Voorde](https://doi.org/10.1007/s00493-018-3806-1)

## A partition around one point

Write \(F=\mathbb F_{2^h}\). The [linear-pencil theorem](type-four-linear-pencil.md) and its [coordinate normalization](elation-128.md#the-coordinates-forced-by-an-elation-group) give
\[
 H=\langle 1,t\rangle_2,\qquad A=H^\perp,\qquad C=\{u^2:u\in H\},
 \qquad [F:\mathbb F_2(t)]\le2.
\]
The perpendicular uses the absolute trace. Column \(a\in A\) contains the four heights \(B_a+H\). The four points on the axis at infinity have slopes \(C\). Let \(\varphi(a)\in A^*\) be the binary functional \(u\mapsto\operatorname{Tr}(uB_a)\). The function records exactly the choice of each coset.

Fix the point of height \(B_a\). Off its four-secant, all \(q\) lines through it have one further point. Their slopes therefore partition \(F\) into blocks of size four. One block is \(C\). The others are \((B_{a+s}+B_a+H)/s\), indexed by \(s\in A\setminus\{0\}\).

For \(k\in F^\times\), cut the slopes by the hyperplane \(\operatorname{Tr}(km)=0\). A block cuts evenly, or is entirely on one side. A finite block is entirely on one side exactly when \(u=k/s\in A\). The block \(C\) has that property exactly when \(\sqrt k\in A\), and then lies on the zero side. Let \(\mathcal P_k\) be the unordered pairs \(\{s,u\}\) of nonzero members of \(A\) with \(su=k\), allowing \(s=u\). Two ordered pairs correspond to each off-diagonal pair. For the diagonal, the finite block and \(C\) supply one block each. Exactly \(2|\mathcal P_k|\) blocks are entirely on one side, equally divided between the two sides. Counting the nonzero side modulo two gives
\[
 \sum_{su=k,\ s,u\in A^\times}
   \langle u,\varphi(a+s)+\varphi(a)\rangle
     =|\mathcal P_k|\pmod2. \tag{1}
\]
Here \(A^\times=A\setminus\{0\}\). This is a necessary linear system for an arbitrary function \(\varphi\), with no degree assumption on its offsets.

## Interpolating translations

Put \(n=h-2\), \(N=2^n=|A|\), and let \(R=F[A]\) be the group algebra of the additive group of \(A\). Write \(g_sg_u=g_{s+u}\), \(g_0=1\). Its augmentation ideal \(J\) consists of the coefficient vectors whose entries sum to zero. The map \(s\mapsto g_s+1\bmod J^2\) identifies \(F\otimes_{\mathbb F_2} A\) with \(J/J^2\). Indeed the \(g_b+1\) for a binary basis \(b\) give square-zero generators with all their square-free products a basis of \(R\).

Let \(\ell(X)\) be the additive polynomial with roots \(A\) and coefficient of \(X\) equal to one. Write \(v=\sqrt t\). In this normalization
\[
 \ell(X)=\frac{v\,\operatorname{Tr}(X)+\operatorname{Tr}(tX)}{v+t}.
 \tag{2}
\]
The term of degree \(2^{h-1}\) cancels. The next coefficient is nonzero since \(t\notin\mathbb F_2\). Thus the polynomial has degree \(N\), has the prescribed roots, and \(\ell'=1\). For \(0\le j\le n\), its coefficient at \(X^{2^j}\) is \(1+v+\cdots+v^{2(2^j-1)}\).

Interpolate the basis elements by \(U(X)=\ell(X)\sum_{s\in A}g_s/(X+s)=\sum_{i<N}u_iX^i\). This is the degree-\((N-1)\) polynomial with \(U(a)=g_a\). The identity \(U(X)U(Y)=U(X+Y)\) follows by evaluating on \(A^2\), since the degree in each variable is less than \(N\). Comparing coefficients shows that the \(n\) generators \(\xi_j=u_{2^j}\) have square zero. Their products give \(u_i=\prod_{j:\,i_j=1}\xi_j\), where \(i_j\) are the bits of \(i\). The \(u_i\) form a basis by interpolation. The coefficient vector of a constant function, \(\sum_s g_s\), is a nonzero scalar multiple of \(u_{N-1}\).

Write \(X/\ell(X)=\sum_{i\ge0} b_iX^i\). For \(1\le e<N\), define \(T_e=\sum_{s\in A^\times}s^{-e}(g_s+1)\). Expand \((U(X)+1)/\ell(X)\) at zero, using \(\sum_{s\in A}1/(X+s)=1/\ell(X)\). The coefficient of \(X^{e-1}\) gives
\[
 T_e=\sum_{r=1}^{e} b_{e-r}u_r,\qquad
 T_e\bmod J^2=\sum_{2^j\le e} b_{e-2^j}\xi_j. \tag{3}
\]

Multiply (1) by \(k^{-e}\) and sum over \(k\ne0\). On the left, the two factors \(s^{-e}\) and \(u^{-e}\) separate. The first gives the translation operator \(T_e\). The second weights the argument of the functional by the vector \(T_e\bmod J^2\). On the right the scalar is
\[
 c_e=\sum_{\{s,u\}\subset A^\times,\ s\ne u}(su)^{-e}
          +\sum_{s\in A^\times}s^{-2e}. \tag{4}
\]
The first sum is over unordered pairs. Represent the coordinate functions of \(\varphi\) in the basis dual to \(\xi_j\bmod J^2\) by elements of \(R\), with \(g_s\) acting by translation. Rescale all these unknowns by the same nonzero scalar so that the constant function on the right is represented by \(u_{N-1}\).

## A fixed system over all larger fields

When \(h\ge7\), \(n\ge5\). Keep \(e<32\). The elements in (3) use only the first five generators. Extract the coefficient of the product of **all the other generators** in each unknown. Multiplication by \(T_e\) commutes with this extraction. The necessary equations therefore lie in the fixed algebra on five square-zero variables, with basis \(u_0,\ldots,u_{31}\). If \(X_{p,j}\) denotes coefficient \(p\) of its \(j\)-th unknown, equation \((e,o)\) is
\[
 \sum_{\substack{1\le r\le e\\r\ \mathrm{a\ bit\ submask\ of}\ o}}
 \ \sum_{0\le j<5,\ 2^j\le e}
 b_{e-r}\,b_{e-2^j}\,X_{o-r,j}
   ={\bf1}_{o=31}\,c_e. \tag{5}
\]
This step applies to the entire translation system, including functions of arbitrarily high algebraic degree.

The coefficients in (5) are polynomials in \(v\) that agree across all \(h\ge7\). For \(b_i\) with \(i\le25\), invert the series with constant term one in (2). Its coefficient at \(i=2^j-1\) has degree \(2i\), hence \(\deg b_i\le2i\). For \(c_e\), the elementary symmetric functions of the reciprocal roots \(s^{-1}\) are the coefficients of \(\ell(X)/X=\prod_{s\in A^\times}(1+X/s)\). Equation (4) is a symmetric polynomial of weight \(2e\) in these roots. Its expression in elementary symmetric functions is integral, stable on adjoining zero roots, and uses indices at most \(2e\). For the certificate \(e\le25\), so these coefficients have indices at most 50. The only possible nonzero indices are \(1,3,7,15,31\), all present in (2) whenever \(n\ge5\). Thus \(\deg c_e\le4e\).

The [certificate](results/elation-classification-certificate.json) weights 94 rows of (5). Their left sides sum to zero identically. Define \(P_j(V)\) as the product of the monic irreducible binary polynomials of degree \(j\). The right sides sum to
\[
 F(V)=P_1(V)^{34}P_2(V)^{34}P_3(V)^{12}P_4(V)^3P_5(V)^2 .
 \tag{6}
\]
This polynomial has degree 304. The coefficients of \(V^i\) in a certificate weight are the bits of the supplied integer, starting with its least significant bit. The [independent verifier](verify_elation_classification.py) multiplies the factors in (6). It verifies every coefficient position of (5) and the right side at all 510 choices \(v\ne0,1\) in \(\mathbb F_{512}\), computing (4) from the actual reciprocal roots there. Each identity has degree at most 320 after including the weights. More than 320 distinct exact evaluations prove the polynomial identities. No numerical tolerance, randomness or conjecture enters the check.

An arc would require \(F(v)=0\), so \(d=[\mathbb F_2(t):\mathbb F_2]=[\mathbb F_2(v):\mathbb F_2]\) is at most five. Since \(d\mid h\) and \(h/d\le2\), the only surviving \(h\ge7\) are \(8\) with \(d=4\), and \(10\) with \(d=5\). In each case changing the basis of \(H\) and applying Frobenius gives just one ratio orbit. The verifier checks that the orbit contains all 12 and all 30 elements of those exact degrees, respectively. It then builds (1) directly, in binary coordinates on \(A\). At order 256 it obtains \(0=1\) at field element \(k=67\) after 362 independent rows. At order 1,024 the corresponding figures are \(k=224\) and 2,010 rows. This completes the exclusion.

## The five surviving classes

At the remaining field orders the [small census](elation_small_classes.py) runs through all inequivalent translation planes \(H\), imposes the three-bit offset equations, intersects every surviving set with every line, and compares the sets under the projective semilinear group. The counts below fix \(H,A,C\) in the normalization above and set \(B_0=0\) before counting choices of offsets.

| Order | Number of classes | Normalized placements per class | Full stabilizer orders |
| ---: | ---: | --- | --- |
| 8 | 1 | 1 | 288 |
| 16 | 2 | 2, 3 | 64, 3,840 |
| 32 | 1 | 8 | 16 |
| 64 | 1 | 8 | 192 |

The two order-16 classes have one and five possible full elation axes. The examples at orders 32 and 64 each have one. At order eight there are three axes. The degenerate case \(q=4\), where the type equals the plane order, lies outside the theorem. [All five coordinate sets](results/elation-small-classes.json)

Run `python verify_elation_classification.py` for the polynomial identity, factorization and both exceptional orders. Run `python elation_small_classes.py` for the positive classes and their full stabilizers. The [fraction-free certificate builder](elation_certificate_builder.py) regenerates all 94 weights from the equations.
