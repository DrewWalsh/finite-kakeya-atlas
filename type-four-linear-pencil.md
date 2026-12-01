# The directions of every type-four elation KM-arc form a binary linear pencil

Let \(F=\mathbb F_{2^h}\). Suppose a KM-arc of type four in \(\mathrm{PG}(2,F)\) has a full elation group. Put its axis at infinity and let \(H\) be its group of four vertical translations. Write \(H=s\langle1,t\rangle_2\), \(E=\mathbb F_2(t)\), and \(d=[E:\mathbb F_2]\).

**Theorem.** The finite four-secant directions form a coset of a binary subspace of codimension two. After an affine change of the direction coordinate they are \(H^\perp\) under the absolute trace pairing. The ratio field satisfies \([F:E]\le2\).

The directions, together with the elation axis as head, therefore give a binary linear pencil. This establishes the type-four case of the conjecture of De Boeck and Van de Voorde with no restriction on \(h\). Their Theorem 3.10 concerns arcs of type \(q/4\). Their Remark 3.11 asks for all types. [Original conjecture](https://arxiv.org/pdf/1705.06372#page=10) · [Published article](https://doi.org/10.1007/s00493-018-3806-1)

## Which exponents can survive?

Scale the vertical coordinate so \(H=\langle1,t\rangle_2\). Let \(A\) be the \(q/4\) occupied finite columns, \(B_a+H\) the four heights in column \(a\), and \(C\) the four slopes at infinity. A shear makes \(C\) a binary plane through zero. Write \(q=2^h\) and \(e(I)=\sum_{i\in I}2^i\). If the bit sets of \(i,j\) are disjoint, \(j>0\), even intersections give
\[
 \sum_{a\in A}a^i\sum_{u\in H}(B_a+u)^j
 =\begin{cases}0&i+j<q-1,\\ \sum_{c\in C}c^j&i+j=q-1.\end{cases} \tag{1}
\]
This follows by expanding the intercept power sums in the slope variable. At exponent \(q-1\) the right side before coefficient extraction is the indicator of \(C\). At \(j=1\) its top coefficient gives the zero sum of the four infinity slopes used to normalize \(C\). [Derivation and coordinates](elation-128.md#the-coordinates-forced-by-an-elation-group)

Call a nonempty bit set \(J\) minimal if \(\sum_{u\in H}u^{e(J)}\ne0\) and every proper subset has zero sum, including the empty subset with exponent zero. For such a \(J\) the inner sum in (1) equals that same nonzero constant independently of \(B_a\), by expansion in the separate Frobenius factors. If \(I\) strictly contains \(J\), take \(i=q-1-e(I)\) and \(j=e(J)\). Equation (1) now gives \(\sum_{a\in A}a^{q-1-e(I)}=0\). This is the coefficient of \(X^{e(I)}\) in the reduced indicator polynomial of \(A\).

Two different residues \(r,s\) modulo \(d\) make a minimal pair. The sum over \(H\) for those two digits is \(t^{2^r}+t^{2^s}\ne0\). **Three distinct digits in the same residue class also make a minimal set.** All three Frobenius maps coincide on \(H\). Every pair sum is zero, while the triple sum is a conjugate of
\[
 1+t^3+(1+t)^3=t(t+1)\ne0 .
\]
Every set of four or more digits strictly contains one of these two kinds of minimal sets. Thus the indicator has Boolean degree at most three, and any cubic exponent has all three digits congruent modulo \(d\). Here a reduced field monomial of binary weight \(r\) has Boolean degree \(r\). One way to see the filtration is that the distinct such monomials of weight at most \(r\) give the correct dimension \(\sum_{j=0}^r\binom hj\) and are products of at most \(r\) binary linear maps.

## Why the cubic part cannot have density one quarter

Write \(f=1_A\), and suppose it has degree three. Let \(P\) collect the cubic monomials with all digit positions zero modulo \(d\), including their coefficients. The identity \(f^2=f\) on \(F\) rotates the coefficients by Frobenius. Thus \(P^{2^d}=P\) as functions, and the whole cubic part is \(\operatorname{Tr}_{E/\mathbb F_2}(P)\). The factors \(x\mapsto x^{2^{dj}}\) are \(E\)-linear. It follows that the third additive derivative of \(f\) is the absolute trace on \(E\) of an alternating \(E\)-trilinear form \(\omega\). Indeed the third derivative of a product of three linear factors sums their six permutations. The resulting form is \(E\)-valued since \(P\) is.

Choose a three-dimensional \(E\)-space \(U\) on which \(\omega\) is a nonzero volume form. Such a space exists because \(f\) has degree three. Restrict \(f\) to any affine coset of \(U\). Its top derivative is unchanged. Write \(Q=2^d\), \(\Delta_a f(x)=f(x+a)+f(x)\), and \(\mu(f)=|U|^{-1}\sum_{x\in U}(-1)^{f(x)}\), using the translated function on this coset.

For nonzero \(a\in U\), the binary polar of the quadratic \(\Delta_a f\) is \((v,w)\mapsto\operatorname{Tr}_{E/\mathbb F_2}\omega(a,v,w)\). Its radical is exactly \(Ea\). If \(v\) is independent of \(a\), the map \(w\mapsto\omega(a,v,w)\) is onto \(E\). Hence the polar rank is \(2d\), and \(|\mu(\Delta_a f)|\le2^{-d}\). The quadratic estimate follows by squaring the bias and summing its linear derivatives. Only radical directions can contribute. Applying the same bias identity to \(f\) gives
\[
 \mu(f)^2=Q^{-3}\sum_{a\in U}\mu(\Delta_a f)
 \ \le\ Q^{-3}+(1-Q^{-3})Q^{-1}.
\]
For \(d\ge3\) this is strictly less than \(1/4\).

The remaining case is \(E=\mathbb F_4\), so \(|U|=64\). Choose \(\eta\in E\setminus\mathbb F_2\). The second derivative \(\Delta_a\Delta_{\eta a}f(x)\) is independent of \(x\), since its derivative in every direction is the trace of \(\omega(a,\eta a,\cdot)=0\). As a function of \(a\) its value is
\[
 G(a)=f(0)+f(a)+f(\eta a)+f((1+\eta)a).
\]
The third polar of \(G\) equals that of \(f\) on \(U\), since the three nonzero scalars \(1,\eta,1+\eta\) each have cube one. Thus \(G\) has degree three. A nonzero third derivative partitions the 64 inputs into eight disjoint binary three-flats on which the sum of \(G\) is one. At least eight nonzero \(a\) satisfy \(G(a)=1\). For each, \(\Delta_a f\) flips value under translation by \(\eta a\), giving zero bias. The other 55 nonzero directions have absolute bias at most \(1/4\). Therefore
\[
 \mu(f)^2\le (1+55/4)/64<1/4.
\]

On every affine coset of \(U\), \(|\mu(f)|<1/2\) forces the fraction of ones to exceed \(1/4\). This contradicts the density \(|A|/|F|=1/4\). The indicator is quadratic.

## The pencil and the extension-degree restriction

The difference of a binary quadratic and a translate is affine linear. Its weight is at most \(|A|+|A|=q/2\). When nonzero, it consequently has weight exactly \(q/2\), and the two supports are disjoint. Every translate of \(A\) either coincides with \(A\) or is disjoint from it. Translating one member to zero now makes \(A\) a subspace.

Write its trace annihilator as \(L=\langle l_1,l_2\rangle_2\). For a binary plane \(D=\langle u,v\rangle_2\) put \(D_{ij}(D)=u^{2^i}v^{2^j}+u^{2^j}v^{2^i}\). The quadratic coefficients of \(1_A\) are \(D_{ij}(L)\). The top instances of (1) give \(D_{ij}(C)=D_{ij}(H)D_{ij}(L)\). For clarity, if \(b,e\) are basis ratios of \(H,L\), the matrix of the right-hand side, up to invertible diagonal scalings, is \(MJM^\mathsf T\). The columns of \(M\) are the conjugate vectors of \(1,b,e,be\), and \(J\) pairs columns one and four and columns two and three. Four binary-independent elements would give rank four, whereas the minors of \(C\) form a matrix of rank two. A dependence forces \(e\) to be an invertible binary fractional linear transform of \(b\). Thus \(L\) is a scalar multiple of \(H\), as claimed. [Details of the normalization](elation-128.md#the-coordinates-forced-by-an-elation-group)

Finally suppose \([F:E]\ge3\). The pair of digits \(0,d\) in (1) has zero inner sum. In the top equation this gives \(D_{0d}(C)=0\), so a basis ratio of \(C\) belongs to \(E\). Write \(C=v\langle1,b\rangle_2\) with \(b\in E\setminus\mathbb F_2\). Take \(j=1+2^d+2^{2d}\). Its inner sum on \(H\) is the nonzero constant \(t(t+1)\). Its sum on \(C\) is \(v^j b(b+1)\ne0\). The top instance of (1) therefore forces a nonzero cubic coefficient of \(1_A\), contrary to the preceding result. This proves \([F:E]\le2\).

The argument covers an infinite family of parameters without enumerating arcs. The [six-variable control](verify_elation_density.py) independently checks every quadratic perturbation of the smallest trace-volume cubic, the case where the elementary rank bound alone was insufficient.
