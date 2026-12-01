# All KM-arcs with five long secants

**Theorem.** Let \(E=\mathbb F_q\), \(q=2^h\ge16\). On any five distinct lines through a point \(N\) of \(\mathrm{PG}(2,q)\) there is precisely one KM-arc of type \(q/4\), up to projectivities fixing each of the five lines. Consequently all KM-arcs of this type belong to the two-parameter construction of De Boeck and Van de Voorde. Two are semilinearly equivalent exactly when their five directions are semilinearly equivalent in \(\mathrm{PG}(1,q)\).

This extends the [prime-degree argument](five-secants.md) to every binary field of admissible order. The new steps are exclusion of cubic fiber indicators, a common root shared by any three fibers, and descent to a conic when the five directions form a subline of order four. Existence was known. For directions \(\infty,0,1,u,v\), set \(\beta=v+1\), \(\gamma=u\), and \(\alpha=(v/u+1)/\beta\). These satisfy the conditions of the published construction and give exactly the prescribed directions. The earlier classification covered translation and elation arcs, and there were complete small-order censuses. [Construction, Theorem 4.6](https://arxiv.org/pdf/1512.04818#page=17) · [Elation classification](https://doi.org/10.1007/s00493-018-3806-1) · [Small-order results 19 and 20](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v24i1p51/pdf/#page=6)

Vandendriessche also announced a full order-64 classification in a 2018 seminar. The abstract gives its scope without listing the individual counts. The eleven-class calculation here is an independent check at that order. [2018 Rényi Institute seminar](https://www.renyi.hu/esemenyek/szeminarium/peter-vandendriessche-classification-hyperovals-and-km-arcs-small-projective)

## A cubic obstruction on three field coordinates

Let \(G=\mathbb F_{2^d}\), \(d\ge2\), \(c\ne0\). On \(G^3\), every Boolean function
\[
          (x,y,z)\longmapsto\operatorname{Tr}_{G/2}(cxyz)+R(x,y,z)
\]
with \(R\) of binary degree at most two has relative weight strictly between \(1/4\) and \(3/4\). Equivalently its normalized character sum has absolute value strictly below \(1/2\).

Write the terms involving \(z\) as \(Q(z)+\operatorname{Tr}((cxy+A(x)+B(y)+b)z)\), where \(Q\) is binary quadratic and \(A,B\) binary linear. The terms independent of \(z\) have binary degree at most two in \(x,y\). Let \(r\) be the rank of the alternating polar form of \(Q\). A quadratic character sum over \(z\) is zero or has absolute normalized value \(2^{-r/2}\). Indeed, squaring the sum and shifting one input isolates the radical of the polar form. The inner sum vanishes unless the linear character agrees with the restriction of \(Q(z)+Q(0)\) on that radical.

If \(r=0\), absorb the linear part of \(Q\) into \(b\). The sum over \(z\) vanishes unless \(cxy+A(x)+B(y)+b=0\). For fixed \(y\) the number of solutions in \(x\) is bounded by the size of the kernel of \(x\mapsto cyx+A(x)\). Summing these kernel sizes over \(y\) gives \(2|G|-1\), since \(x=0\) works for every \(y\) and every nonzero \(x\) works for a unique \(y\). The fraction \((2|G|-1)/|G|^2\) is below \(1/2\).

If \(r\ge4\), the absolute value is at most \(1/4\). If \(r=2<d\), at least one pair \(x,y\) gives a zero inner sum. Indeed for a fixed nonzero radical vector \(w\), agreement on \(w\) would prescribe \(\operatorname{Tr}(wcxy)\) up to affine functions of \(x,y\). Its mixed binary derivative is nonzero, so this agreement cannot hold for every pair. At every other pair the absolute value is at most \(1/2\).

It remains to treat \(r=d=2\). A nonsingular quadratic on two binary coordinates has normalized Walsh transform of magnitude \(1/2\) and sign given by a nonsingular quadratic \(Q^*\) of the linear coefficient. This follows by writing the quadratic in a binary basis as \(z_1z_2\) plus an affine function. On \(G=\mathbb F_4\), \(Q^*\) differs from the norm \(w\mapsto w^3\) by an affine Boolean function, since there is only one quadratic monomial on two binary coordinates. Substitution of \(w=cxy+A(x)+B(y)+b\) into the norm leaves the quartic term \(\mathrm N(x)\mathrm N(y)\), with coefficient one. All cross terms with \(A,B,b\) have degree at most three. A quadratic independent of \(z\) cannot cancel the quartic term, so the inner sums have both signs. This proves the strict bound. Direct enumeration of all \(2^{22}\) quadratic perturbations on these six bits gives weights 18, 22, 26, 30, 34, 38, 42 and 46. [Independent computation](verify_composite_pencils.py)

## Every occupied fiber is a coset

Represent the five directions by columns \(v_i=(a_i,b_i)\). Marked points on ray \(i\) have the form \((a_i,b_i,z)\), with \(z\in S_i\), \(|S_i|=q/4\). Write \(g_i\) for the Boolean indicator. Every transverse line has zero or two marks, giving
\[
           \sum_{i=1}^{5} g_i(a_i u+b_i v)=0\quad\text{for every }u,v\in E. \tag{1}
\]
Every \(g_i\) has binary degree at most three. For a fixed \(i\), apply to (1) four commuting differences in \(E^2\), one in the kernel of each of the four other linear forms. Each difference independently induces any prescribed shift on the \(i\)-th form. Every fourth difference of \(g_i\) vanishes. The binary multilinear expansion then has no term of degree four or higher.

We use the unique univariate polynomial of degree below \(q\) representing \(g_i\). Binary algebraic degree at most \(k\) is equivalent to exponents of binary weight at most \(k\). Indeed each such monomial is a product of at most \(k\) binary-linear Frobenius maps. The monomials are independent over \(E\) and their number equals the dimension of the space of \(E\)-valued binary polynomials of degree at most \(k\).

Normalize the directions to \(\infty,0,1,a,b\) and let \(G=\mathbb F_2(a,b)\), \(|G|=2^d\). There are five distinct directions, so \(d\ge2\). If any coefficient at a cubic exponent with bit positions \(i,j,k\) is nonzero, then **all three positions are congruent modulo \(d\)**. To see this, suppose some four directions have cross-ratio outside the fixed field of the difference of Frobenius powers \(i,j\). Send the fifth direction to infinity by changing the two independent variables in (1) and rescaling the representatives. Such rescalings preserve which coefficients vanish. In total degree \(e=2^i+2^j+2^k\), the four proper submasks \(0,2^i,2^j,2^i+2^j\) give a homogeneous system on the four finite coefficients. Its evaluation matrix has columns \((1,t^{2^i},t^{2^j},t^{2^i+2^j})\) at the four finite directions \(t\). A nonzero row relation would put the four pairs on a fractional linear graph, since a reducible bilinear equation covers at most two of these pairs. A fractional linear graph would identify the two Frobenius images of the cross-ratio. Thus the matrix is invertible, killing all four coefficients, and the coefficient of \(v^e\) kills the fifth. This contradiction shows that every four-point cross-ratio is fixed. In particular \(a,b\) are fixed, so \(d\mid i-j\). Apply the same argument to the other pairs of bit positions.

Suppose \(g_i\) has degree three. Sum its cubic terms whose three bit positions are divisible by \(d\) to obtain \(P:E\to E\). The values of \(g_i\) are binary, so squaring its reduced polynomial cycles its coefficients and bit positions. The indicated terms are permuted by the \(2^d\)-th power, hence \(P\) takes values in \(G\). The entire cubic part of \(g_i\) is \(\operatorname{Tr}_{G/2}P\). Each factor \(x\mapsto x^{2^{jd}}\) is \(G\)-linear, so the third additive derivative of \(P\) is an alternating \(G\)-trilinear form. It is nonzero because the binary function has degree three. Choose \(G\)-independent vectors \(e_1,e_2,e_3\) where the form takes a nonzero value \(c\). On every coset of their \(G\)-span the cubic part is \(\operatorname{Tr}_{G/2}(cxyz)\) up to terms of binary degree at most two. In expanding a product of three \(G\)-linear functions, terms with a repeated variable have that lower binary degree, and the coefficient of \(xyz\) is exactly the third derivative. The coefficient in \(G\) can also be read by polarizing \(P\) before taking its trace.

For clarity about coefficients, before taking the trace the expansion of \(P\) may be written using \(E\)-coefficients. Its mixed \(xyz\) coefficient is in \(G\) by polarization. Subtracting \(cxyz\) leaves a \(G\)-valued function of binary degree at most two, since each remaining monomial has that degree as an \(E\)-valued function. The cubic obstruction applies on every coset. It forces weight greater than \(q/4\) in total. This contradicts the known fiber size.

Thus every \(g_i\) has degree at most two and weight \(q/4\). Its character sum is \(q/2\). The quadratic rank formula above gives rank two, with trivial linear character on the radical after subtracting the constant term. The support is a single coset of this codimension-two radical.

## Three rays fix their common normal

Write \(U_i\) for the two-dimensional binary annihilator of the period space of \(S_i\) under the absolute trace pairing. Define \([ij]=\det(v_i,v_j)\), and let \(K_i\) consist of zero and the three bracket products \([jk][lm]\) formed by pairing the other four indices. These products are nonzero, distinct, and sum to zero. For any binary plane \(U=\langle x,y\rangle\) define
\[
          A(U)=xy^2+x^2y,\qquad B(U)=xy^4+x^4y,\qquad C(U)=B(U)/A(U).
\]
Its nonzero elements are the roots of \(X^3+C(U)X+A(U)\).

The coefficients of an affine fiber indicator at exponents three and five are \(A(U)\) and \(B(U)\). This follows by writing the indicator as a product of two affine absolute traces. Parity gives a relation between the five columns \(v_i\otimes v_i^{2^s}\) for \(s=1,2\). The minor omitting \(i\) equals \(A(K_i)\) for \(s=1\), and \(B(K_i)\) for \(s=2\), by the determinant identity in the [prime-degree proof](five-secants.md#the-five-normal-spaces). At \(s=1\) the rank is always four. At \(s=2\) it is four whenever the five directions do not constitute a subline of order four, since some cross-ratio then lies outside the fixed field of squaring twice. Consequently
\[
           A(U_i)=r_1 A(K_i),\qquad B(U_i)=r_2 B(K_i),                \tag{2}
\]
where \(r_1\ne0\) and the multipliers are independent of \(i\). For the moment assume the directions do not form a subline of order four.

For a triple \(i,j,k\), the condition for collinearity of its three coordinates is that their sum with multipliers \([jk],[ik],[ij]\) vanishes. No transverse triple is allowed. Therefore the three scaled affine cosets have sum avoiding zero. Their period spaces must sum to a proper subspace. Dually the three scaled normal spaces
\[
             U_i/[jk],\quad U_j/[ik],\quad U_k/[ij]
\]
have a common nonzero element \(w\). The three canonical normal spaces scaled the same way have a common nonzero element \(k_0=[lm]\) for the complementary pair.

At least two of those scaled canonical planes are different. This property is invariant under changes of projective basis and choice of representatives, which give the three scaled planes a common scalar. Normalizing the triple to \(\infty,0,1\), the three planes become
\[
  \langle a+b,a(1+b)\rangle,\qquad
  \langle a+b,1+b\rangle,\qquad
  \langle a+b,b\rangle.
\]
If all three agreed, the last two would force \(a+b=1\), since a binary plane containing \(1,b\) has only those four elements. In these coordinates the first plane is \(\langle1,a^2\rangle\), the last \(\langle1,a\rangle\). Equality would force \(a^2=a+1\), giving precisely the excluded subline.

For the scaled canonical planes put \(A_i'=A(K_i/[jk])\) and \(C_i'=C(K_i/[jk])\), and likewise cyclically. Relations (2) are homogeneous, so the actual scaled planes have invariants \(r_1 A_i'\) and \((r_2/r_1)C_i'\). Since \(k_0\) is a root of each canonical cubic,
\[
          A_i'+A_j'=k_0(C_i'+C_j').
\]
Choose two different planes. Their \(C_i'\) differ, since equality would also give the same \(A_i'\) and the same root polynomial. Subtracting the two root equations for the actual common \(w\) now yields
\[
              r_2\ne0,\qquad w=(r_1^2/r_2)k_0 .
\]
The scalar is the same for every triple. On each fixed ray the six incident triples supply all three nonzero bracket products. Thus \(U_i=\lambda K_i\) for every \(i\), with \(\lambda=r_1^2/r_2\). This step uses only two-bit coefficients and the absence of transverse triples.

## Placing the five affine cosets

Rescale \(Z\) to take \(\lambda=1\). For each triple the intersection of its three scaled canonical normals is one-dimensional, since it contains \(k_0\) and the planes are not all the same. Hence absence of a collinear triple gives exactly the single binary equation
\[
       b_i([jk][lm])+b_j([ik][lm])+b_k([ij][lm])=1
\]
on the five trace functionals that specify the cosets. These ten equations have rank five and are consistent. Their explicit masks and a solution appear in the [placement calculation](five-secants.md#exactly-one-placement). They thus have 32 solutions. A point has \(q\) marks outside its own line and \(q\) other lines through it. Excluding triples consequently gives precisely one further mark on each such line. This also proves sufficiency.

The image of the shears \(Z\mapsto Z+eX+fY\) on the ten target bits has rank at most five and at least four. Rank four would force \(K_0=K_\infty\) and both \(a,b\) to stabilize that binary plane by scalar multiplication, as in the prime-degree proof. The scalar stabilizer of a binary plane lies in the multiplicative group of a field of order at most four. Indeed its scalars together with zero form a field, and the binary dimension of the plane is two. Thus rank four would put the five directions in the excluded four-element subline. The shears act transitively on all 32 solutions. For a fixed point set a scalar that preserves every \(K_i\) must be one. Otherwise every \(K_i\) would be proportional to the four-element field, placing every four-point cross-ratio in that field. Hence the kernel of the action on the full projective pencil has size \(q^2/32\).

## The four-element subline

Now normalize the five directions to all of \(\mathrm{PG}(1,4)\). Every canonical plane \(K_i\) equals the embedded \(\mathbb F_4\). The first relation in (2) still holds, so all five \(A(U_i)\) coincide. For any triple the three scaled actual normals share a nonzero \(w\). Scaling by a nonzero bracket from \(\mathbb F_4\) preserves \(A\), since the cube of the bracket is one. A binary plane is determined by \(w\ne0\) and \(A\). Its other two nonzero elements solve \(wy(w+y)=A\). Thus the three scaled actual planes are equal, for every triple. Applying this first to \(\infty,0,1\), then to \(\infty,0,\omega\) with \(\omega\in\mathbb F_4\setminus\mathbb F_2\), shows that the common plane on \(\infty,0,1\) is stable under \(\omega\). The other two planes agree with it as well. All five are one scalar multiple of \(\mathbb F_4\).

Normalize that scalar to one. Each affine fiber is now the preimage of a singleton under \(\operatorname{Tr}_{E/\mathbb F_4}\). A transverse line inherits its intersection number from the smaller plane, and trace is onto. The five singletons therefore form a five-point oval in \(\mathrm{PG}(2,4)\) with nucleus \(N\). Any five points with no three collinear lie on a nonsingular conic in this order. The coefficients of a conic satisfy five homogeneous linear equations in six unknowns, and a degenerate conic can cover at most four such points. Each radial line is the unique tangent at its mark. Since the common nucleus is \((0,0,1)\), the conic's equation takes the form \(Z^2=eX^2+fXY+gY^2\), \(f\ne0\): the polar form annihilates \(N\) and the conic omits \(N\). Shears remove \(e,g\), and a scalar normalizes \(f\). These maps fix every direction and lift through the trace. This proves uniqueness in the remaining case. A projectivity inducing the identity on the full pencil of the base conic has unit scalar and zero shears. Upstairs, the allowable shears have both coefficients in the trace kernel, giving kernel size \(q^2/16\).

## Enumeration and independent checks

To count semilinear equivalence classes, normalize an ordered triple of directions to \(\infty,0,1\) and store the remaining unordered pair. Repeating this for all 60 ordered triples and all powers of Frobenius gives the entire orbit of normalized pairs. Its size divides \(60h\). The quotient is the direction stabilizer order. Each direction automorphism lifts by uniqueness, so multiplying that order by the projective kernel above gives the full point-set stabilizer.

| Field order | Long line size | Inequivalent point sets | Translation classes |
| ---: | ---: | ---: | ---: |
| 16 | 4 | 3 | 2 |
| 32 | 8 | 3 | 1 |
| 64 | 16 | 11 | 4 |
| 128 | 32 | 21 | 3 |
| 256 | 64 | 81 | 8 |
| 512 | 128 | 251 | 11 |

For 16 and 32 the counts and all automorphism orders agree with the published censuses. At 64 a second exhaustive search takes each of the eleven direction pencils and enumerates every binary normal plane up to scalar on the first line. On each remaining line it uses only the exponent-three relation and necessary common normals to enumerate shapes. It tries all possible centered cosets and checks actual collinear triples by direct point addition. Every valid placement is carried to the constructed arc by a projectivity fixing each of the five directions. The same test runs at 16 and 32. The earlier [independent check at 128](verify_five_secants.py) uses elimination at three exponents. [Orbit counter](pencil_classes.py) · [Composite-field verifier](verify_composite_pencils.py) · [Computed witnesses and weights](results/five-secants-composite.json)
