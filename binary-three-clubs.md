# Binary 3-clubs have nontrivial ranks four, five and six

For an \(h\)-dimensional binary space \(U\subset\mathbb F_{2^h}^2\), a 3-club has one projective point of weight three and every other occupied point of weight one. **For \(h>3\) this happens exactly at \(h=4,5,6\).** Up to invertible semilinear transformations of the defining subspace there is one class at four, one at five and two at six. The two subspaces at degree six define equivalent projective point sets. [Coordinates, stabilizers and 68 exclusion certificates](results/binary-three-clubs.json)

The trace construction gives degree four. De Boeck and Van de Voorde describe the unique degree-five point set in Theorem 3.7. The subfield construction using a scattered graph over \(\mathbb F_8\) gives the known examples at degree six. The degree-six construction is also used in recent work on covering radii. The [binary direction gap](binary-direction-gap.md) rules out \(h\ge9\), so it remains to exclude degrees seven and eight. [Degree-five result](https://arxiv.org/pdf/1512.04818#page=12) · [Subfield construction, Proposition 2.15](https://arxiv.org/pdf/2610.11926#page=6) · [Club classification question, §9](https://arxiv.org/pdf/2209.13339#page=26)

## The eight missing directions form an affine flat

Put the heavy direction at infinity and let \((X,Y):U\to F^2\) be the two coordinate maps. The rank of \(X\) is \(h-3\). The finite slope \(m\) is missed exactly when \(Y+mX:U\to F\) is invertible over the binary field. Choose the first three basis vectors of \(U\) in \(\ker X\). The first three columns of this matrix are constant. Each remaining column depends affinely on the \(h\) bits of \(m\). Thus its determinant is a Boolean polynomial of degree at most \(h-3\).

That polynomial has exactly eight ones. Recall the elementary minimum-weight bound for a nonzero Boolean polynomial of degree \(r\) on \(h\) bits. A nonzero \(r\)-th derivative partitions the inputs into \(2^{h-r}\) binary \(r\)-flats, each containing at least one one. Equality forces the support to be an affine subspace. Indeed each nonzero first difference has degree at most \(r-1\), hence weight at least \(2^{h-r+1}\), while two translates of the support have total size \(2^{h-r+1}\). Thus the translates are equal or disjoint. This also covers the degree-zero case directly. The set of eight missing directions is consequently an affine binary three-space. This argument applies with three replaced by any heavy weight \(s\).

Translate the hole set through zero and scale it to contain one. At \(h=7,8\) there are 651 and 2,667 such three-spaces. These are the numbers of two-dimensional binary spaces in dimensions six and seven. Scaling by the reciprocal of any of the seven nonzero members and applying Frobenius gives respectively 15 and 53 orbits. Every orbit includes its size and a representative in the certificate file.

## Testing the surviving dimensions

Take inversion and an affine change on the projective line to move three holes to \(0,1,\infty\). With the vertical direction now missing, the [determinant identity](binary-direction-gap.md#the-determinant-records-exactly-the-missing-directions) becomes
\[
 P(x_0,\ldots,x_{h-1})=1+\sum_{c\in M}\prod_i(x_i+c^{2^i})
\]
for the seven finite holes \(M\). On assigning field constants to any variables, every two-variable Rayleigh difference must remain a product of two multiaffine polynomials.

Keep three variables \(u,v,z\). Set each other \(x_i\) to the \(2^i\)-th power of a selected hole. Write the resulting difference \(\Delta_{uv}P\) as \(a z^2+bz+c\). A quadratic with no roots in the field is already a contradiction. This gives certificates for every orbit at \(h=7\) and 52 of the 53 at \(h=8\).

For the remaining case use the modulus \(X^8+X^4+X^3+X^2+1\), with coefficients encoded in binary. The three-space is \(\{0,1,10,11,68,69,78,79\}\). Keep indices \(0,1,2,3\). On indices \(4,5,6,7\) use the conjugates of the four normalized hole labels \(0,1,10,69\), respectively. The difference in the first two variables has coefficients
\[
 \begin{pmatrix}78&214&0\\68&146&10\\152&78&68\end{pmatrix},
\]
where row \(j\), column \(i\) gives the coefficient of \(x^iy^j\). It cannot be a product of two bilinears. The slices at \(x=0,1\) each have degree two in \(y\). Assign their two roots to the two factors in both orders and normalize the first leading coefficient at zero to one. There are just 255 nonzero relative scalars to try at one. In every trial the product at \(x=2\) differs from the required quadratic. A difference at any of three \(y\)-values suffices. This eliminates the last orbit.

The [generator](binary_three_clubs.py) expands coefficients and compares the quadratic coefficient in \(x\). The [independent checker](verify_three_clubs.py) starts from binary subspaces in reduced echelon form, computes the Rayleigh difference by evaluating four corners, tries every field element as a root of the one-variable certificates, and uses the third finite slice for the two-variable certificate.

## The positive cases and their equivalences

Choose a missing direction as vertical and the heavy direction as horizontal. The subspace is the graph of a binary map \(f:F\to F\) with a three-dimensional kernel. Normalize the kernel up to scaling and Frobenius and the image up to independent scaling. Enumerate all binary isomorphisms of the quotient onto the image. When a nonzero value is assigned to a coset, its slopes must be distinct from all previously assigned nonzero slopes. This gives 1, 2 and 14 normalized maps at orders 16, 32 and 64. [Exhaustive linear-map enumeration](linear_arcs.py)

Any semilinear equivalence between two such subspaces fixes the unique heavy point and therefore has the form
\[
 (x,y)\mapsto(a x^\sigma+b y^\sigma,\ d y^\sigma),\qquad ad\ne0 .
\]
The kernel and image restrict \(a,d\). Trying every remaining \(b,\sigma\) and checking all graph vectors gives the following classes. Stabilizers are in the full semilinear group on vectors. The images of the standard polynomial-basis vectors determine each map.

| Field order | Binary basis images | Semilinear stabilizer | Linear stabilizer |
| ---: | --- | ---: | ---: |
| 16 | 0, 0, 0, 1 | 32 | 8 |
| 32 | 0, 0, 0, 2, 3 | 4 | 4 |
| 64 | 0, 1, 10, 1, 36, 10 | 336 | 56 |
| 64 | 0, 1, 46, 1, 11, 46 | 336 | 56 |

At degree six, after inverting the slope so the heavy point is at infinity, both representatives miss exactly the embedded subfield \(\mathbb F_8\). The projective point sets therefore agree in these coordinates despite their inequivalent defining subspaces. Their field modulus is \(X^6+X^5+1\). The smaller examples use \(X^4+X+1\) and \(X^5+X^2+1\). The result classifies these binary 3-clubs at every nontrivial extension degree.
