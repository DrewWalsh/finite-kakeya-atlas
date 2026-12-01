# The quadratic associated polynomials at order 128

**No KM-arc of type four in the Desarguesian plane of order 128 can have an associated polynomial of binary algebraic degree at most two.** The 132-point existence problem remains open. This calculation gives a negative answer for one pair of parameters to the possibility raised in Remark 26 of Vandendriessche’s paper. The same search gives two classes at type eight, 25 at type sixteen and 21 at type 32. For these counts, equivalence means the full projective semilinear group. The [five-direction theorem](five-secants.md) implies that at type 32 this is also the unrestricted classification. [Original question, Remark 26](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v24i1p51/pdf/#page=9)

## Parity equations

Write \(F=\mathbb F_{128}\). Use homogeneous coordinates in which the nucleus is \((0,0,1)\), one long secant is the line at infinity, and a point on that line is \((0,1,0)\). The affine points take the form \((1,f(x),x)\). A horizontal translation of the drawing makes \(f(0)=0\). These are the coordinates in which the literature defines the associated polynomial. A slope in the graph \(x\mapsto f(x)\) either meets the graph once in every parallel line or has only even-sized fibers. In the first case it contributes a permutation of \(F\). In the second case repeated values cancel in characteristic two. Consequently, for every \(m\in F\) and \(0\le k<127\),
\[
                    \sum_{x\in F}(f(x)+mx)^k=0.
\]
Expanding in \(m\) and using the binary digits of the binomial coefficients gives
\[
                    \sum_x x^i f(x)^j=0\qquad(i\mathbin{\&}j=0,\ i+j<127).
\]
When \(j>0\), this extracts the coefficient at \(e=127-i\) in \(f^j\) reduced modulo \(x^{128}-x\). In other words, every strict binary supermask of \(j\) must have coefficient zero. The case \(j=1\) eliminates every odd degree except the linear term.

Suppose \(f=Q+L\) where \(L\) is binary linear. The possible terms of \(Q\) now have exponents \(2^a+2^b\) with \(1\le a<b\le6\). Write their coefficients as \(c_{ab}=c_{ba}\). Frobenius shifts digit positions modulo seven. For \(j=1+2^s\), \(s=1,2,3\), the forbidden four-digit coefficients of \(f^j\) are the two-by-two minors of
\[
              (c_{s,k})_k,\qquad (c_{-s,k-s}^{\,2^s})_k,\qquad k\notin\{0,s\}.
\]
Indeed one factor of \(Q Q^{2^s}\) must supply digit \(s\) and the other digit zero. Four digits can survive in the result only in the absence of any carry. Thus the two vectors have joint rank at most one. For the forbidden three-digit coefficient on \(\{0,s,k\}\), the contribution from \(L\) lies in their span. The coefficients from \(Q Q^{2^s}\) must therefore form a vector in that same span. Finally take every three-digit \(j\) up to cyclic rotation. Its forbidden six-digit coefficients depend only on \(Q\). These are necessary conditions for any of the arc types.

## Enumerating the coefficients

Each minor imposes equality of two products. Their zero patterns agree, leaving 88 of the \(2^{15}\) possible supports. Use the polynomial modulus \(x^7+x^6+1\), with the polynomial variable as a multiplicative generator. Taking logarithms turns the nonzero minor equations into linear equations modulo 127. Scaling input and output makes the first two nonzero coefficients one. The exponent difference is invertible modulo 127, so this loses no cases. With one nonzero coefficient only an output scaling is needed.

The nullities after normalization range from zero to four. The three-digit and six-digit equations are Laurent polynomials in the remaining nonzero coefficients. Multiplication by a nonzero monomial preserves their zero sets. The search solves for a variable whenever that variable appears in just one term of an equation, then enumerates the remaining parameters. Frobenius conjugation allows the first nonzero logarithm to be the least member of its doubling orbit. A separate exhaustive loop evaluated 38,041,408 normalized assignments and recovered exactly the same 21 coefficient tuples. Direct field evaluations check the symbolic coefficients at 12,090 individual moments. Published positive controls at 32 and 64 pass the same incidence and moment checks. [Coefficient search](quadratic_arcs.py) · [Independent field-sum checks](verify_quadratic.py) · [All 88 supports and 21 survivors](results/quadratic-128.json)

One survivor is zero. Five are monomials of exponents 6, 18, 20, 40 and 96. The other 15 give polarized forms with radical of size 16. Here the polar form is \(B(x,t)=Q(x+t)+Q(x)+Q(t)\). For each radical vector \(t\), translation by \((f(t),t)\) preserves the affine graph and fixes infinity pointwise. A 132-point solution would have a stabilizer of size at least 16, contradicting the [independent upper bound of four](arc-directions.md#the-group-bound). For the five monomials every nonzero \(t\) gives a kernel of size two in \(x\). Hence at most \(2\cdot127=254\) ordered unequal input pairs can have the same value of \(f\), for any \(L\). A four-to-one function would require \(128\cdot3=384\). The zero case would be an additive associated polynomial and give an excluded translation arc. A second computation below exhausts the linear parts directly.

## Completing and identifying the graphs

For a fixed \(Q\), a shear removes the scalar \(x\) term in \(L\). This leaves 42 binary unknowns. For a \(w\)-digit \(j\), the coefficients of \(f^j\) at exponents of weight greater than \(2w-2\) are affine in those unknowns. Any product with two linear factors has at most \(2w-2\) digits before carries, and cyclic carries only decrease their number. The cases \(w=2,3,4\) yield binary linear equations. Input translation by \(t\), accompanied by a constant correction, adds \(B(x,t)\) to \(L\). We quotient by these translations using binary elimination. One monomial becomes inconsistent. Four leave a unique linear part and each of the 15 other candidates leaves an affine space of dimension 18.

A native loop checks all **3,932,164** surviving linear parts. At the origin, at most one slope can repeat. Its multiplicity must be \(t-1\) for a type-\(t\) arc. After translating the origin to any other graph point, the entire slope multiset must agree. This condition is sufficient. After a shear the repeated slope is zero. The graph then meets each occupied row in \(t\) points. The directions missing from every point of the graph give the \(t-1\) additional points at infinity, along with the vertical direction. Every remaining line through a graph point is a bisecant. Lines through two points at infinity are the line at infinity itself. We implement this test with the distinct derivative rows of \(Q\) and Gray-code updates in \(L\). [Linear equations](quadratic_lines.py) · [Complete slope test](QuadraticLines.cs) · [Surviving linear parts](results/quadratic-lines-128.json)

For \(Q=0\) enumerate the possible kernels and images of \(L\). Normalize each kernel under scalars and Frobenius, and each image under scalars. Extend a binary isomorphism from \(F/\ker L\) to the image one basis vector at a time. Every nonzero coset sent to \(v\) determines slopes \(v/x\) as \(x\) ranges over that coset. A repeated nonzero slope rejects the branch. Across types \(2,4,8,16,32,64,128\) the normalized map counts are respectively \(6,0,0,0,6,1,1\). The six maps at type 32 lie in three of the classes below. [Additive exhaustion](linear_arcs.py) · [Additive witnesses](results/linear-128.json)

| Long line size | Projective semilinear classes | Stabilizer orders and numbers of classes |
| --- | ---: | --- |
| 4 | 0 | |
| 8 | 2 | 896 (2) |
| 16 | 25 | 128 (7), 256 (13), 384 (3), 1,792 (2) |
| 32 | 21 | 512 (18), 2,048 (3) |

Each equivalence fixes the unique nucleus. Its action on directions is determined by three images and one field automorphism. For each such action we enumerate the remaining multiplier in the last coordinate using a pair of points on one ray, then enumerate both shears using two distinct rays. Every candidate must carry every marked point onto the target. This finds every equivalence and counts every automorphism. An additional verifier reconstructs each sparse polynomial in a separate implementation of field arithmetic, counts all 16,513 lines and checks all 129 possible elation axes on each of the 48 representatives. [Equivalence search](quadratic_classes.py) · [Coordinates and group orders](results/quadratic-classes-128.json) · [Direct line verifier](verify_catalogue.py) · [The ten non-elation examples](ten-pencils.md)

## Reproducing the calculation

Run the following in PowerShell 7 with Python 3.10 or later. The native loop uses the .NET runtime built into PowerShell. The two temporary JSON files hold intermediate linear systems and matching graph indices.

```powershell
New-Item -ItemType Directory -Path .work -Force | Out-Null
python quadratic_arcs.py .work/parts.json
python verify_quadratic.py
python linear_arcs.py 128 .work/additive.json
python quadratic_lines.py .work/parts.json .work/cases.json
Add-Type -Path ./QuadraticLines.cs -CompilerOptions '/optimize+'
[QuadraticLines]::Run((Get-Content .work/cases.json -Raw)) | Set-Content .work/lines.json
python quadratic_classes.py .work/cases.json .work/lines.json .work/additive.json .work/classes.json
python verify_catalogue.py
python arc_comparisons.py
python verify_five_secants.py
```
