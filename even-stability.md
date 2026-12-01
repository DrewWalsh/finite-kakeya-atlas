# A short list for the smallest even-order unions

Let \(q=2^h\ge32\) and choose one line in each direction of the affine plane over \(\mathbb F_q\). Write \(B=q(q+1)/2\) and \(\delta=|K|-B\). In the range \(0\le\delta\le3q/2\), the exact possibilities are as follows.

| Offsets above \(B\) | Condition |
| --- | --- |
| \(0,\ q/2,\ q-2,\ q-1,\ \text{every integer from }3q/2-6\text{ through }3q/2\) | Every field in the stated range |
| \(3q/4,\ 5q/4-3,\ 5q/4-2,\ 5q/4\) | Exactly when a KM-arc of type four exists in the projective plane over this field |

A KM-arc of type four is a set of \(q+4\) projective points meeting every line in zero, two or four points. Their existence at orders 32 and 64 gives fifteen exact sizes apiece in these initial ranges. At 32 their offsets are **0, 16, 24, 30, 31, 37, 38, 40, 42–48** above 528. At 64 they are **0, 32, 48, 62, 63, 77, 78, 80, 90–96** above 2080.

Blokhuis, De Boeck, Mazzocca and Storme classify through offset \(3q/4\). Weiner and Szőnyi identify the families governing larger sizes and give approximate secant counts. Here we keep the marked line at infinity throughout that analysis to get individual offsets and their converses. The [witness program](even_witnesses.py) uses the published KM examples and directly counts the covered affine points. [Classification through the third size](https://backoffice.biblio.ugent.be/download/4407005/4407006) · [Stability and approximate families, §4](https://real.mtak.hu/21824/1/stabeven_final.pdf#page=13) · [KM-arcs at 32 and 64, Table 2](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v24i1p51/pdf/#page=12)

## From coverage to parity

Adjoin the line at infinity to the \(q+1\) chosen projective lines, obtaining a family \(T\) of \(q+2\) lines. At infinity every point has multiplicity two. Let \(x_m\) count affine points of multiplicity \(m\), and let \(w\) count all points of odd multiplicity. Counting incidences and pairs of the original affine lines gives \(\sum m x_m=q(q+1)=\sum m(m-1)x_m\). Hence \(x_1=\sum_{m\ge3}m(m-2)x_m\). Inclusion and pair counting also give \(\delta=\sum_{m\ge3}\binom{m-1}{2}x_m\). Eliminating \(x_1\) yields

\[
\delta=\frac{w}{4}+\sum_{m\ge4} F(m)x_m,\qquad
F(m)=\left\lfloor\frac{(m-2)^2}{4}\right\rfloor .
\]

We call the last sum \(H(T)\). For other families count all projective points in \(H\), including those at infinity. Thus a quadruple point contributes one, a quintuple two and a sextuple four.

Suppose first that \(\delta<3q/2-6\). Then \(w<6q-24\), which is at most the stability threshold \((\lfloor\sqrt q\rfloor+1)(q+1-\lfloor\sqrt q\rfloor)\). At 32 the thresholds coincide. At 64 and above the latter expression is at least \(9(q-7)\). By duality and Weiner–Szőnyi's Theorem 1.1 there is an even family \(S\) differing from \(T\) by exactly \(r=\lceil w/(q+1)\rceil\) lines. An even family has even multiplicity at every point. The symmetric difference \(R=S\mathbin{\triangle}T\) accounts for the odd points. [Stability theorem](https://real.mtak.hu/21824/1/stabeven_final.pdf#page=2)

Here \(r\le6\). The line at infinity cannot be in \(R\), as it would have a point untouched by the other five flips and of odd final parity. The number of flips in each direction is even, since their point at infinity must have even parity. Six flipped lines would have at least \(6(q+1)-2\binom62=6q-24\) odd points. Indeed at a point of multiplicity \(m\) the loss of incidences from the odd count is \(2\lfloor m/2\rfloor\le2\binom m2\). Thus \(r=0,2,4\).

Every nonempty even family has at least \(q+2\) members. Each point of one member requires another line through it. At size \(q+2\) all its points are double, giving a dual hyperoval. At size \(q+4\) each member meets one quadruple point and has only doubles elsewhere. There are \(q/4+1\) quadruple points. They lie on one line \(N\), by the concurrence theorem for the four-secants of a KM-arc in dual form. At size \(q+6\) each member has either one sextuple point or two quadruple points. With \(n_i\) the number of projective \(i\)-fold points, counting members by these two cases gives \(2n_4+6n_6=q+6\) and \(H(S)=(q+6)/2+n_6\). [KM concurrence theorem](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v24i1p51/pdf/#page=2)

## Two or four flips

Zero flips give a hyperoval and offset zero. Two flips must be parallel and have \(w=2q\). If one belongs to \(T\), we moved a single hyperoval line and \(H(T)=0\), giving \(q/2\). If neither belongs to \(T\), delete two of the three parallel affine members of a \(q+4\) family. Their quadruple point is at infinity and all \(q/4\) finite quadruple points survive. This gives \(3q/4\).

Four flipped lines are either two parallel pairs in distinct directions or four parallels. In the first case their four affine junctions have even multiplicity and \(w=4q-8\). In the second \(w=4q\).

* **Two pairs, two lines in \(T\).** The even family is a hyperoval. Moving two lines can produce a quadruple point only at the junction of the newly added lines. The resulting offsets are \(q-2\) and \(q-1\). Both occur. Choose this junction outside the hyperoval union, or at a double point off the two original lines, and use the parallels through it.
* **Two pairs, one line in \(T\).** Start with a \(q+4\) family. Delete two parallels through its quadruple point \(I\) at infinity. In another direction move a line \(L\) to a parallel. The line \(L\) takes one finite quadruple point down to three. Its replacement meets \(N\) in one point and can meet at most one of the other \(q/4-1\) finite quadruples. Meeting one takes it to five, adding one to \(H\). This yields \(5q/4-3\) and \(5q/4-2\). For either choice take the intersection with \(N\) at a surviving quadruple or at an ordinary finite point other than \(L\cap N\).
* **Four parallels, one line in \(T\).** Replace all three affine parallels of the \(q+4\) family by a fourth parallel. Its \(q/4\) finite quadruples lie on \(N\), itself parallel to the three deleted lines. A replacement distinct from \(N\) gives \(5q/4\). Taking \(N\) raises every finite quadruple to five and gives \(3q/2\).
* **Four flips, none in \(T\).** The even family has \(q+6\) members. With two pairs it has two quadruples at infinity. Each deleted line meets one additional quadruple, so deleting all four reduces \(H\) by at most six. Consequently \(\delta\ge q-2+(q+6)/2+n_6-6=3q/2-5+n_6\). With four parallels the common point at infinity is sextuple. It is the only high-multiplicity point on each deleted line, so \(H\) drops by four and \(\delta=3q/2-1+n_6\ge3q/2\).

The cases exhaust all possibilities because \(T\) contains just one affine line in each direction and \(|S|\ge q+2\). A dual hyperoval is available at every order here. Given any dual KM-arc, take one of its members as infinity. Its unique quadruple point on infinity provides the direction \(I\) used in all the constructions above. This proves both directions of the condition in the table.

## Seven consecutive sizes

For a construction at the previously excluded endpoint \(\delta=3q/2-6\), use \(x=0\) and \(y=mx+m^2\) in characteristic two. At \(x\ne0\) the original union contains \((x,y)\) exactly when the absolute trace of \(y/x^2\) is zero, by the image of \(u\mapsto u^2+u\).

Move three different finite-slope lines. Deleting them first erases precisely their three mutual junctions. Let \(\alpha\) count how many of these the new lines recover. Each new line contains \(q/2\) points outside the original union because its \(q\) intersections with original nonparallel lines come in pairs. If the new lines form a triangle and \(k\) of its vertices are in the original union, exactly \(3-k\) outside points are counted twice when adding the lines. Hence

\[
\delta=3q/2-6+\alpha+k .
\]

If the three new lines meet at an originally covered point, their outside portions are disjoint and \(\delta=3q/2-3+\alpha\).

Use slopes \(0,1,z\) with \(z\notin\{0,1\}\) and \(z^2+z+1\ne0\). First move all three lines by the same vertical offset \(t\). For a pair \(a,b\) of these slopes, the junction of the two new lines is outside the original union precisely when \(\operatorname{Tr}(t/(a+b)^2)=1\). The three coefficients \(1,z^{-2},(1+z)^{-2}\) are linearly independent over \(\mathbb F_2\). They are nonzero and distinct, and their sum could vanish only if \(z^2+z+1=0\). By nondegeneracy of the trace pairing there are \(q/8\) solutions for any pattern of the three bits. For \(k=0,1,2\) at least one bit is one, so all solutions are nonzero. At most three special offsets put a new line through the opposite old vertex. As \(q/8\ge4\), we can choose a solution with \(\alpha=0\). These three choices give the first three consecutive sizes.

For the next three sizes take the new lines
\[
 y=z,\qquad y=x+z,\qquad y=zx+z+u ,
\]
with \(u\ne0,z^2+z\). The first two pass through opposite old vertices and meet each other at \((0,z)\) in the old union. The third misses the remaining old vertex. Thus \(\alpha=2\). Write \(v^2=z\). At the junctions of the third line with the first and second, the respective trace tests for being outside are \(\operatorname{Tr}(v^3/u)\) and \(\operatorname{Tr}((v+1)^3/u)\). This follows by substituting their \(x\)-coordinates \(u/z\) and \(u/(z+1)\) and using trace invariance under squaring. The coefficients are distinct nonzero elements because \(v^2+v+1\ne0\). Each pair of bits has \(q/4\) choices for \(1/u\), enough to avoid zero and \(1/(z^2+z)\). Thus \(k=1,2,3\) are all possible. This gives the next three sizes.

Finally take \(u=0\). The new lines concur at the old point \((0,z)\) and recover all three old vertices, giving \(\delta=3q/2\). We have constructed every integer in the last interval, so its classification needs no stability assumption at the endpoint.

## Coordinates and direct checks

Run **python even_witnesses.py 32 64 --json** for one intercept vector at each of the fifteen sizes. Direction zero is vertical. The program reconstructs both published KM-arcs from their associated polynomials, recovers their four missing ratios, and checks that every projective line meets the corresponding point set zero, two or four times. It counts every resulting union twice, using incidence multiplicities and a set of affine points. The three-line boundary construction works independently of the KM examples. [Order 32 polynomial, Proposition 4](https://pure.aber.ac.uk/ws/files/154781/upr-bnd-min-wt-dual-code-proj-plane-postprint.pdf#page=10) · [Order 64 polynomial, Result 31](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v24i1p51/pdf/#page=12)
