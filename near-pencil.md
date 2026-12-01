# Gaps near a pencil

Let one line of each direction be chosen in the affine plane over a finite field of order \(q\). Suppose \(q+1-k\) pass through a point \(O\), with \(2\le k\le q\) others. There is a nonnegative integer \(E\) such that the union size is

\[
q^2-kq+\binom{k+1}{2}+E,\qquad 0\le E\le\binom{k}{2}.
\]

The following restrictions apply to the entire family of \(k\)-line perturbations.

* In odd characteristic, \(3E\ge k-1\).
* For even \(k\), \(4E\ge k\) in all characteristics. If \(k\) is divisible by four and \(k\ge8\), equality is impossible.
* For odd \(k\ge5\), \(E=1\) is impossible in every characteristic.
* In characteristic two, \(E=0\) is attained whenever \(k=2^h-1\) and the field has dimension at least \(h\) over its prime field.

For fixed \(k\) the statements give exclusions for **all** Kakeya presentations once \(q\ge(k+1)^2\). For \(k=5\), the [complete band classification](five-rays.md) determines every offset.

## A set of vectors

Take \(O\) as origin. Write the \(k\) displaced lines as \(v_i\mathbin{\cdot}x=1\), where the vectors \(v_i\) are nonzero and pairwise nonparallel. On the missing ray \(v_r\mathbin{\cdot}x=0\), choose the coordinate in direction \((-v_{r,y},v_{r,x})\). The \(k-1\) arrivals have coordinates \(1/\det(v_r,v_i)\). A ray loses one new point for each arrival after the first at an occupied position. If \(D\) counts the repeated arrivals, the original central lines cover \(q^2-k(q-1)\) points, and the moved lines add \(k(k-1)-D\). Thus the size is \(q^2-kq+k^2-D\).

In the plane containing \(X=\{0,v_1,\ldots,v_k\}\), call the spans of the \(v_i\) the *allowed directions*. Two arrivals coincide on ray \(r\) exactly when \(v_i,v_j\) lie on a line in direction \(v_r\). Let \(B\) count unordered pairs of points of \(X\) in other directions. For every line in an allowed direction containing \(m\ge3\) points of \(X\), add \(\binom{m-1}{2}\) to a sum \(T\). The line through zero in each allowed direction contains exactly two points and contributes no repeated arrivals. An occupied parallel containing \(m\) vectors contributes \(m-1\) repetitions against \(\binom{m}{2}\) pairs. Summing over the directions gives

\[
E=\binom{k}{2}-D=B+T.
\]

Call a point regular if it sees all \(k\) other points in distinct allowed directions. At most \(2B+3T\) points are irregular. Every irregular point is an endpoint of a pair counted by \(B\) or belongs to a line counted by \(T\), and \(m\le3\binom{m-1}{2}\) for \(m\ge3\).

## Why the characteristic matters

Fix one representative vector \(u_d\) for each allowed direction. From a regular point \(P_i\), write \(P_j-P_i=a_{ij}u_d\) and put \(g_i=\prod_{j\ne i}a_{ij}\). For regular \(P_i,P_j\), put \(w=P_j-P_i\). For every other \(h\),

\[
\det(P_h-P_i,w)=\det(P_h-P_j,w).
\]

Take the product over \(h\), then cancel the nonzero product of \(\det(u_d,w)\) over all directions other than that of \(w\). The result is \(g_i/a_{ij}=g_j/a_{ji}\), hence \(g_i=-g_j\). Three regular points force characteristic two. In odd characteristic at least \(k-1\) points are therefore irregular, which proves \(3E\ge k-1\).

Now suppose \(k\) is even, so \(|X|\) is odd. Let \(s\) count singleton intersections with lines in allowed directions. At a vertex, each neighbour in a disallowed direction contributes one missing direction. An allowed line with \(m\ge3\) vertices through it contributes another \(m-2\). Summing gives \(s=2B+\sum m(m-2)\le2B+3T\). Every allowed direction has at least one line of odd occupancy. Across the \(k\) directions, at most \(T\) of these lines have occupancy at least three. Thus \(k\le s+T\le2B+4T\le4E\).

If \(k=4t\) with \(t\ge2\), the odd-characteristic bound already exceeds \(t\). In characteristic two, equality would require \(B=0\), precisely \(t\) triple lines and exactly one line of odd occupancy in each direction. Let \(\Sigma=\sum_{P\in X}P\). In the quotient by each allowed direction, all even occupancies cancel. This puts \(\Sigma\) on all \(4t\) odd lines. If \(\Sigma\notin X\), their intersections with \(X\) are disjoint and contain \(3t+3t>4t+1\) points. If \(\Sigma\in X\), the lines of the \(k\) directions through it are all singletons or triples. Each triple accounts for two neighbours, so \(2t\) triples would be needed through \(\Sigma\). Only \(t\) exist.

## The missing first offset

Suppose \(k\) is odd, \(k\ge5\), and \(E=1\). If \(B=0\), there is exactly one triple line. All vertices off it are regular, so in its direction they must be paired. Their number is \(k-2\), which is odd.

The remaining case has one disallowed pair and no triple lines. Its two endpoints each miss one allowed direction. Since \(|X|\) is even, the count of unpaired vertices is even in every direction. Both endpoints therefore miss the same direction \(d\). All other vertices are regular, which already rules out odd characteristic. In characteristic two the vector sum of the vertices lies in the direction subspace of each perfect pairing. There are at least two different such directions, so the sum is zero. Pairing the remaining vertices in direction \(d\) now puts the sum of the two exceptional endpoints in \(d\). Their difference also belongs to \(d\), contradicting the choice of the disallowed pair.

For the zero offset in characteristic two, choose an \(h\)-dimensional binary subspace \(H\) of the field and take \(X=\{(t,t^2):t\in H\}\). Each difference has slope equal to its nonzero first coordinate. From every point the slopes run once over \(H\setminus\{0\}\). This gives \(B=T=0\). In general the equation \(E=0\) says precisely that every pair joins in one of the \(k\) allowed directions and no three vertices are collinear. In projective language this is a hyperfocused arc with its focus points on the line at infinity.

## When a different pencil cannot give the same size

Write \(j=q+1-M\), where \(M\) is the greatest concurrency anywhere, and \(x_0\) for uncovered points. The incidence inequalities are

\[
j(q-j)\le x_0,\qquad \frac{qj}{q+1-j}\le x_0,\qquad
x_0\le jq-\binom{j+1}{2}.
\]

The proposed \(k\)-band has \(kq-k^2\le x_0\le kq-\binom{k+1}{2}\). For \(q\ge(k+1)^2\), the last upper bound for \(j\le k-1\) falls below this interval. For \(k+1\le j\le q-k-1\), the first lower bound is at least \((k+1)(q-k-1)\), strictly above the interval. For \(j\ge q-k\), the second lower bound is at least \(q(q-k)/(k+1)>kq\). Thus \(j=k\). [De Boeck and Van de Voorde, proof of Theorem 2.3](https://backoffice.biblio.ugent.be/download/8718857/8718859#page=3)
