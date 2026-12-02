# Gaps at the top of the projective non-hitting spectrum

Choose any \(q+1\) points \(S\) in \(\mathrm{PG}(2,q)\), and count the lines which miss them. The maximum is \(M=q(q-1)/2\). Put \(d=M-u_0(S)\). For every binary prime power \(q\ge32\), there are multiple gaps near the maximum. In particular **no integer deficit from \(q/2+1\) through \(3q/4-4\) occurs**, although \(q/2\) and \(q-4\) both occur, and there is already a gap between zero and \(q/2-1\).

Huczynska, Klawuhn and Paterson explicitly ask whether there can be a second gap at the top. Li and Pott previously determined the first three even-order values. We use Weiner and Szőnyi’s stability theorem to continue from those three values. Their paper also examines the nearby problem for sets of size \(q+2\). Here the set has size \(q+1\), and there is no prescribed point, tangent or direction. [Open Problem 2](https://arxiv.org/html/2510.04675v2#S5) · [Li and Pott, Theorem 2.8](https://arxiv.org/pdf/2003.06678#page=7) · [Weiner and Szőnyi, Theorem 1.1 and §4](https://real.mtak.hu/21824/1/stabeven_final.pdf#page=2)

## The spectrum through \(3q/2\)

For \(q=2^h\ge64\), the table is exhaustive. Brackets include both endpoints and every integer between them. Write \(T=3q/2\). An even set meets every projective line in an even number of points.

| Deficits | Existence condition |
| --- | --- |
| \(0,\ q/2-1,\ q/2,\ [q-4,q-1],\ [T-9,T]\) | Every such order |
| \(3q/4-3,\ 3q/4-2,\ 3q/4,\ [5q/4-7,5q/4]\) | A KM-arc of type four exists at this order |
| \(T-11\) | An even set of \(q+6\) points exists with zero six-secants |
| \(T-10\) | An even set of \(q+6\) points exists with at most one six-secant |

At \(q=32\) the entire list of deficits through 48 is **0, 15, 16, 21, 22, 24, 28–31 and 33–48**. At 64 the table gives 28 witnessed deficits. Two further values, 85 and 86, have exactly the even-set conditions above. At 128 the maximum is 8,128. For example, attaining 8,035 missed lines is equivalent to the existence of a 132-point type-four KM-arc. [Witness coordinates and all intersection distributions](results/non-hitting-witnesses.json) · [Coordinate construction and direct incidence verifier](non_hitting.py)

## Reduction to at most seven point changes

Write \(x_i\) for the number of lines with \(i\) points of \(S\). Set \(c(0)=c(1)=c(2)=0\) and \(c(i)=\binom{i-1}{2}\) for \(i\ge3\). Counting lines, incidences and unordered pairs gives
\[
 d=\sum_i c(i)x_i,\qquad x_1=q+1+\sum_{i\ge3}i(i-2)x_i.
\]
Thus the number \(w\) of odd secants satisfies
\[
 w=q+1+4d-4\sum_{i\ge4}\left\lfloor(i-2)^2/4\right\rfloor x_i.
\]
The maximum \(M\) follows as well, since an oval has cost zero.

If \(d\le3q/2\) and \(q\ge64\), then \(w\le7q+1<(\lfloor\sqrt q\rfloor+1)(q+1-\lfloor\sqrt q\rfloor)\). At 64 the threshold is 513. For larger binary orders the quadratic \( (b+1)(q+1-b)\) increases from \(b=8\) to \(b=\lfloor\sqrt q\rfloor\), so \(9(q-7)\) suffices throughout. At \(q=32\) the threshold is 168, and \(d\le32\) suffices. The stability theorem supplies a unique even set \(E\) at symmetric difference \(r=\lceil w/(q+1)\rceil\) from \(S\). It is nonempty, and has even size, by summing the incidences on the pencil of a point outside it. Every point of \(E\) needs a companion on each of its \(q+1\) lines, so \(|E|\ge q+2\).

Here \(r\) is odd, at most seven (five at 32 in the stated range). The odd secants of \(S\) are exactly the odd secants of its \(r\) flipped points. On a line containing \(j\) flips the difference between incidences and odd secants is \(2\lfloor j/2\rfloor\le 2\binom j2\). Therefore \(w\ge r(q+1)-r(r-1)\). In particular five flips require \(d\ge q-4\), and seven require \(d\ge T-9\). It suffices to classify one, three and five changes and construct every integer in the last interval.

## Hyperovals

If \(|E|=q+2\), all its occupied lines are bisecants, so \(E\) is a hyperoval. A single deletion gives zero. If two points are removed and one external point is added, the latter sees \(q/2+1\) secant pairs before deletion. The deletions hit either one or two of its pairs, giving \(q/2\) or \(q/2-1\). Both positions exist.

Remove three points \(D\) and add two external points \(X,Y\). For \(P=X,Y\), let \(p(P)\) count the joins of two deleted points through \(P\); it is zero or one. Adding \(P\) alone costs \(q/2-2+p(P)\). When \(X,Y\) are both added there is one further unit exactly if \(XY\) contains a retained hyperoval point. Hence the possible deficits are \(q-4,\ldots,q-1\). For the first two, choose a line missing or meeting the hyperoval and avoiding \(D\); choose both new points on it away from the three deleted sides and the hyperoval. For the third choose two new points on one deleted side. For the fourth take the intersections of two different deleted sides with a secant avoiding \(D\). These intersections are distinct external points.

## KM-arcs of type four

If \(|E|=q+4\), each point lies on one four-secant, and all its other lines are bisecants. Its \(q/4+1\) four-secants pass through one external nucleus \(N\), by the KM concurrence theorem. Its total cost is \(3(q/4+1)\). Deleting \(0,1,2,3,4\) points on a four-secant reduces its cost by \(0,2,3,3,3\), respectively. Three deletions distributed as \(1+1+1,2+1,3\) give \(3q/4-3,3q/4-2,3q/4\). [Concurrence result and coordinates of the known examples](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v24i1p51/pdf/#page=2)

With four deletions \(D\) and one insertion \(Y\), let \(L\) be the total loss on the four-secants. For the partitions \(4,3+1,2+2,2+1+1,1+1+1+1\), it is respectively \(3,5,6,7,8\). Let \(j\) count four-secants through \(Y\), and \(a\) count previously occupied lines through \(Y\) entirely emptied by \(D\). Adding a point to a line of current size \(m\) costs \(\max(m-1,0)\). Before deletions, summing over the pencil of \(Y\) gives \(q/2+2+j\); deleting four points lowers this sum by \(4-a\). The resulting deficit is
\[
                         5q/4+1-L+j+a.
\]

For \(Y\ne N\), \(j=0\) or \(1\) and \(a\le2\). When \(D\) is on one four-secant, an emptied line can only be that four-secant itself; \(j+a\le2\). For all other partitions \(L\ge5\). These bounds give the interval \([5q/4-7,5q/4]\). For each partition choose \(Y\) on an unoccupied line of the pencil at \(N\), off every join of two deleted points and outside \(E\). This gives \(j=a=0\), and offsets \(-7,-6,-5,-4,-2\) relative to \(5q/4\). A point on another four-secant avoiding the joins gives offsets \(-3,-1\) for partitions \(3+1,4\). A new point on the fully deleted four-secant gives zero. There are at most six deleted joins to avoid; every line chosen has ample points even at order 32. At \(N\), \(j=q/4+1\) and \(a=1\) for partition \(4\), zero otherwise. The resulting offsets relative to \(T\) are \(0,-3,-4,-5,-6\); all are covered below.

## The two conditional values

If \(|E|=q+6\) and \(r=5\), delete five points. Every point of \(E\) lies on a single six-secant or on exactly two four-secants. Counting the two sorts of points gives \(2x_4+6x_6=q+6\): the \(6x_6\) points have no four-secant, and all other points are counted twice on four-secants. Thus \(3x_4+10x_6=T+9+x_6\) is the initial cost. Every deletion lowers the cost by at most four, giving \(d\ge T-11+x_6\).

One can attain this lower bound for any such \(E\). Choose five points, successively avoiding shared four- and six-secants. Each chosen point excludes itself and at most six other choices, so there are enough points. If \(x_6=0\), one also attains one higher: take a pair on one four-secant, then choose the remaining three points avoiding all shared four-secants. Exactly one unit of loss is forfeited. This proves both equivalences since the other families cannot give \(T-11\) or \(T-10\) for \(q\ge64\). These existence conditions require no assumption about whether a \(q+6\) even set is available at the given order. [The related even-set question in Remark 4.12](https://real.mtak.hu/21824/1/stabeven_final.pdf#page=16)

## Ten consecutive constructions

Remove four points \(D\) from a hyperoval \(H\), then add three distinct external points. Define \(p(P)\) as before, now taking values \(0,1,2\). Each point costs \(q/2-3+p(P)\) on its own. When the additions form a triangle the extra cost \(e\) counts its sides hitting \(H\setminus D\). For collinear additions the extra cost is one if their line misses \(H\setminus D\), three otherwise. These follow by taking successive differences of \(c(m)\) on the lines shared by additions. Thus
\[
                         d=T-9+\sum_P p(P)+e.
\]
It remains to exhibit increments from zero to nine. The following constructions work for \(q\ge32\).

* **Zero through three.** Choose a triangle having the desired number of hyperoval secants as sides, with external vertices. Choose its sides successively, avoiding the previously chosen hyperoval endpoints and the intersection of the first two lines. At most five pencils are forbidden, fewer lines than either the \(q(q-1)/2\) external lines of a hyperoval or its \((q+2)(q+1)/2\) secants. Choose four points of \(H\) away from the sides so no join of two passes through any triangle vertex. Each earlier chosen point excludes itself and at most three mates. Then every \(p(P)\) is zero.
* **Three through six.** Use four conic points \(D\) of a regular hyperoval. Choose a secant missing \(D\) and the three diagonal points of their quadrangle. The six intersections with the joins of pairs of \(D\) are distinct, outside \(H\), and have \(p=1\). Other external points on the secant have \(p=0\). Select three with the prescribed number of single incidences. Their common line gives \(e=3\).
* **Seven.** Choose a secant through exactly one diagonal point and no point of \(D\). Use that diagonal point and two of the four single intersections from the other deleted joins. Then \(\sum p=4\) and \(e=3\).
* **Nine.** Take the coordinate frame \(D=\{(1,0,0),(0,1,0),(0,0,1),(1,1,1)\}\). For \(b\notin\{0,1\}\), the nonsingular conic \(XY+bXZ+(1+b)YZ=0\) contains the frame. Adjoin its nucleus \(N=(1+b,b,1)\) to obtain \(H\). The three exterior diagonal points \(U=(1,1,0), V=(1,0,1), Z=(0,1,1)\) lie on \(X+Y+Z=0\), which also contains \(N\). All three have \(p=2\); the collinear correction is three.
* **Eight.** In the same coordinates use \(U,V,W=(0,1,u)\) with \(u\notin\{0,1\}\). The three contributions are \(2,2,1\). The line \(UV\) contains \(N\). On \(W+tU\) and \(W+tV\) the conic equations are \(t^2+(1+u)t+(1+b)u=0\) and \(bt^2+b(1+u)t+(1+b)u=0\). Write \(z=u/(1+u)^2\). Both quadratics have two roots if \(\mathrm{Tr}(z)=\mathrm{Tr}(bz)=\mathrm{Tr}(z/b)=0\). These three binary linear conditions have a common nonzero solution since \(h\ge5\). Write \(z=v^2+v\) and set \(u=1+1/v\). Both sides meet retained conic points because neither passes through a frame point. This gives \(e=3\).

The finite exceptional order 32 needs stability only through \(d=32\). There the five-change analysis imposes the displayed list. Above 32 the known order-32 KM-arc supplies all of 33–40, and the hyperoval supplies 39–48. This proves the entire claimed range. To regenerate the certificates, run \(\texttt{python non_hitting.py --output results/non-hitting-witnesses.json}\). Each record specifies the starting coordinates, point changes, the exact number of lines missed and the complete intersection histogram.
