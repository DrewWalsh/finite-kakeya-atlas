# The first light codewords at order thirty-two

In the binary line code of $\mathrm{PG}(2,32)$, every odd-weight word below 189 is a sum of at most five lines. Every even-weight word below 208 is a sum of at most six. Both cutoffs are attained by configurations beyond those descriptions. Across these two ranges there are 18 distinct weights including zero.

In particular **161 and 189 are consecutive odd weights, and 192 and 208 are consecutive even weights**. The coefficient at weight 168, the boundary of the published strict stability theorem at this order, is **1,004,719,625,383,936**. The companion program calculates every coefficient in the two ranges. Weiner and Szőnyi's stability theorem is the starting point. Sun, Zeng and Ma give general congruences and bounds for sums of prescribed numbers of rows. [Strict stability, Corollary 1.2](https://real.mtak.hu/21824/1/stabeven_final.pdf#page=3) · [Sun, Zeng and Ma](https://doi.org/10.1007/s10623-026-01802-4) · [Complete coefficients](results/weights-32.json)

## Two cutoffs

Dualize and let $t$ count the odd lines through a point, and $w$ the total number of odd lines. The [power-sum determinant bound](projective-sixteen.md) gives $w\ge t(33-t)$ for $t<33$. Every pencil count has the parity of $w$. If the largest pencil count is $s=7$ or $8$, choose an even line through its center for the line at infinity. A second point of this line must also have pencil count $s$. Otherwise the determinant shortfall after dropping one vertical direction is at least $2\cdot31=62>s(s-1)$. Choose a second maximum for the vertical direction. Restoring its contribution gives $w\ge s(34-s)$.

Strict stability covers $w<168$ with at most six lines. For odd $168\le w<189$, the first bound rules out all odd pencil counts from 9 through 25. If all pencils have at most seven, a maximum of seven forces $w\ge189$, and a maximum of five or less gives $w\le1+33\cdot4=133$ by counting intersections on any odd line. There is consequently a pencil of size at least 27. Switching its center gives an even word of weight at most $188-(54-33)=167$. By strict stability the original word is a sum of at most seven pencils. Exactly seven would give weight at least $7(34-7)=189$ by pair counting. By parity, at most five suffice.

For even $168\le w<208$, pencil counts 10 through 24 are impossible by the first bound. If all are at most eight, a maximum of eight forces $w\ge208$, and a maximum of at most six gives $w\le1+33\cdot5=166$. Switch a center of size at least 26. The resulting odd weight is at most $207-(52-33)=188$, so the preceding result gives at most five pencils for it and six for the original word. Seven or eight points of a conic give the boundary words after dualizing. Their weights exceed even the raw incidence counts of five or six pencils, respectively.

## Counting all the words

Two different sets of at most six pencils give different words. Their symmetric difference would otherwise be a nonempty set of $j\le12$ switches, which has weight at least $j(34-j)>0$. For up to three points the answer is ordinary collinearity counting. For $k=4,5,6$, separate the sets with a projective frame, four points with no three collinear. A set with no frame has all but at most one point on a line. Indeed, with two exterior points to a line containing at least three marks we can choose two points on that line avoiding its intersection with the exterior pair's join.

Fix a frame and enumerate the remaining zero, one or two points. Each set $S$ arising this way has a directly counted binary weight and a number of frames
$$
f(S)=\binom{k}{4}-\sum_{\ell: j_\ell\ge3}
 \left[\binom{j_\ell}{4}+(k-j_\ell)\binom{j_\ell}{3}\right],
$$
where $j_\ell$ is the number of selected points on the line. The projective group acts transitively on frames. For each weight and frame count, multiply the fixed-frame multiplicity by the total number of frames and divide by $f(S)$. All divisions are exact. Restoring the collinear and almost-collinear sets gives the check $\binom{1057}{k}$ for each $k$. Run **python projective_32_weights.py**. [Enumerator](projective_32_weights.py) · [Coefficients](results/weights-32.json)

## A boundary test for other nonsquare orders

For a nonsquare binary order $q\ge32$, put $b=\lfloor\sqrt q\rfloor$, $e=q-b^2$ and $T=(b+1)(q+1-b)$. If $b$ is even or $e>b$, **every word of weight $T$ is a sum of $b+1$ lines with no three concurrent**.

Indeed $t(q+1-t)>T$ throughout $[b+2,q-b-1]$, by concavity and the endpoint difference $q-3b-3>0$. A pencil of size at least $q-b$ switches the weight below $T$ and down to at most $b(q+1)$. Strict stability then gives at most $b+1$ switches for the original word. Parity and the raw incidence bound rule out at most $b-1$. The pair bound forces general position at equality.

Otherwise every line of the dual support $X$ meets it in at most $b+1$ points. Write $a_i$ for the number meeting it in $i$. When $b$ is even, $X$ has odd weight, so $1\le i\le b+1$ for every intersection. Counting lines, point incidences and pairs gives
$$
\sum_i(i-1)(i-b-1)a_i=(b+1)(q-b^2)(q-b)>0,
$$
which contradicts the sign of every summand. For odd $b$, the support has even line intersections, and the same counts give $\sum_i i(i-b-1)a_i=T(e-b)$. This rules out $e>b$. When $e<b$, the total shortfall from $b+1$ on the lines through a support point is $b-e$. Each nonempty secant must therefore have at least $e+1$ points. For example any other word of weight 1,416 at order 128 could meet lines only in 0, 8, 10, or 12 points. Existence in that remaining case is unresolved here.
