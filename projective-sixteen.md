# The missing projective count at sixteen

In $\mathrm{PG}(2,16)$, seventeen marked points can miss exactly **74 different numbers of lines**. The complete spectrum is
$$
\{0,15,28,29\}\ \cup\ [39,42]\ \cup\ [48,108]\ \cup\ [110,113]\ \cup\ \{120\}.
$$
In particular, 108 and 110 are attainable and **109 is impossible**. The coordinate file contains a witness for every attained count. The [arithmetic tests](projective-spectra.md) dispose of all the low-end exclusions. The high end uses the following order-16 stability result. Weiner and Szőnyi prove stability for even orders *greater than* sixteen. We give the boundary-order argument explicitly. [Their Theorem 1.1](https://real.mtak.hu/21824/1/stabeven_final.pdf#page=2) · [Coordinate witnesses](results/projective-spectra.json) · [Verifier](projective_spectra.py)

## A small word in the binary line code

Take any set $S$ of projective points. Call a line odd if it meets $S$ in an odd number of points. Write $w$ for the total number of odd lines and $s_P$ for the number through $P$. In even order all $s_P$ have the same parity as $|S|$, by counting $S$ on the pencil through $P$. In order sixteen, **every collection of fewer than 65 odd lines produced in this way is the symmetric difference of at most four point pencils**. By duality, every word of weight below 65 in the binary code spanned by projective lines is a sum of at most four lines.

Here is a shortfall inequality used in the proof. For any even line at infinity, choose one of its directions $Z$ to be vertical, and let $P\ne Z$ be a direction with $s_P=s>0$. Then
$$
\sum_{U\ne Z}(s-s_U)_+\le s(s-1),
$$
where $U$ ranges over the other points of the line at infinity. This kind of inequality is also used in §3 of Weiner and Szőnyi. For a direct proof, let $T_y$ be the set of affine intercepts giving odd lines at finite slope $y$. The power sum $M_j(y)=\sum_{t\in T_y}t^j$ is represented by a polynomial of degree at most $j$. For $0\le j<q-1$, sum $(b-ay)^j$ over the affine marks $(a,b)$. Repeated incidences cancel in characteristic two, and marking the ideal point complements $T_y$ without changing the sum because $\sum_{t\in\mathbb F_q}t^j=0$, also at $j=0$ using $t^0=1$. For $j\ge q-1$, interpolation on the $q$ field elements gives the required degree bound.

Form the $s$ by $s$ matrix with entries $M_{i+j}$ for $0\le i,j<s$. Its determinant has degree at most $s(s-1)$. At $P$ the matrix is the product of a square Vandermonde matrix with its transpose and is invertible. At a direction with $h<s$ odd intercepts its rank is at most $h$. By constant row operations at that slope, at least $s-h$ rows vanish there, so the determinant has a zero of multiplicity at least $s-h$. This proves the inequality.

Set $q=16$ and $0<w<65$. Each $P$ with $0<s_P<17$ lies on an even line, which we may choose for infinity. Each odd line contributes to exactly one direction on it. Thus $w\ge16s_P-s_P(s_P-1)=s_P(17-s_P)$. This is at least 66 for $6\le s_P\le11$. Every pencil therefore has size at most five or at least twelve when counted on the odd lines.

Assume all are small, with maximum $s$. Choose $P$ attaining it and an even line through $P$. Another point on that line must also attain $s$. Otherwise every other point has at most $s-2$ by parity. After ignoring the vertical direction the shortfall is at least $2\cdot15>5\cdot4$. Choose a second maximum as vertical. Restoring its $s$ lines to the shortfall bound gives $w\ge s(18-s)$. Counting along any odd line gives $w\le1+17(s-1)$. For $1\le s\le4$ these inequalities are incompatible, and $s=5$ requires $w\ge65$. There must be a pencil with at least twelve odd lines.

Toggle its point in $S$. The weight decreases by at least $2\cdot12-17=7$. Iterate to reach an even set. At most nine toggles are used. Cancel repeated points in pairs and write $r\le9$ for the number left. Their odd-line set has weight at least $17r-2\binom r2=r(18-r)$, since a line with $i$ toggles loses $2\lfloor i/2\rfloor\le2\binom i2$ relative to its raw incidence count. For $5\le r\le9$ this is at least 65. Hence $r\le4$. Such a representation is unique, since the difference of two has at most eight points and the same lower bound excludes zero weight for any nonempty difference. Five points with no collinear triple give weight exactly 65.

## The weight distribution below 65

| Weight | Words | Positions of the toggled points |
| --- | ---: | --- |
| 0 | 1 | Empty |
| 17 | 273 | One |
| 32 | 37,128 | Two |
| 45 | 3,168,256 | Three noncollinear |
| 49 | 185,640 | Three collinear |
| 56 | 178,214,400 | Four with no three collinear |
| 60 | 47,523,840 | Four with exactly three collinear |
| 64 | 649,740 | Four collinear |

For example the weight-60 count is $273\binom{17}3\cdot256$, choosing the long line, its three points, and the off-line point. Uniqueness makes all these numbers count distinct words.

## Why 109 is missing

For seventeen marks let $d=120-u_0$ where $u_0$ counts missed lines. The incidence identity in [the even-order argument](non-hitting-gaps.md) gives $w\le17+4d$. For $d\le11$ this is at most 61. The stability result supplies an even set $E$ differing by at most four points. Every nonempty even set has even cardinality and at least 18 points, since each mark needs a companion on each of its 17 lines. Consequently the number of changes is one or three and $|E|$ is 18 or 20.

An 18-point even set is a hyperoval. A single deletion leaves $d=0$. Removing two and adding one gives $d=7$ or 8 by looking at the paired hyperoval points on the pencil of the inserted point. In a 20-point even set, each mark lies on exactly one four-point line and sixteen two-point lines. Its five four-point lines give initial cost 15. Three deletions on three different such lines reduce this cost by six. Two on one and one on another reduce it by five. Three on one line reduce it by three. The resulting deficits are 9, 10 and 12. None is 11. The accompanying coordinates verify that all the remaining values in the displayed spectrum occur.

The general gap question remains open in other orders. The argument above proves this spectrum and the order-16 weight statement independently of any classification of hyperovals or even sets.

The [two families at the boundary weight](hermitian-weight.md) account for all 6,487,072,704 words of weight 65. The same classification extends to every square binary order of at least sixteen.
