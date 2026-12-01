# Five lines away

**Theorem.** For every finite field of order \(q\ge36\), the complete Kakeya spectrum in the closed interval \([q^2-5q+15,q^2-5q+25]\) is as follows. Add the offsets in this table to \(q^2-5q\).

| Field | Offsets |
| --- | --- |
| Characteristic two, odd extension degree | 18 through 25 |
| Characteristic two, even extension degree | 15, 17 through 25 |
| Characteristic three, odd extension degree | 19 through 25 |
| Characteristic three, even extension degree | 18 through 25 |
| Characteristic five or seven | 17 through 25 |
| Characteristic greater than seven, 5 a square in the field | 17 through 25 |
| Characteristic greater than seven, 5 a nonsquare in the field | 17, 19 through 25 |

In particular, offset 16 is always missing. Offset 15 occurs precisely when the field has characteristic two and contains a copy of the field of order four. The two neighbours 17 and 18 can each be present without the other.

The [largest-crossing bounds](near-pencil.md#when-a-different-pencil-cannot-give-the-same-size) force every set of any of these sizes to have exactly \(q-4\) lines through some point. Thus it suffices to move five lines of a pencil. In the notation of [the vector construction](near-pencil.md#a-set-of-vectors), the size is \(q^2-5q+25-D\). We classify all repeated-landing counts \(D\) from zero through ten.

## A finite reduction independent of field size

Normalize the five noncentral lines to \(v_i\mathbin{\cdot}x=1\), where the five nonzero vectors are pairwise nonparallel. Write \(p_{ij}=\det(v_i,v_j)\), with \(p_{ji}=-p_{ij}\). Each of the five rows \(r\) contains four nonzero entries \(p_{ri}\) with \(i\ne r\). The contribution to \(D\) is four minus the number of distinct entries in that row.

Record a repeated equality \(p_{ri}=p_{rj}\) by coloring edge \(ij\) with \(r\). Two different colors on the same edge would put \(v_i-v_j\) in two directions, so they are impossible. Within a row, equality is a partition. Enumerating the partitions of four objects for each of five rows, discarding repeated edges, keeping \(D\ge7\) and quotienting by the 120 permutations of the five indices gives **68** types. The exact recursion and its pruning bound are in [five_patterns.py](five_patterns.py). The pruning charges each partition block of size \(m\) its \(\binom m2-(m-1)\) excess edges. A valid pattern with \(D\ge7\) can spend at most three of its ten edges this way.

For each type, identify the ten minors up to signs as prescribed by its equalities. A nonzero component equal to its negative is impossible in odd characteristic. Scale the first component to one. Between separate blocks in each row retain the inequalities, and require every remaining component to be nonzero. The skew matrix is realizable precisely when all five Pfaffians
\[
p_{ab}p_{cd}-p_{ac}p_{bd}+p_{ad}p_{bc}=0\qquad(a<b<c<d)
\]
hold. Necessity is the determinant identity in dimension two. For sufficiency use \(v_1=(1,0)\), \(v_2=(0,p_{12})\) and \(v_i=(-p_{2i}/p_{12},p_{1i})\) for the other three vectors.

## Exact elimination

The [standalone checker](five_elimination.py) uses rational arithmetic and records every scalar inverted while computing monic Gröbner bases. It reduces the product \(F\) of the required nonzero factors modulo the five equations and imposes \(zF=1\). If \(F\) reduces to zero, the pattern is impossible. The full output includes the equation for \(z\).

The only prime divisors of pivots needed in characteristic zero are **2, 3, 5 and 7**. The reduction identities and their reverse ideal inclusions therefore specialize at every other prime. Leading monomials of monic basis elements persist, and the recorded reductions of the S-polynomials remain valid after specialization. In the four exceptional characteristics the program repeats the entire calculation, including the signed identifications. The following table gives the resulting existence conditions. Each pattern ID lists the ten edge colors in lexicographic pair order, using digits 1 through 5 and 0 for an uncolored edge.

| Characteristic | \(D\) | Necessary and sufficient condition | One surviving type |
| --- | ---: | --- | --- |
| Outside 2, 3, 5, 7 | 7 | \(b^2-b-1=0\) has a root | 5424130540 |
| Outside 2, 3, 5, 7 | 8 | Always | 3502154203 |
| 2 | 7 | A parameter \(t\ne0,1\) exists | 3233133543 |
| 2 | 8 | \(b^2+b+1=0\) has a root | 5424133543 |
| 2 | 10 | \(b^2+b+1=0\) has a root | 3524451123 |
| 3 | 7 | The field contains a root of \(b^2+1\) | 5420134500 |
| 5 | 7, 8 | Both exist in the prime field | 5233104503, 4533150243 |
| 7 | 7, 8 | Both exist in the prime field | 3523153040, 3502154203 |

For example, in generic characteristic just three patterns survive over the algebraic closure. The two with \(D=7\) give \(b^2-3b+1\) and \(b^2-b-1\). Both discriminants are 5. Each root determines the remaining ratio and \(z\) in the same field. The pattern with \(D=8\) has ratios \(3/2,-1/2\). In characteristic two the unrestricted seven-loss family has three other ratios \(t,t+1,t+1\) and inverse condition \(t^8+t^4\ne0\).

## The seven universally available counts

[The witness program](five_witnesses.py) supplies the vectors for \(D=0,\ldots,6\) as well as the exceptional counts above. Each low-count example starts with \((1,0),(0,1)\) and adds three vectors.

* For prime characteristic at least eleven, the coordinates are integers of absolute value at most two. In each determinant row, every nonzero entry and every nonzero difference of two entries has all its prime divisors in \(\{2,3,5,7\}\).
* In characteristic two the entries of the vectors are polynomials of degree at most two in a generator \(t\). Row entries and their differences have degree at most four. The field degree is at least six, so the equality patterns over the polynomial ring persist. Direct calculation at order 64 checks all seven patterns.
* In characteristics three, five and seven the coordinate polynomials have degree at most one. The same argument applies when the field degree is at least three. The remaining order in the theorem is 49. There the formulas take \(t=1+\sqrt{-1}\), with \(t-1\) a root of \(x^2+1\) over the field of order seven. Direct determinant arithmetic gives all seven counts there as well.

To reproduce the reduction, run `python five_elimination.py`. To generate actual coordinates and count their union directly, run `python five_witnesses.py 37 41 49 64 81 125 128 243 343`. The upper-end question relates to the constructive spectrum tabulated by Kyureghyan, Li and Pott. [Their table and open questions](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v28i2p46/pdf/#page=22)
