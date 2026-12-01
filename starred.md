# Eleven starred sizes

Kyureghyan, Li and Pott asked for theoretical constructions of the eleven entries marked with a star in their Table 5.1. The orders are seven, eight and nine. Two recipes supply all eleven and extend to infinitely many fields. The table below specifies every line by field operations. [Question 4](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v28i2p46/pdf/#page=23) · [Machine-readable examples](results/starred.json)

## A pencil with three or four shifted lines

Start with every line through the origin. Choose $k$ directions. Replace their lines by parallels with nonzero intercepts. The lines left through the origin cover $q^2-k(q-1)$ points. On each omitted ray, the other $k-1$ replacement lines land away from the origin. Let $d_i$ be the number of repetitions among those $k-1$ landing points, meaning $k-1$ minus the number of distinct landings. The union has exactly

$$
q^2-kq+k^2-\sum_i d_i
$$

points. The intercepts below are in the order vertical, horizontal, slope one, and, when needed, slope $r$. At order eight use $t^3+t^2+1=0$ and $r=t$. At order nine use $t^2=-1$ over the field of three elements and $r=-1$.

| Order | Size | Replacement intercepts | Repetitions on the omitted rays |
| --- | ---: | --- | --- |
| 7 | 36 | 1, 1, 2 | 0, 0, 1 |
| 8 | 44 | 1, 1, 1, 1 | 2, 1, 1, 0 |
| 8 | 45 | 1, 1, 1, $t^2$ | 1, 1, 1, 0 |
| 8 | 47 | 1, 1, $t$, $1+t^2$ | 0, 0, 1, 0 |
| 9 | 56 | 1, 1, 1, 1 | 2, 1, 1, 1 |
| 9 | 58 | 1, 1, 1, $t$ | 1, 0, 1, 1 |
| 9 | 59 | 1, 1, $t$, −1 | 0, 0, 2, 0 |
| 9 | 60 | 1, 1, $t$, $1+t$ | 0, 0, 1, 0 |
| 9 | 62 | 1, 1, $t$ | 0, 0, 1 |

For example, for 56 points all four shifted lines have intercept one. On the vertical ray three lines meet at the same point, costing two. On each of the other three rays a pair meets, costing one apiece. This gives $81-36+16-5=56$. In any field containing the original field, equality of the same landing points is preserved. Each row therefore constructs its size polynomial at every extension order.

## One line of a parabola

Let $q$ be odd. Take $x=0$ together with $y=mx+m^2$ for each slope $m$. The $q$ sloping lines have no triple point. On the vertical line their intercepts are the squares, so adding it gives the known minimum $M=(q^2+2q-1)/2$. Replace the line of slope one by $y=x+1+c$ for nonzero $c$.

Deleting its old position loses one point, where $x=-2$. A point on the replacement line is already on one of the sloping lines precisely when the quadratic in $m$ has discriminant $(x+2)^2+4c$ equal to zero or a square. Write $\chi$ for the quadratic character, taking $\chi(0)=0$. The number of nonsquares among these discriminants is $(q-\chi(-c))/2$. Indeed, the sum of the characters of $z^2+4c$ is −1, since $(w-z)(w+z)=4c$ has $q-1$ ordered solutions. The number of zero discriminants is $1+\chi(-c)$. The vertical line already covers $x=0$, so the new size is

$$
M-1+\frac{q-\chi(-c)}{2}-\mathbf{1}_{\chi(1+c)=-1}.
$$

Choose $-c$ to be a square and $1+c$ a nonsquare. The new size is $M+(q-5)/2$. There are exactly $(q-2+\chi(-1))/4$ such offsets, positive for every odd $q\ge7$. To count them, sum $(1+\chi(a))(1-\chi(1-a))/4$ over $a\ne0,1$. The mixed character sum is $-\chi(-1)$, by completing the square and using the preceding identity.

At order seven choose $c=5$. Then $-c=2$ is a square and $1+c=6$ is a nonsquare. The answer is **32**. At order nine choose $c=t$. The element $-t$ is a square, and $1+t$ has norm −1 to the field of three elements, so it is a nonsquare. The answer is **51**. These are the two remaining starred entries.

For fields of orders 7, 9, 11 and 13 the size in this calculation is the second smallest. The exhaustive counts additionally determine which examples arise by such a switch. [The orbit census](README.md#a-second-smallest-set)
