# Four exclusions from five directions

At order 17, eighteen arbitrary projective points cannot miss 59 lines. At order 19, twenty points cannot miss 67, 68 or 69 lines. Together with the [full positive coordinate table](results/projective-spectra.json), the [elementary bounds](projective-spectra.md) and the [first high-end gap](odd-non-hitting.md), this leaves **only 125–127 at order 17 and 158–161 at order 19** undecided. Each of the seven remaining counts would have at most two [internal nuclei](internal-nuclei.md).

The arithmetic tests leave exactly five as the maximum number of marks on a line for all four exclusions. Use such a line for infinity. Its five marked directions form a set $D$. The remaining $r=q-4$ marks form a finite set $P$. Subtracting $4r$ from the missed-line count leaves an integer $B$. It equals the total of $j-1$ over occupied lines with $j$ finite marks and direction outside $D$. This is the projection identity from the earlier chapter, since an unmarked direction has $q-r$ empty lines before repeated projections are counted.

Deleting all but one point from each of these repeated projections costs at most $B$ finite points, with already deleted points reusable. What survives is a clique of at least $r-B$ finite points whose joins all have directions in $D$. A direction in $D$ permits at most four finite points per line, since the fifth place belongs to the mark at infinity.

Choose two points of a largest such clique within $P$. Put them at $(0,0),(1,0)$. The horizontal direction is now in $D$. In the reciprocal slope coordinate $m=dx/dy$ the four other directions are finite. Linear changes fixing the two points act as the full affine group on $m$. Normalize two of the four slopes to 0 and 1, try the remaining pair, and keep the lexicographically least four-set under this affine group. This gives 11 direction sets at order 17 and 14 at 19.

A proposed next clique point must see both anchors and every other clique point in an allowed direction. The search extends in increasing point order, rejecting a fifth finite mark from an allowed line. For a clique $A$ of sufficient size, any point of $P\setminus A$ must see $A$ in at least one forbidden direction, by maximality inside $P$. Its initial cost is the number of distinct forbidden directions of joins to $A$. This is a lower bound for its eventual addition cost. If even the cheapest remaining points exceed $B$, the clique cannot complete.

| Order | Proposed count | $B$ | Minimum clique | Normalized cliques reaching that size or larger | Cliques surviving the cost bound |
| --- | ---: | ---: | ---: | ---: | ---: |
| 17 | 59 | 7 | 6 | 0 | 0 |
| 19 | 67 | 7 | 8 | 0 | 0 |
| 19 | 68 | 8 | 7 | 6 | 0 |
| 19 | 69 | 9 | 6 | 36 | 0 |

As positive controls, the same program at order eleven gives 2,344 completions for count 30 and 24,352 for count 31. Those are search multiplicities with chosen anchors, and the saved examples are checked directly by counting every line. The exclusions can be reproduced in a few seconds. [Search](projective_five.py) · [Pencil-by-pencil counts and control coordinates](results/five-direction-cliques.json)
