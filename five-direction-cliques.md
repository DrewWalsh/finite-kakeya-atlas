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

## What remains for 127 at order seventeen

Any eighteen-point set missing 127 lines must contain a **complete twelve-arc**. Thus this case reduces to 553 published equivalence classes. For each, six additional points must cost a total of nine, and at least three must individually lie on just one bisecant of the arc. The order-17 classification counts all 553 classes. The coordinate download linked by Kéri supplies representatives for the larger sizes. The 553 extensions remain to be tested. [Sticker’s classification, section 5.1](https://cage.ugent.be/geometry/Theses/57/PhDHeideSticker.pdf#page=112) · [Earlier host-search method](odd-non-hitting.md)

Here is the reduction. The deficit is nine. By the [nucleus census](internal-nuclei.md), at least sixteen of the eighteen points belong to a rich line. A five-point line costs six and leaves room for at most nine more points on other rich lines. Six-point lines cost at least ten. There are at most two four-point lines, since three would exhaust the budget with at most twelve points covered.

If every rich line is a triple, apply Chvátal and McDiarmid’s transversal bound to the nine triples on eighteen vertices. At most $\lfloor(18+9)/4\rfloor=6$ deletions meet them all, leaving a twelve-arc. If there is one four-point line and a triple meets it at a marked point, delete that point. The remaining triples, including the reduced four-point line, number at most six on seventeen vertices. At most five more deletions suffice. [Small transversals in hypergraphs](https://doi.org/10.1007/BF01191201)

If the four-point line is isolated, remove two of its marks. The six triples on the other fourteen points can be met by four deletions. A point on three triples already saves two deletions. Otherwise at least four points belong to two triples, by counting eighteen incidences. In the graph of intersecting triples these give four distinct edges and maximum degree three. Two edges are disjoint, since a simple graph with matching number one is a star or a triangle. Deleting the two shared points saves two deletions.

Two four-point lines leave three triples. If two rich lines meet at a mark, reuse it among the usual seven deletions to save one. Otherwise all five rich lines are isolated. Normalize the two four-point lines to coordinate axes and classify each four-subset under affine maps. There are eleven classes and 66 unordered seed pairs. The search reaches 15,495 placements with one further triple. None admits another triple while reserving enough points for the full set. Thus in every surviving case the set contains at least a twelve-arc. [Search totals](results/deficit-nine-17.json) · [Normalized seeds](isolated_triples.py) · [Native verifier](IsolatedTriples.cs)

Extend a largest arc in the set to a complete host. A conic with two through six missing points already costs at least $m(8-m)\ge12$. One missing point costs seven or eight. For the eight thirteen-point hosts and the single fourteen-point host the extension search checks 218 subsets of size at least twelve and yields no completions up to cost nine. Only the complete twelve-point hosts remain. Each potential added point must be on a bisecant by completeness. If fewer than three of the six points had individual cost one, even their initial costs would total at least ten.

To reproduce the two-line exclusion, run **python isolated_triples.py 17 .work/two-fours-17.json --first-size 4 --second-size 4**, load **IsolatedTriples.cs** with **Add-Type**, and run **[IsolatedTriples]::Run('.work/two-fours-17.json','.work/two-fours-17-checked.json',5,9)**. The larger-host checks use **check_host(plane, host, 12, 9)** in **odd_non_hitting.py**.
