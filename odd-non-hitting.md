# The first deficit in odd order

For \(q=11,13,17,19\), the three largest numbers of lines missed by \(q+1\) arbitrary points of \(\mathrm{PG}(2,q)\) are \(M,M-(q-3)/2,M-(q-1)/2\), where \(M=q(q-1)/2\). In numerical order they are **55, 51, 50** at 11; **78, 73, 72** at 13; **136, 129, 128** at 17; and **171, 163, 162** at 19. Li and Pott gave the constructions and asked whether they always provide the second and third values. Their bounds do not settle these four orders. This calculation gives the exact values; it makes no uniqueness assertion for their realizations. [Li and Pott, Theorem 2.9 and Remark 2.11](https://arxiv.org/pdf/2003.06678#page=8) · [Later problem on the top of the spectrum](https://arxiv.org/html/2510.04675v2#S5)

## Deleting points to reach an arc

For a set \(S\) of \(q+1\) points define \(d=M-u_0(S)\). A line with \(s\ge3\) points contributes \(\binom{s-1}{2}\) to \(d\). Call such a line rich. Removing \(s-2\) points per rich line, reusing already chosen points, leaves a set with no collinear triple, an arc. Hence there is an arc of at least \(q+1-d\) points in \(S\). Equality requires that all rich lines be triples disjoint on \(S\): a line of size four or more gives a saving, and so do two triples meeting at a selected point.

It suffices to rule out \(1\le d\le(q-5)/2\). The deletion argument guarantees an arc of size at least nine at 11 and ten at 13. At 19 it guarantees fourteen: requiring seven deletions with cost at most seven would require seven disjoint triples on twenty points. At 17 it guarantees thirteen unless the eighteen points split into six disjoint triples as their only rich lines.

## Extending a marked arc

Take a largest arc \(A\subseteq S\) and extend it to any complete arc \(C\) of the plane. Then \(S\cap C=A\). Every further point of \(S\) lies on at least one bisecant of \(A\). The cost of adding a point \(P\) to a marked set \(B\) is \(|B|\) minus the number of distinct lines from \(P\) to \(B\). This cost can only rise as \(B\) grows.

If \(C\) is a conic and \(m=q+1-|A|\) points were deleted from it, an external point costs at least \((q-1)/2-m\). This follows from the two possible numbers of secants through an off-conic point. For every \(m\ge1\) allowed by the size threshold, \(m((q-1)/2-m)\) already exceeds the search budget. For other complete arcs we use Gábor Kéri’s public representatives. The program checks the coordinates, completeness, number of rows and field representation, enumerates every subset of sufficient size, and searches all positive-cost extensions within budget. The run records SHA-256 checksums and compares every surviving completion with a direct count of missed lines. [Kéri’s classification and coordinate tables](https://old.sztaki.hu/~keri/n-arcs/index.htm) · [Coolsaet and Sticker’s independent classifications](https://backoffice.biblio.ugent.be/download/1247338/1247417#page=1) · [Program](odd_non_hitting.py) · [Results and moved-conic witnesses](results/non-hitting-odd-hosts.json)

At order 11 the nonconic hosts have sizes 9 and 10 (3 and 1 classes), and at 13 sizes 10 and 12 (21 and 1). At 17 they have sizes 13 and 14 (8 and 1). At 19 there are 70 complete 14-arcs and no larger nonconic arc. All these searches are empty at the stated budgets.

## The isolated triples

An isolated triple consists of the three points on a rich line when none of them lies on any other rich line. Normalize two such lines to the coordinate axes through \((0,0,1)\). Their points have coordinates \((0,1,a)\) and \((1,0,b)\). The stabilizer of the axes acts by independent affine transformations \(a\mapsto ma+n\) and \(b\mapsto rb+s\), and one can interchange the axes. This yields six initial unordered pairs at order 17. Further isolated triples are tried in increasing order of their line. Every line through two selected points is forbidden to later points. A new isolated rich line must also avoid the earlier selected points. Once enough groups are selected, the remaining points are tested with the same incremental cost, excluding any extra rich line through an anchor. Every permitted drawing can be placed in this search.

At order 17 there are 82,200 surviving placements after three marked triples. No fourth triple leaves enough available points to reach eighteen. As a positive control, at order 11 the same test, allowing deficit four, detects the known twelve-point 2-semiarc. Its stored coordinates independently give four. Bartoli, Faina, Kiss, Marcugini and Pambianco previously identified this order-11 example. [Their 2-semiarc classification](https://real.mtak.hu/189434/1/1407.5801.pdf#page=13) · [Normalized seeds](isolated_triples.py) · [Native search](IsolatedTriples.cs) · [17 certificate](results/isolated-17.json) · [Order 11 control](results/isolated-11.json)

## Larger orders

The host check also excludes every smaller positive deficit when a largest arc in \(S\) has size at least 17, 18, 19 or 21 at orders 23, 25, 27 or 29, respectively. The small-arc cases have a narrow description at the first three of those orders.

Let \(\tau\) be the least number of deletions which leave an arc. If \(d-\tau\le1\), a rich line of size five is impossible; a four-line already consumes the entire saving, so all other rich lines are disjoint triples and avoid the four selected points. If instead all rich lines are triples, a point common to three of them or two independent pairs of overlapping triples saves two deletions. The graph on triples with edges for a shared selected point therefore has matching number at most one. Its non-isolated part is a star with at most three leaves, or a triangle. Distinct pairs in these patterns have distinct intersection points.

At 23, a largest arc of at most sixteen requires \(\tau\ge8\) and \(d\le9\). There must be at least five isolated triples: in the tight disjoint case there are eight; with a four-line there are six; with nine triples there must be at least three intersections to fit 24 points, leaving five or six isolated triples. At 25 and 27, the same counting with 26 or 28 points forces a four-line and respectively seven or eight disjoint triples. These conditions make the remaining finite checks independent of the much larger complete-arc catalogues at the next smaller size.

For the host check run **python odd_non_hitting.py .work/keri --fetch**. For the order-17 isolated check run **python isolated_triples.py 17 .work/isolated-17.json**, load **IsolatedTriples.cs** with PowerShell 7’s **Add-Type -Path IsolatedTriples.cs -CompilerOptions '/optimize+'**, and call **[IsolatedTriples]::Run('.work/isolated-17.json','.work/checked-17.json',5)**.

The [complete spectra at orders 11 and 13](projective-spectra.md) supply coordinates for all 33 and 47 attainable counts.

For arbitrary odd order, the [internal-nucleus bound](internal-nuclei.md) restricts any improvement over the first moved-conic example to at most four internal nuclei when the order is at least thirteen.
