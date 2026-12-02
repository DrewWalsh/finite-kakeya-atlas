# Two complete projective non-hitting spectra

In the ordinary projective plane over a finite field, mark $q+1$ points and count the lines which contain none of them. These are all possible counts for two more orders. Ranges include both endpoints.

| Order | Attainable numbers of missed lines | Distinct values |
| --- | --- | --- |
| 11 | 0, 10, 18–19, 24–51, 55 | 33 |
| 13 | 0, 12, 22–23, 30–33, 36–73, 78 | 47 |

Huczynska, Klawuhn and Paterson give the complete spectra up to order nine in Table 4 and ask about gaps in larger planes. The high-end exclusion here uses the [odd-order first deficit](odd-non-hitting.md). The remaining negative checks and every positive example can be verified without searching the plane. [Table 4 and the lower spectrum](https://arxiv.org/html/2510.04675v2#S4.SS2) · [Coordinate data](results/projective-spectra.json) · [Verifier](projective_spectra.py)

## Three small counting tests

Let $k$ be the largest number of marks on a line. Call one such line the line at infinity. There are $r=q+1-k$ finite marks and exactly $r$ unmarked points at infinity. Only the $q$ affine lines through each of those unmarked directions can miss the set. The $r$ finite points would meet $r$ lines per direction if they all projected distinctly. Each repeated projection increases the number missed by one and consumes at least one pair of finite points. A pair has just one direction. Thus $r(q-r)\le u_0\le r(q-r)+\binom r2$.

If $u_j$ lines contain $j$ marks, double counting gives $u_0+q=\sum_{j\ge2}(j-1)u_j$ and $q(q+1)=\sum j(j-1)u_j$. Hence $k(u_0+q)\ge q(q+1)$. Also $d=q(q-1)/2-u_0=\sum_{j\ge3}\binom{j-1}{2}u_j$, so the long line alone costs at least $\binom{k-1}{2}$.

For a sharper bound, split every line's contribution to $d$ equally among its marks. Through a fixed mark the other $q$ points form groups of sizes $j\le k-1$. Each group contributes $\binom j2/(j+1)$ to that mark's share. The verifier maximises this sum over the integer partitions of $q$, then multiplies by $q+1$. For example, at order 13 the first inequalities allow 34 or 35 missed lines only at $k=4$. A point then receives at most 3, attained by groups of sizes 3, 3, 3, 3 and 1. The full deficit is at most 42, which leaves at least 36 missed lines. This closes both gaps.

## Positive examples

The coordinate file gives one set of $q+1$ homogeneous triples for every attained count. The verifier enumerates all projective lines, counts the missed ones, and tests each remaining proposed value and maximum line size against the inequalities. One less frequent example, at order 13, arose by adjoining five points to a nine-point arc from [Gábor Kéri’s catalogue](https://old.sztaki.hu/~keri/n-arcs/index.htm). Direct incidence counting finds 71 missed lines.

The same file contains verified witnesses at 17 and 19. The remaining undecided counts are listed by order in the file and printed by the verifier. The order-16 entry is complete as well, using the [binary stability proof](projective-sixteen.md). Run **python projective_spectra.py** from this directory.

The [five-direction clique check](five-direction-cliques.md) leaves only 125 and 126 undecided at seventeen and 158–161 at nineteen. All other candidates at the two orders have a witness or an exclusion.
