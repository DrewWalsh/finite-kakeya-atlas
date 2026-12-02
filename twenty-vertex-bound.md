# Ten lines hiding among twenty

**Theorem.** Let a collection of blocks on twenty vertices be linear, meaning any pair of vertices belongs to at most one block. Give a block of size \(r\ge3\) cost \(\binom{r-1}{2}\), and add the costs. If the total is at most 20, ten vertices can be chosen with at most two in every block. At cost 21 the conclusion can fail. Four disjoint blocks of sizes 4, 5, 5 and 5 together with an isolated vertex allow only nine.

Choose twenty affine lines of distinct directions in the plane of order nineteen. Regard the lines as vertices and each intersection of three or more lines as a block. By counting pairs of lines at each intersection the union has size \(190+\sum_B\binom{|B|-1}{2}\). At size 210, the theorem guarantees an arc of ten lines, every two crossing at a different point. It allows a single search with ten marked lines to decide the last outstanding size in the [order-nineteen atlas](larger-planes.md).

## A random order that keeps an arc

It suffices to treat total cost 20. At cost \(d<20\), the blocks occupy at most \(3d\le57\) of the \(\binom{20}{2}=190\) vertex pairs. The graph of unused pairs has more than 100 edges and hence a triangle by Mantel's theorem. Add that triangle as a block of cost one and repeat. Every arc of the enlarged family is an arc of the original one.

Assign every vertex an independent uniform rank in \([0,1]\). Retain a vertex when every one of its blocks contains at most one earlier vertex. At most the first two vertices of any block can be retained. Write \(z_r\) for the number of blocks of size \(r\) incident at a particular vertex. At cost 20, \(3\le r\le7\). Conditional on rank \(x\), all the sets of other vertices in these blocks are disjoint. Its retention probability is therefore
\[
\mu(z)=\int_0^1\prod_{r=3}^7[(1-x)^{r-2}(1+(r-2)x)]^{z_r}\,dx.
\]
Charge the vertex \(\lambda(z)=\sum_r z_r\binom{r-1}{2}/r\). The total charge is 20. Its other neighbors number at most 19 and its incident blocks cost at most 20. These two bounds leave 121 possible integer profiles. Exact rational arithmetic on these profiles gives
\[
D(z)=\mu(z)-\frac23+\frac{2\lambda(z)}9\ge0.
\]
The expected size of the retained set is \(80/9+\sum D(z)\). If this exceeds nine, some order retains at least ten. Otherwise the total defect is at most \(1/9\). Only 18 profiles can individually meet that bound.

## The few arrangements left by the expectation

Enumerate multiplicities of those 18 profiles at twenty vertices. If there are \(m_r\) blocks of size \(r\), then \(\sum_v z_r(v)=r m_r\). Two blocks meet at most once, so
\[
\sum_v\binom{z_r(v)}2\le\binom{m_r}2,\qquad
\sum_v z_r(v)z_s(v)\le m_rm_s\quad(r\ne s).
\]
Together with the charge and defect bounds, this leaves sixteen histograms. Seven have expectation exactly nine and include two intersecting blocks \(B,C\). Let \(B\cap C=\{p\}\) and \(q\in B\setminus\{p\}\). Begin an ordering with one further member of \(B\) and two further members of \(C\), then place \(p,q\) in either order. The two earlier members of \(C\) disqualify \(p\) either way. The vertex \(q\) is retained precisely when it goes before \(p\). Indeed no block through \(q\) can contain two of the first three vertices, by linearity. For every vertex outside the exchanged pair, the set of its predecessors is identical in both orders. The retained size varies, so its integer maximum exceeds its mean of nine.

For each of the other nine histograms label the blocks. A vertex belonging to two or more blocks specifies a subset of those labels. Assign these subsets in increasing order within each class of equal profiles, rejecting reused block pairs or overfilled blocks. Once the shared vertices are assigned, every unused place in a block belongs to a private vertex. There are 47,517 assignments across all nine histograms. For each, try subsets of the shared vertices meeting each block at most twice. Include the isolated vertices, then independently fill the remaining capacity of each block with private vertices. Every assignment allows ten. The [standalone checker](twenty_arc_bound.py) performs the profile integration, histogram enumeration and assignment check using only the Python standard library.

## The last size at order nineteen

The ten marked directions have 44 orbits under projective changes of the direction line. After affine normalization the [search](ArcSpectrum.cs) puts those ten lines into general position and then adds the other ten. It visits 83,786,939,391 partial placements with an excess budget of 20. All 44 rows have zero completions at excess 20. The positive totals at excesses 16 through 19 are 306,500, 794,625, 300,044 and 36,698. These count marked, normalized placements. The rows through excess 16 also agree with the earlier separate run.

It follows that twenty lines of distinct directions cannot cover 210 points, although both 209 and 211 occur. The order-nineteen spectrum has exactly **97 sizes**. [All positive witnesses](results/existence-19.json) · [All exclusion counts](results/exclusions-19.json) · [The published odd-order gap question](https://backoffice.biblio.ugent.be/download/4407005/4407006#page=11)

## Reproduction

Run **python twenty_arc_bound.py** to verify the field-independent theorem, and **python verify_larger.py** to check the spectrum against the per-direction search counts. The twenty-vertex proof also applies to incidence structures that cannot be realized as lines in any plane.

To regenerate all 44 native rows, use the PowerShell recipe in [larger-planes.md](larger-planes.md#reproducing-a-certificate) with limit 20 in both commands. The command comparing a completed run is `python verify_larger.py --compare 19 arc 10 20 .work/gap.json`.
