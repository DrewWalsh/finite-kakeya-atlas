# The planes of orders sixteen, seventeen and nineteen

Choose one affine line of every direction. At order nineteen the smallest unions have **199** and **206** points, with six excluded sizes between. At order seventeen they have **161** and **167** points. There are exactly four affine equivalence classes at each of the second sizes, 167 and 206. At order sixteen **149** and **152** are both impossible. The full spectrum has 65 sizes. These are finite exhaustions with explicit positive examples.

| Order | Witnessed sizes | Undecided |
| --- | --- | --- |
| 16 | 136, 144, 148, 150–151, 153–201, 204–208, 214, 216–217, 228, 241, 256 | None |
| 17 | 161, 167–169, 171–229, 233–237, 245–247, 259, 273, 289 | None |
| 19 | 199, 206–209, 211–291, 297–301, 311–313, 327, 343, 361 | None |

At sixteen the nine-line search and the maximum-eight search rule out 152. The latter covered all eleven direction classes and visited 469,142,003 nodes. Order seventeen is complete with 74 attainable sizes. For \(170\) points a largest arc would have size at least eight. The ordinary ten-line search and maximum-arc searches at nine and eight all return zero. Order nineteen is complete with 97 attainable sizes. Its final missing count, 210, follows from a [sharp ten-line theorem on twenty vertices](twenty-vertex-bound.md). Every integer outside the witnessed column is excluded. The larger orders record existence. Exact frequencies for all line choices are available through order thirteen. The [2021 comparison table](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v28i2p46/pdf/#page=22) lists constructions at these larger orders. The [2014 classification paper](https://backoffice.biblio.ugent.be/download/4407005/4407006#page=11) explicitly raises the problem of a gap above the odd-order minimum.

## The small end

Write \(n=q+1\) and \(\delta=|K|-q(q+1)/2\). When a new line is inserted after \(t\) others, compare its \(t\) intersections with the number of distinct places they occupy. Their difference is its cost. The total cost in any insertion order is \(\delta\).

A set of chosen lines with no triple intersection is a dual arc. Suppose a largest such set has \(k\) members, and insert them first. Each further line has cost at least one. A line inserted at cost one must pass through precisely one double intersection of the original arc. The original pairs for two cost-one insertions cannot share a line. Indeed their mutual junction is off the retained arc lines, since the later insertion already pays for its own double junction. Deleting a shared member and adding both would give an arc of size \(k+1\). Thus at most \(\lfloor k/2\rfloor\) insertions cost one and

\[
\delta\ge 2(n-k)-\lfloor k/2\rfloor.
\]

This is the matching argument of Blokhuis, De Boeck, Mazzocca and Storme. Any parity of the field is allowed in this step. [Their Lemma 3.2](https://backoffice.biblio.ugent.be/download/4407005/4407006#page=5)

For each eligible arc size, the program first fixes its directions. Projective transformations of the direction line come from invertible linear maps of the plane. Their action is sharply transitive on ordered triples, so every class has a representative containing the vertical, horizontal and slope-one directions. The [direction-set enumerator](direction_sets.py) takes all such subsets and all choices of three distinguished members. Translation puts the vertical and horizontal lines on the axes. Since the third marked line misses their junction, common scaling makes its intercept one.

[The search](ArcSpectrum.cs) fills the remaining marked directions with zero-cost lines first and then fills every unmarked direction. For each possible line it maintains the cost of choosing it next. Inserting a line raises this cost by one at each incidence with a previously occupied point. These costs never decrease. The sum of the minimum future costs is therefore a lower bound, even when the individual minima cannot all be attained. Additional maximum-arc searches discard any outside line that would extend the marked arc, enforce the matching limit, and discard a pair allowing the one-for-two exchange above. Their surviving counts can include additional candidates, which is harmless when certifying a zero. The ordinary marked-arc counts are exact for the normalized directions and intercepts.

For the order-nineteen gap, a budget of 15 forces a marked arc of at least ten lines. There are 44 direction classes for ten lines. The search visits 2,798,173,151 nodes and finds only \(\delta=9\). The next size has \(\delta=16\), and a parabola with one moved line supplies it. At seventeen, the ordinary ten-line runs and the maximum-nine runs also account for every possibility at \(\delta=14\). The four one-line switches have offsets 2, 4, 9 and 13. Their disjoint orbits account for all 63,468 normalized completions counted with the designated ten-line subsets. Each of the four point sets contains exactly one full line of every direction. There are 90,556,416 distinct 167-point sets before quotienting by affine equivalence. At order nineteen the extended ten-line run accounts for every one of the 306,500 normalized marked completions at size 206. Offsets 2, 12, 13 and 14 account for them all. Their orbits have a combined 177,785,280 distinct point sets. [Orbit checker](large_orbits.py) · [Coordinates](results/larger-orbits.json)

## The large end

Let \(M\) be the greatest concurrency, \(k=q+1-M\), and \(x_0=q^2-|K|\). The [three incidence inequalities](near-pencil.md#when-a-different-pencil-cannot-give-the-same-size) eliminate most proposed upper-end totals. With at most two moved lines there are no repeated landings. With three, normalize the new lines to \(x=a,\ y=b,\ y=x+c\). The three collision conditions are \(a=b,\ b=c,\ a=-c\). Thus in even characteristic exactly two collisions are impossible, and in odd characteristic three are impossible. For four moved lines use the [four-line theorem](four-lines.md).

After these bounds only the following upper-end decisions need a finite search.

| Order | Candidate sizes | Possible largest concurrency still requiring inspection |
| --- | --- | --- |
| 16 | 202, 203 | 4, 5 |
| 17 | 230–232 | 5 |
| 19 | 292–296 | 5 |

Fix the \(M\) concurrent lines through the origin and normalize the first noncentral intercept to one. The search tracks landings on the unoccupied rays and rejects any line that would create a concurrency bigger than \(M\). The [native counter](PencilScan.cs) tracks individual landing costs. An [independent Python counter](verify_pencils.py) unions integer bitmaps of the entire plane. Both yield the same per-direction counts for these decisions.

## Reproducing a certificate

Run `python verify_larger.py` to check every published witness, every direction-class list and every exclusion or undecided entry. Run `python large_orbits.py 17 19` to check the four affine classes at each order. The corresponding `results/exclusions-*.json` files contain the search limits and all per-direction counts. These are not counts of every unmarked line presentation in a field.

For the original order-nineteen lower-gap run, the following PowerShell commands regenerate the native counts. An ordinary marked-arc run at a smaller limit can be compared to the prefix of a longer certificate. The final comparison expects every direction class for that run.

```powershell
New-Item -ItemType Directory -Force .work | Out-Null
python direction_sets.py 19 10 .work/directions.json
Add-Type -Path ./ArcSpectrum.cs -CompilerOptions '/optimize+'
$plane = Get-Content .work/directions.json -Raw
[ArcSpectrum]::Count($plane,15,0,44,0,2,$false) | Set-Content .work/gap.json
python verify_larger.py --compare 19 arc 10 15 .work/gap.json
```

The seventh argument flags a maximum-arc exclusion. A zero node limit requests completion. Direction subsets can be processed in disjoint ranges and all resulting files passed to the comparison. For an upper-end check, generate the input with `python direction_sets.py 19 5 .work/pencil.json`, call `[PencilScan]::Count($json,9,2)` after loading `PencilScan.cs`, and use `--compare 19 pencil 5 9`. The independent command is `python verify_pencils.py .work/pencil.json 9`.
