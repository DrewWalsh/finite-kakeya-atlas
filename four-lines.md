# Four lines away

Let four directions be missing from a pencil through $O$, and supply each by a noncentral parallel. Begin with $q^2-4q+16$ and subtract the total $D$ of repeated landings on the four missing rays. Then $D\le5$. Equality occurs precisely in characteristic three and has a single form up to affine equivalence of the marked pencil.

If there are at least five repetitions, three shifted lines must meet at one point $P$ of some missing ray. Otherwise each of the four rays contributes at most one repetition. That triple point accounts for two. The only remaining possible repetitions come from the intersections of the fourth shifted line with these three lines, one per intersection. This proves the bound of five.

Choose coordinates with $O=(0,0)$, $P=(0,1)$ and the fourth shifted line $x=1$. This is possible because it is parallel to $OP$. The three shifted lines through $P$ have equations $y=mx+1$ with slopes in a three-element set $A$. Their intersections with $x=1$ all fall on missing rays exactly when $A+1=A$. Translation by one has cycles of length equal to the characteristic. Consequently this happens exactly in characteristic three, with $A$ a coset of the prime field. A shear makes that coset the prime field itself. Conversely the displayed construction gives all five repetitions over every field of characteristic three.

## Two global consequences

For every prime power $q\ge23$, the union size $q^2-4q+10$ is impossible. The adjacent size $q^2-4q+11$ exists exactly in characteristic three.

To see why other configurations cannot produce either size, let the largest number of chosen lines through any point be $q+1-k$, and write $x_0$ for the number of uncovered points. De Boeck and Van de Voorde's incidence bounds give

$$
x_0\ge k(q-k),\qquad x_0\ge\frac{qk}{q+1-k},\qquad
x_0\le kq-\binom{k+1}{2}.
$$

For the two proposed sizes, $x_0$ is $4q-10$ or $4q-11$. If $5\le k\le q-5$, the first bound gives $x_0\ge5(q-5)>4q-10$. If $k\ge q-4$, the second gives $x_0\ge q(q-4)/5>4q-10$ for $q\ge23$. If $k\le3$, the upper bound gives $x_0\le3q-6<4q-11$. Thus $k=4$. The proposed sizes require $D=6$ or $D=5$, respectively, and the four-line argument decides both. [De Boeck and Van de Voorde, proof of Theorem 2.3](https://backoffice.biblio.ugent.be/download/8718857/8718859#page=3)

At order nine the characteristic-three pattern is the 56-point example in the [eleven constructions](starred.md). The local four-line bound holds in every order where the construction is defined. The lower cutoff in the global claim prevents a different largest knot from realizing the same size.
