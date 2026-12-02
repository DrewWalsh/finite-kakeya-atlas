# Five internal nuclei force a larger deficit

Let $S$ consist of $q+1$ points of $\mathrm{PG}(2,q)$, with $q$ odd. Write $c$ for the number of internal nuclei, points of $S$ on no line containing three marks. The deficit $d$ is the difference between $q(q-1)/2$ and the number of lines missing $S$.

**If $S$ is not a conic and $c\ge5$, then $3d\ge2(q-5)$. If $c=4$, then $5d\ge2(q-3)$ and no isolated triple can occur.** An isolated triple is a three-point line whose three marks lie on no other line with three or more marks. At every odd prime power $q\ge13$, any counterexample beating the one-point conic move in Li and Pott's question therefore has at most four internal nuclei. At $q>17$, even the first two positive deficits from a moved conic lie below the five-nucleus bound. [Li and Pott's question](https://arxiv.org/pdf/2003.06678#page=8)

The conic containing the internal nuclei is classical. Wettl studied their number in 1987. The use of Segre's tangent identity to put them on a conic is also described by Korchmáros and Szőnyi. The argument below compares that conic with the tangent and secant lines at each *other* point and converts the comparison into a bound for the non-hitting index. [Wettl's publication entry](https://math.bme.hu/~wettl/plcv/pub.shtml) · [Korchmáros and Szőnyi, Section 5](https://cdm.ucalgary.ca/article/download/62767/46838#page=12) · [Ball and Csajbók's related tangent argument for a different set size](https://arxiv.org/abs/1711.10876)

## Looking from one mark

Let $t_x=\sum_{\ell\ni x}(|S\cap\ell|-2)_+$ at a mark $x$. There are $t_x+1$ tangent lines at $x$, and $t_x=0$ precisely at an internal nucleus. Fix a nonzero vector for each point. Write $[x,z,Y]$ for a determinant and $Y^{(q)}$ for coordinatewise Frobenius. Consider
$$
R_x(Y)=\frac{[x,Y,Y^{(q)}]}{\prod_{z\in S\setminus\{x\}}[x,z,Y]}
      =\frac{N_x(Y)}{G_x(Y)}.
$$
The numerator before cancellation is a nonzero scalar times the product of the $q+1$ rational lines through $x$. It vanishes on all those lines, has their total degree, and is nonzero (use a basis containing $x$). In reduced form $N_x$ is a product of $t_x+1$ tangent lines. The denominator has degree $t_x$, with exponent $s-2$ on each $s$-point line through $x$. Both are polynomials in linear forms vanishing at $x$.

If $xy$ contains just $x$ and $y$ from $S$, substitute $Y=y+\epsilon v$ with $v$ off $xy$ and cancel the first-order term. This gives
$$
R_x(y)=-\left(\prod_{z\notin\{x,y\}}[x,z,y]\right)^{-1}=R_y(x).
$$
Here the product runs over marks and $q-1$ is even. At an internal nucleus $p$, $R_p$ is a linear form.

Three nuclei $p_1,p_2,p_3$ form a basis. Use the row forms $R_{p_i}$ to define a bilinear form $B$ by $B(p_i,Y)=R_{p_i}(Y)$. The evaluation identity makes its matrix symmetric. It has zero diagonal and three nonzero off-diagonal entries $a,b,e$, so its determinant is $2abe\ne0$. Every other internal nucleus $p$ has $R_p(Y)=B(p,Y)$ by evaluation at the three basis points. All $c$ nuclei therefore lie on the nonsingular conic $C$ given by $B(Y,Y)=0$.

## The other marks

For a mark $x$ with $t=t_x>0$ put $H_x=N_x-B(x,Y)G_x$. Its degree is $t+1$. At every internal nucleus $p$, the line $xp$ is ordinary, so $G_x(p)\ne0$ and $H_x(p)=0$.

If $x\in C$, all the linear forms in $H_x$ vanish at $x$. This binary form is nonzero since $N_x,G_x$ are relatively prime and $G_x$ is nonconstant. At most $t+1$ distinct lines through $x$ can be zeros of it. The joins to the nuclei are all different. Thus $c\le t+1$.

If $x\notin C$, the conic cannot be a component of $H_x$. To see this, choose a general secant through $x$ over the algebraic closure avoiding the zeros of $G_x$. Scale its two conic points as $y$ and $y+\lambda x$, with $\lambda\ne0$. The values of $N_x/G_x$ are identical there. The values of $B(x,Y)$ differ by $\lambda B(x,x)\ne0$. Bézout's theorem now gives $c\le2(t+1)$. These local inequalities also hold when many of the marked lines coincide in the denominator.

## Five or more nuclei

Each rich line of size $s$ contributes $s(s-2)$ to $\sum_x t_x$ and $\binom{s-1}{2}$ to $d$, so $\sum_x t_x\le3d$. All $q+1-c$ nonnuclei have $t_x\ge\lceil c/2\rceil-1$. Also $c\le(q+3)/2$ for a nonconic: there is at least one mark off $C$, and at most one nucleus on each line from it to $C$. The projection pairs the conic points apart from at most two tangent contacts.

Set $j=\lceil c/2\rceil$. Then $3d\ge(j-1)(q+1-c)$. At $j=3$ this gives $2(q-5)$. For $j\ge4$, $c\ge2j-1$ implies $q\ge4j-5\ge2j+3$, and
$$
(j-1)(q+1-2j)-2(q-5)=(j-3)(q-2j-3)\ge0.
$$

## Four nuclei and an isolated triple

Four nuclei form a projective quadrangle. The conics through them form a pencil with exactly those four base points, as seen by taking two distinct pairs of opposite sides. Assume a triple line $L$ is isolated. For a mark $x$ on $L$, $t_x=1$ and $G_x$ is the equation of $L$ up to a scalar. The on-conic bound gives $x\notin C$. Its quadratic $H_x$ goes through the four nuclei and $x$. Its tangent at $x$ is $L$, because $N_x$ is a product of two lines through $x$ and $B(x,x)\ne0$.

Restrict the pencil to $L$. It has no base point there. No member contains $L$, as the other component would have to contain all four nuclei. The restriction is a degree-two map $L\to\mathbb P^1$. In odd characteristic it is separable and has at most two ramification points (equivalently, the derivative of a ratio of quadratics has numerator of degree at most two, counting infinity). Each of the three marks on $L$ would give a double root in its own pencil member, hence a distinct ramification point. This is impossible.

Give every nonnucleus total weight one, split equally over the rich lines through it. A triple line receives at most $5/2$, since at least one of its three points has a second rich line. A line of size $s\ge4$ receives at most $s\le(5/2)\binom{s-1}{2}$. Summing over all rich lines proves $q-3\le5d/2$.

## A finite check with three distinguished nuclei

Put three nuclei at the coordinate vertices. The other $q-2$ marks have the form $(1,x,y)$ with nonzero $x,y$. The $x$ values, $y$ values, and ratios $y/x$ are each distinct. Scale the two coordinates so that both the $x$ and $y$ lists omit 1. The product of all nonzero field elements is $-1$; dividing the two products shows that the ratios omit exactly $-1$. In this normalization the three tangent lines give $C: WX+WY-XY=0$.

The search fills one row per allowed $x$, using a fresh $y$ and a fresh ratio each time. Adding a point costs exactly the number of repeated directions to earlier marks. A branch above the requested deficit can be discarded. At each completion the program tests the local inequalities, the conic equation at every nucleus, and the global bound. A separate program recomputes point-line incidences for one example per count pair. The counts are normalized assignments with distinguished nuclei and can include projectively equivalent drawings.

[Search](NucleusPencils.cs) · [Independent checks and field preparation](nucleus_pencils.py) · [Census](results/nucleus-census.json)

The complete normalized runs gave 2, 8, 64, 928, 17,536 and 15,628,288 sets at orders 5, 7, 9, 11, 13 and 17. At seventeen, exactly four nuclei require deficit at least twelve. A second search chooses the most constrained row and sums the least possible future costs by row, ordinate and slope. Its counts agree for every order through thirteen and every case through deficit fifteen at seventeen.

Generate the input with **python nucleus_pencils.py prepare 17 input.json**. In PowerShell 7, run **Add-Type -Path NucleusPencils.cs -CompilerOptions '/optimize+'** and **[NucleusPencils]::Run('input.json','output.json')**. To use the independent traversal up to deficit 15, pass **15,$true** as the last two arguments. Check the individual representatives with **python nucleus_pencils.py verify results/nucleus-census.json**.

At order 19 the bounded search through deficit 15 returns sixteen normalized sets. Their (nuclei, deficit, multiplicity) triples are (20, 0, 1), (3, 8, 3), (3, 14, 6) and (4, 15, 6). Thus the four undecided high counts 158–161 at this order would each require at most two internal nuclei. At order 17, the two undecided counts 125 and 126 also require at most two. A separate [five-direction argument](five-direction-cliques.md) excludes 59 outright.
