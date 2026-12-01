# The orbit of a moved tangent

Let \(q\ge7\) be odd and \(M=(q^2+2q-1)/2\). Start with the vertical line \(x=0\) and the \(q\) lines \(y=mx+m^2\). Replace the slope-one line by \(y=x+1+c\), where \(c\ne0\).

**Every offset gives a different affine class of point sets. Every one of these point sets has a unique line presentation and trivial affine stabilizer.** Put \(\epsilon=\chi(-1)\), where \(\chi\) is the quadratic character, and \(g=(q-2+\epsilon)/4\). Within this construction the three possible sizes have the following exact counts.

| Size | Affine classes | Distinct point sets |
| --- | ---: | ---: |
| \(M+(q-5)/2\) | \(g\) | \(g\,|\mathrm{AGL}(2,q)|\) |
| \(M+(q-3)/2\) | \((q-\epsilon)/2\) | \((q-\epsilon)|\mathrm{AGL}(2,q)|/2\) |
| \(M+(q-1)/2\) | \(g\) | \(g\,|\mathrm{AGL}(2,q)|\) |

Here \(|\mathrm{AGL}(2,q)|=q^2(q^2-1)(q^2-q)\). Other constructions can also give these sizes. At order eleven there is an additional class even in the first row. The [finite atlases](larger-planes.md) determine when the first row exhausts a small-field census.

## Recovering the conic from the points

In the dual projective plane an affine line \(ax+by+d=0\) becomes \((a,b,d)\), and the line at infinity gives \(O=(0,0,1)\). The original \(q\) finite-slope lines together with \(O\) form the nonsingular conic \(C\) given by \(a^2+bd=0\). The additional vertical line is \(R=(1,0,0)\), on the tangent to \(C\) at \(O\). In the new arrangement one conic point \(A=(-1,1,-1)\) is absent and its replacement lies on the secant \(OA\). Thus the dual of the presentation, with \(O\) added, consists of \(q\) points of \(C\) and two off-conic points.

First recover the lines from their union. Suppose an unchosen line is wholly covered. Its \(q\) intersections with the chosen lines of other directions must be distinct. If its dual point \(Q\) is off \(C\), there are at least \((q-1)/2\) secants of \(C\) through \(Q\). Indeed, at most two tangents to a nonsingular odd-order conic pass through an off-conic point, and the nontangent hits occur in pairs. Discard the missing conic point and, if applicable, the chosen parallel line. At most two secants through \(Q\) are lost. Since \(q\ge7\), a secant through two remaining conic points survives. Its two affine lines meet the candidate at the same point. The secant cannot involve \(O\), as the chosen parallel was discarded.

The only absent conic candidate is the old slope-one line. Its point \((-2,-1)\) is the contact with the parabola in the primal plane. Substitution in \(y=mx+m^2\) gives \((m-1)^2=0\). It lies off the vertical line and the replacement parallel. Hence the old line also has an uncovered point. This recovers exactly one complete line in every direction from the point set.

Two conics containing \(q\) members of this recovered \((q+2)\)-set would have at least \(q-2\ge5\) points in common. Five points of a nonsingular conic determine it. Thus \(C\) is recoverable as well. An affine equivalence fixes \(O\), carries \(C\) to itself and fixes its unique missing point \(A\). Of the two off-conic points, only \(R\) is on the tangent to \(C\) at \(O\). The equivalence therefore fixes the vertical line \(x=0\) and has the affine form

\[
x'=u x,\qquad y'=v x+w y+s,\qquad uw\ne0.
\]

Preservation of the entire conic of lines gives \(wm^2+s=((v+wm)/u)^2\) for every \(m\). Comparing coefficients gives \(v=s=0,\ w=u^2\). Preserving the missing slope one now gives \(u=1\). The equivalence is the identity, and its two offsets are equal.

## Counting offsets

Write \(a=-c\). The [one-line size formula](starred.md#one-line-of-a-parabola) yields the first row when \(a\) is a square and \(1-a\) is a nonsquare. There are \(g\) such \(a\). The last row has \(a\) a nonsquare and \(1-a\) a nonzero square. The involution \(a\mapsto1-a\) pairs the two cases. The other \(q-1-2g=(q-\epsilon)/2\) offsets belong to the middle row, including \(a=1\).

The description also identifies the entire first row among arrangements differing by a single line from a conic family with \(O\) on the conic. For a presentation whose dual \((q+2)\)-set meets such a conic in \(q\) points including \(O\), one ray from \(O\) is tangent to the conic and one contains its missing point. The two off-conic points must fill those two rays. Choose coordinates so that the tangent-ray point is \(R\). A missing nonzero slope can then be taken to one by scaling. If the missing slope is zero, its old contact already lies on \(x=0\), so deletion loses zero points. The smallest possible increase is \((q-3)/2\). This case contributes nothing to the first row.

## If field automorphisms are allowed

Write \(q=p^h\). The model is defined over the prime field, so the Frobenius map sends offset \(c\) to \(c^p\). By affine rigidity these are all the additional identifications. Burnside's lemma gives the exact number of semilinear classes in the first row:

\[
\frac1h\sum_{\substack{d\mid h\\h/d\ {\rm odd}}}
 \varphi(h/d)\,\frac{p^d-2+\chi_{p^d}(-1)}4 .
\]

For an even relative extension degree every nonzero element of the fixed subfield is a square in the whole field, so no qualifying offset is fixed. For an odd relative degree the quadratic character restricts to the one on the subfield, recovering the displayed count. For example the six affine classes at order 27 form two semilinear classes. The twelve at order 49 form six.

Run `python conic_classes.py` to compare the size and Frobenius formulas with directly drawn arrangements in ten fields.
