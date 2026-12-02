# How sparse can the 132-point polynomial be?

A type-four KM-arc at order 128 would have an associated polynomial in every standard marking of a long line. In every marking its reduced polynomial must have **ordinary degree at least 82** and **at least eleven nonzero coefficients among the powers \(x^2,\ldots,x^{126}\)**. This excludes every polynomial of ordinary degree at most 80 at once, including dense ones. The 132-point existence question remains open. [The original problem](https://www.math.colostate.edu/~betten/COCOA15/TALKS/Peter_Vandendriessche.pdf#page=20) · [Associated-polynomial coordinates and the quadratic classification](quadratic-128.md)

The graph has 128 affine points. Translating its value removes the constant; a shear removes the \(x\) term. The parity sum for a marked KM graph implies that every strict binary supermask of \(j\) has coefficient zero in \(f^j\bmod(x^{128}-x)\), for \(1\le j<127\). At \(j=1\) this removes all the remaining odd powers. We use these necessary conditions at higher binary weights regardless of the algebraic degree of \(f\).

## A complete support search

For \(j=1+2^s\), \(s=1,2,3\), record each ordered pair \(a,b\) of selected exponents contributing to a forbidden degree \(1+(a+2^sb-1\bmod127)\). A degree receiving exactly one term cannot cancel. The support solver starts with the empty set. If a forbidden coefficient has just one contribution, every viable completion must include a second ordered pair for it. Branch on the first such additional pair in a fixed list and forbid the earlier pairs in subsequent branches. If all coefficients already pass this test, record the current support and branch on its least additional exponent. Each valid support appears exactly once by these two partitions. This verifies all support choices without visiting all subsets one at a time. [Complete support solver](SparseSupports.cs)

For all exponents and at most ten terms the search visits 94,799,502 branches. With no term cap and degree at most 80 it visits 629,287,251. As an independent check, a direct combination loop visits every support with up to eight terms among all 63 even exponents and finds exactly the same 1,233 supports. A second direct loop scans all \(2^{31}\) supports up to degree 62 and agrees on all 491 survivors. The small run can be replicated by direct expansion of the three powers. [Counts and hashes of the sorted support lists](results/sparse-128.json)

## Testing actual coefficients

For at least two nonzero terms, scaling the input and output makes both initial coefficients one because their exponent difference is invertible modulo 127. For a monomial only the output scaling is needed. The order of every nonzero scalar divides 127. Represent the remaining coefficients by their logarithms in \(\mathbb Z/127\mathbb Z\). Expand each selected power as a product of Frobenius conjugates, group by the reduced power of \(x\), and cancel identical Laurent monomials in pairs. An equation with one surviving Laurent monomial is impossible. One with two is a linear equality on logarithms. Compute its kernel, substitute, and repeat. Quadratic supports already have a complete independent exclusion. [Coefficient program](sparse_arcs.py) · [Earlier quadratic search](quadratic-128.md)

Ten high-dimensional families need an extra step. Two have highest powers 112 and 96 and all exponents divisible by sixteen. The other eight have highest powers 76 and 72 and all exponents divisible by four. The full supports are in the certificate. Write the polynomial as $g(x^s)$ with $s=16$ or $4$. The degree of $g$ is odd (seven or nineteen) and its next coefficient is nonzero. Translating its argument by the next coefficient divided by the leading coefficient kills the next term. Every field element is an $s$-th power, so this is an allowed translation of $x$. After removing the constant, the degree-112 cases have at most six terms. The degree-76 cases remain inside the degree-80 search. No exceptional family of the same leading degree can recur because each requires the erased coefficient.

The remaining **3,885,719** normalized assignments were evaluated directly. At the origin one slope through the graph must appear three times, the other occupied slopes once each. All assignments fail this necessary test. As positive controls, the same implementation with the appropriate long-line size recovers all 48 stored graphs of types eight, sixteen and 32, including their full slope histograms at all 128 origins. [Direct slope check](SparseGraphs.cs) · [All 48 positive examples](results/quadratic-classes-128.json)

## Reproduce in PowerShell 7

From the repository root, with Python 3.10 or later:

```powershell
New-Item -ItemType Directory -Force .work/sparse | Out-Null
Add-Type -Path SparseSupports.cs -CompilerOptions '/optimize+'
[SparseSupports]::Run(126,10,'.work/sparse/ten.json')
[SparseSupports]::Run(80,40,'.work/sparse/degree.json')
python sparse_arcs.py prepare .work/sparse .work/sparse/ten.json .work/sparse/degree.json
Add-Type -Path SparseGraphs.cs -CompilerOptions '/optimize+'
[SparseGraphs]::Run('.work/sparse/families.json','.work/sparse/tested.json')
foreach ($t in 8,16,32) {
    [SparseGraphs]::Run(".work/sparse/control-$t.json",".work/sparse/tested-$t.json",$t)
}
python sparse_arcs.py collect .work/sparse .work/sparse-summary.json
```
