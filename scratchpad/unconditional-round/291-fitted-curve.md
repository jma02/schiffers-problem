# Full-slab comparison at native radius 2.295

Suppose a bounded planar sound-soft obstacle with connected exterior and one-sided \(C^{1,\mathrm{Dini}}\) boundary fits in a disk of radius \(R\). For \(kR\le459/200=2.295\), one incident traveling plane wave and its complex far field in all observation directions uniquely determine the obstacle among all obstacles in the same class. Only the native obstacle has a size bound.

## Curve and spectrum

Center the disk at the origin, normalize the wavenumber to one, and orient the incident field as \(e^{ix}\). The universal polygon \(W=(69/64)Q\) and the strict axial slab \(L<x<T\), where \(L=-37635/8192\) and \(T=49679/8192\), contain every matching obstacle at this native radius. [Polygon enclosure](276-envelope.md) · [Axial enclosure](288-axial-caps.md)

Extend the formula for the 287 graph through \(T\), and append \(T\) to its knot sequence. Add a continuously differentiable piecewise quadratic with initial height \(-2478/8192\) and slope \(1437/8192\) at \(L\). The remaining 34 integers in the coefficient file, divided by 8192, give its constant second derivatives on successive knot intervals. The resulting graph \(Y\) is concave across all 106 panels after inserting the knots of the base graph. An exact bound on the tangent intercept across each closed panel proves that every tangent separates the native disk. [Base graph](287-fitted-curve.py) · [Rational coefficients](291-coefficients.json) · [Geometry verifier](291-fitted-curve.py)

Intersect \(W\) and the slab with the half-planes below all tangents at panel endpoints and eighth-integer abscissas, and above their horizontal reflections. The square-average comparison on a grid of side \(1/32\) certifies at most two even modes and zero odd modes through squared wavenumber \(4097/4096\) on 30,142 upper cells. In particular the polygon \(P\) has a two-mode neighborhood of radius \(1/4096\). Indeed \(P+B_\delta\subset (1+\delta/R)P\) because \(B_R\subset P\), and \((1+\delta/R)^2<4097/4096\) with normalized \(R=459/200\) and \(\delta=1/4096\). [Cut-cell bound](178-cut-cells.md) · [Spectral verifier](291-fitted-curve.py)

## Physical wall exclusion

Suppose a rival reaches the graph. Its maximum vertical excess \(y-Y(x)\) is nonnegative and the strict axial bounds place that maximizer in the interior of the comparison interval. The raised tangent there supports the rival and misses the native disk. The native field must satisfy the three complex contact conditions
\[
 U=U_\tau=(1-\rho)U_{\tau\tau}-\rho U_v=0,
 \qquad \tau=(1,Y'),\quad v=(-Y',1).
\]
The verifier includes every offset from zero to the boundary of \(W\) and all admissible curvatures up to \(\rho=1\). Each closed panel uses its own one-sided second derivative. For every real projective direction of \((1,\operatorname{Re}b_0,\operatorname{Im}b_0)\), at least one energy inequality of the same outgoing field must fail. A dual chosen inside a curvature interval must give an outward certificate at both endpoints. The verifier retains angular orders through 24 and bounds the infinite tail. [Contact and curvature equations](216-curved-graph.md) · [Projective test](250-forward-projective.md) · [Wall verifier](291-fitted-walls.py)

The 186 closed pieces cover all 106 panels with 23,116 accepted spatial tiles, 149,061 curvature intervals and 37,657,456 projective chart nodes on accepted spatial tiles. The manifest selects the earlier 285 bank on 13 pieces, the 291 fitted bank on 111, and the 292 forward bank on 62. Every calculation uses the same 291 graph and native energy radius. [Per-piece certificate](291-fitted-replay.tsv) · [Fitted multipliers](291-fitted-rows.json) · [Forward multipliers](292-fitted-rows.json)

The upper contact is therefore excluded. Reflecting the whole configuration about the incident axis gives the lower exclusion. Both obstacles are contained in the same two-mode polygon. A discrepancy chamber for distinct obstacles would supply two independent real Dirichlet eigenfunctions at one and a ground state strictly below one. Zero extension would give three modes through one in the polygon, contradicting its spectral count. [Discrepancy chamber proof](282-native-radius.md)

From the repository root, the default physical replay checks the exact panel, method, endpoints, offset ceiling and three adaptive counts for each piece.

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/291-fitted-curve.py
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/291-fitted-walls.py --audit
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/291-fitted-walls.py --jobs 12
~~~
