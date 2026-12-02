# The comparison polygon on the 2.30 slab

Use the native disk of radius \(23/10\), centered at the origin, with \(k=1\) and incidence \(e^{ix}\). The two certified caps are \(L=-37763/8192\) and \(R=50063/8192\). The polygon described below contains the entire native disk. Its third Dirichlet eigenvalue exceeds \(4097/4096\). The physical calculation excludes every contact with the comparison curves. [Full uniqueness theorem and proof](296-native-radius.md) [Axial supports](288-axial-caps.md) · [Preceding theorem through 2.295](291-native-radius.md)

Continue the 2.295 curve to the enlarged interval by extending its first and last quadratic pieces. To this graph add a continuously differentiable piecewise quadratic correction. Its initial height and slope and the successive second derivatives are the integers in the coefficient file divided by 8192. The verifier specifies all 43 correction knots and the 109 endpoints of the physical panels, checks concavity on every panel and compares both endpoint heights and slopes with those obtained from the panel midpoint. Every tangent leaves the entire native disk strictly on its inner side. [Coefficients](296-coefficients.json) · [Exact curve and polygon](296-fitted-curve.py)

The height near the left cap is negative. This is permitted: each upper tangent is an inequality on the entire solid, and reflecting the experiment in the incident axis gives the corresponding lower inequality. In fact their intersection with the two vertical caps and the preliminary polygon \(W\) begins at \(x=-3675563622489/837290868736\), approximately \(-4.38983\). This abscissa is strictly to the right of the cap at \(-4.60974\). Confining every rival by both sets of inequalities therefore removes an additional rear portion of the axial slab. The spatial verifier accepts either sign of the actual ordinate and uses \(x^2+y^2\) when a search rectangle meets the axis.

Take all the tangent half-planes at panel endpoints and at the intervening eighth-integer abscissas and reflect in the axis. Clip by \(W\) and the axial caps. The exact cut-cell calculation at mesh width \(1/32\) uses 29,829 upper cells. Through \(4097/4096\), it bounds the even count by two and the odd count by zero. At \(1025/1024\) the same grid bound allows one odd mode. The smaller threshold already gives the strict two-mode comparison needed at the physical frequency. [Grid proof](178-cut-cells.md)

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/296-fitted-curve.py
~~~

The [physical manifest](296-fitted-replay.tsv) covers all 108 panels from cap to cap. For 197 pieces the usual order-24 estimates suffice. In the remaining eight pieces on the same panel, separate infinite-mode bounds for pressure, gradient and Hessian readings exclude contacts up to the limiting curvature. [Physical verifier](296-fitted-walls.py) · [Derivative estimates](301-forward-tail.md)
