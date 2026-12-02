# A fitted two-mode comparison at native radius 2.29

A single incident traveling plane wave and its full complex far field uniquely determine any admissible planar sound-soft obstacle contained in a disk of radius \(2.29/k\), among all admissible rivals of unrestricted size and location. The admissible solids have connected exterior and one-sided \(C^{1,\mathrm{Dini}}\) walls.

Use coordinates centered on the native disk, scaled so that the wavenumber is one, and orient the incident traveling wave along the positive horizontal axis. The preliminary polygon \(W=(69/64)Q\) contains every one-wave rival through native radius 2.30. At native radius \(229/100\), the two axial tests put every rival strictly between \(x_L=-37635/8192\) and \(x_R=49295/8192\). [Universal polygon](276-envelope.md) · [Axial bounds](278-axial-caps.md)

## Rational curve and spectral count

On the 33 intervals between the knots of 285, add the following second derivatives to the 285 graph, in order, in units of \(1/8192\). Start the added height and slope at zero at \(x_L\).

~~~
 -7    0    0    0 -145   12   -8  -26  140  206  235
-51 -362  -28    7   67 -197  216  -19   42  -35  -93
-91   67    0    0    0  -13   38   -8  -12  451    0
~~~

Call the resulting graph \(Y\). It is concave and continuously differentiable across its 105 rational quadratic panels. Every tangent on the closed comparison interval strictly separates the native disk, as verified separately on both panels adjoining each internal knot. Intersect \(W\) and the axial slab with the upper tangent half-planes at all panel endpoints and in-range eighth-integer abscissas, together with their reflections across the horizontal axis. Exact cut-cell moments on the \(1/32\) mesh certify at most two even modes and zero odd modes through one on 30,331 upper cells. [Rational curve and spectral verifier](287-fitted-curve.py) · [Base curve](285-fitted-curve.py) · [Cut-cell bound](178-cut-cells.md)

## Physical contact test

At a maximizer of height above \(Y\), use the tangent \(\tau=(1,Y')\) and normal \(v=(-Y',1)\). The three complex readings are \(U=U_\tau=0\) and \((1-\rho)U_{\tau\tau}-\rho U_v=0\), with \(\rho\) ranging from the panel's supported curvature floor through one. The check includes all positions between the graph and the known outer polygon, all such curvatures, both quadratures, the complete angular tail beyond order 24, and every common complex monopole. The fitted rows use dyadic multipliers. A dual fitted at the midpoint of a curvature interval must give an outward positive certificate at both endpoints. [Interval verifier](287-fitted-walls.py) · [Fitted multiplier rows](287-fitted-rows.json) · [Projective curvature test](250-forward-projective.md)

All 105 panels passed at native energy radius \(229/100\). The 167 closed pieces used 22,678 accepted spatial tiles, 156,956 curvature intervals and 42,255,657 projective chart nodes on accepted spatial tiles. The manifest selects the earlier 285 row bank on 68 pieces and the fitted 287 bank on 99 pieces. Each piece uses the exact 287 graph and the same reporting radius. In particular all four quarters of panel 61 use its final 40-row fitted bank. The audit verifies every abscissa endpoint and polygon ceiling. The default physical replay checks the stored method, graph, radius, spatial and curvature counts, and projective node count for each piece. [Per-piece verification record](287-fitted-replay.tsv)

If a rival extended to or above the graph, its largest vertical excess would be attained strictly inside the axial interval. The concave graph supplies a separating tangent there, giving one of the excluded contacts. Reflection of the physical configuration across the incident axis gives the lower bound. The tangent polygon therefore contains every rival. A discrepancy chamber between distinct matching obstacles would carry two independent real Dirichlet eigenfunctions at the measurement wavenumber and a ground state strictly below them. Such a chamber cannot fit in this polygon with at most two modes through one. [Discrepancy chamber argument](282-native-radius.md)

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/287-fitted-curve.py
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/287-fitted-walls.py --audit
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/287-fitted-walls.py --jobs 12
~~~
