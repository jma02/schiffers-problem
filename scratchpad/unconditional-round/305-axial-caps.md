# Fixed axial supports at native radius 2.3005

Let the wavenumber be one and center the native reporting disk at the origin, with incident wave \(e^{ix}\). Suppose the native sound-soft obstacle lies in the closed disk of radius \(a=4601/2000\). If a rival has the same complex far field and its closure lies strictly inside \(W=(69/64)Q\), then its closure satisfies
\[
            -\frac{37763}{8192}<x<\frac{50063}{8192}.
\]
A rear axial extremum at \(|y|\ge 1/4\) satisfies the stronger bound \(x>-37635/8192\). The same result holds for smaller concentric native disks by inclusion. For general wavenumber \(k\), these are coordinates in units of \(1/k\), and the native assumption is \(kR\le4601/2000\). [Definition of the polygon](253-three-modes.md) · [Earlier axial supports](288-axial-caps.md)

## Contact and coverage

For the forward or rear outward unit normal \(v\), the three complex conditions at a possible smooth axial support are
\[
 U=0,\qquad U_y=0,\qquad (1-\rho)U_{yy}-\rho U_v=0,
 \qquad 0\le\rho\le1.
\]
Here \(\rho=\kappa/(1+\kappa)\) includes every nonnegative wall curvature. The endpoint \(\rho=1\) covers critical zeros, where \(\nabla U=0\). At regular contacts on a one-sided Lipschitz wall, a nonzero-gradient real quadrature provides the analytic local arc. The two axial lines separate the full native disk from every tested contact. Reflection about the incident axis allows \(y\ge0\), since the reflected native and rival obstacles still share their data and the disk is unchanged. [Axial reduction](255-axial-caps.md) · [Lipschitz contacts](300-lipschitz-contacts.md)

The 36 rear and 21 forward rectangles are the exact 2.30 geometry of 288. Their first coordinate is the outward axial distance \(s x\), where \(s=-1\) on the rear and \(s=1\) on the forward side. An independent rational coverage check bounds every possible distance for \(y\ge b\) by
\[
   s x < \min_{(u,v,h):\ su>0,\ v\ge0} \frac{h-vb}{su},
   \qquad W=\{(x,y): ux+vy<h\text{ for all its facets}\}.
\]
In each band \([b,b+1/8]\) the check joins the manifest intervals from the appropriate axial cap through this upper bound. At \(b=1/4\) it starts at the stronger rear cap. At the first omitted band the upper bound is at most the cap and decreases thereafter. All these comparisons use exact fractions. Subrectangles beyond a supporting line of \(W\) are discarded with their boundary, using the strict enclosure hypothesis. [Geometry and verifier](305-axial-caps.py) · [Rectangle manifest](305-axial-caps.tsv)

## Radius dispatch and certification

Only the 288 rectangle coordinates and exact multiplier integers carry their 2.30 labels. For each of the 40 distinct row banks the verifier rebuilds the order-24 energy matrices from outward enclosures of \(J_n(a),Y_n(a)\) at \(a=4601/2000\). It checks the positive-order pivots and determinants before eliminating those coefficients. The contact verifier checks the native radius of each infinite angular-tail call and checks that its radial anchor exceeds that radius. Cached Cartesian Hankel jets and the incident symbols depend only on the spatial coordinates. The rear parity map and conjugated incident wave are those of 255. [Energy matrices](216-shared-supports.py) · [Fixed multiplier integers](288-rows.json) · [Tail bounds](162-trace.py)

For each curvature interval a floating-point midpoint solve selects trial duals. A common dual is then tested at both dyadic endpoints by outward arithmetic, over the four spatial corners with interpolation errors and all three projective charts for the physical complex monopole. Concavity in the transfer parameter extends a successful endpoint test to the closed interval. The default replay recomputes each rectangle and compares all fields with its manifest row. [Cartesian and projective bounds](250-forward-projective.md) · [Curvature loop](278-axial-caps.py)

## Dependencies

This axial result assumes the strict enclosure by \(W\). Its use in a uniqueness proof at this explicit radius requires the coarse supporting lines, the polar and Cartesian proof of \(W\), and the fitted transverse contacts at the same or a larger radius. The uniform radius-32 guard already holds up to \(2.4048255\). The spectrum of the fixed final polygon is independent of the native radius. [Uniform radial guard](184-far-guard.md) · [Dependency order at 2.30](302-right-openness.md) · [Fixed polygon spectrum](296-fitted-curve.md)

Run from the repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/305-axial-caps.py --audit
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/305-axial-caps.py --jobs 12
~~~
