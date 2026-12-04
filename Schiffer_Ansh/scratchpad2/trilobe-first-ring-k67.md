# All incidence directions reach the first ring at \(k=67/10\)

Take the sound-soft radial wall \(\rho=1+(3/25)\cos(3\theta)\). For every incident plane-wave direction at \(k=67/10\), the native pressure is nonzero on a finite collection of open radial segments from the true wall to \(r=29/20\), reaching that circle with nonzero pressure. Consecutive rays are at most \(\pi/12\) apart, and on each of them

\[
              |U(r,\theta)|>0.005677\,[r-\rho(\theta)] .
\]

Every near-wall sector between consecutive such paths has area less than \(0.173848\), strictly below the minimum area \(\pi j_{0,1}^2/k^2\) of a Dirichlet sign domain at this frequency. This is the inner portion of the all-rival enclosure. It applies to the entire continuum of incidence angles. [Near-wall mesh proof](trilobe-inside-first-ring.md)

## Reproducing the bounds

The dyadic outgoing coefficient bank was generated using the \(k=67/10\) option of the coefficient selector. The exact incident field is retained in every trial. The verifier represents \(k\) as the exact Arb rational \(67/10\); floating point is only used to propose coefficients. The selector is unnecessary when using the frozen file. [Bank](trilobe-incidence-67-coeffs.json) · [Coefficient selector](trilobe_incidence_coefficients.py)

From the directory containing the files, run the two checks below with NumPy and python-flint available.

~~~text
python trilobe-all-incidences-conormal.py --k67
python trilobe-inner-spoke-network.py --k67
~~~

For the saved wall check the consecutive wall-angle ranges are \(0\ldots386,\ 384\ldots770,\ 768\ldots1152\). Their overlaps include the centered second-difference stencils at both interfaces. The opposite half of the \(2304\)-point circle follows by simultaneous reflection of wall and incidence angles. The largest retained coefficient residual sum at a wall node is \(1.194\times10^{-13}\) rounded up. The remaining Jacobi–Anger tail there is less than \(2.70\times10^{-24}\). The rectangle projection error in the radial derivative is below \(6.72\times10^{-20}\). [Checker](trilobe-all-incidences-conormal.py) · [Rows 0–386](trilobe-67-a.log) · [Rows 384–770](trilobe-67-b.log) · [Rows 768–1152](trilobe-67-c.log)

The [physical residual transfer](three-lobe-uniform-conormal.md) still applies with the original constants. The star-shaped trace estimate increases with \(k\) on this interval. The radial collar face has \(k\delta/\sigma>0.6>1/2\), so the same order-zero Hankel energy estimate gives \(|\Phi|\le1/2\), \(|\nabla\Phi|\le4\). The zeroth-order term of \(-\Delta-k^2\) reduces the action on the nonnegative barrier by at most \(64H_c\), and the bound for the residual load is \(64F_0+F_2/r_0^2\). The proof yields the same divided-pressure error \(0.000462\) on all radii up to \(1.45\). In particular the maximum-principle step uses only the subcritical thin radial collar. The wall verifier also gives a uniform positive lower bound \(0.02165\) for \(|\partial_r U|\) after subtracting the interpolation, quantization and physical-field errors from the logged projection lower bound \(0.02449159\).

For each radial segment the normalized trial is \((T(r,\theta)-T(\rho,\theta))/(r-\rho)\). The radial nodes are the \(301\) Lobatto nodes of the affine radial interval, with all \(1320\) incident-angle intervals. The rectangular truncation error is below \(3.85\times10^{-16}\), the interpolation cost below \(0.004968\), and the native positive lower bound exceeds \(0.005677\). Eight of the nine fundamental rays are certified for all incidence angles, and on the ninth ray 1270 of the 1320 incidence intervals pass. Rotations and reflections then give maximum spacing \(2(2\pi/48)\). The upper bound for every remaining sector is \((\pi/24)[(29/20)^2-(22/25)^2]\). [Radial checker](trilobe-inner-spoke-network.py) · [Complete radial output](trilobe-67-inner.log)

**Independent check.** A separate review checked that the exact new rational frequency propagates into every outgoing and regular mode, strip bound, radial recurrence and area threshold in both checkers. The lower distance bound on the outer collar face and the physical multiplier and barrier estimates also passed that review.

**What worked.** Certifying a connected set of rays for each incident direction leaves cells with too little area to support any native Dirichlet domain. A globally nonzero native field throughout the inner annulus is unnecessary. This computation still needs exterior access on the reporting circle to exclude rivals outside the host.
