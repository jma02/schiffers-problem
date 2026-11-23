# One fixed real receiver per cluster detects arbitrarily mixed inward and outward changes

Fix one incident plane \(e^{ikd\cdot y}\) in 3D. In each of \(N\) known balls \(B_R(c_j)\) two configurations contain arbitrary local soft shapes \(K_j,D_j\) that are comparable by inclusion. Either direction may occur in any ball, independently; empty clusters are allowed. The two whole configurations need not be ordered. Suppose the triple-radius balls are disjoint, \(x=kR\le1/50\), and the nonnegative symmetric matrix
\[
 S_{jl}=\frac{1}{k(|c_j-c_l|-3R)}\quad(j\ne l),\qquad S_{jj}=0,
 \qquad \eta=\max_j\sum_l S_{jl}\le .025 .
\]
Write \(\Delta=F_K-F_D\) and take the following \(N\) **real** readings of this same incident-wave column:
\[
 Y_l=4\pi\Re\left[e^{-ikd\cdot c_l}\fint_{S^2} e^{ik\omega\cdot c_l}\Delta(\omega,d)\,d\omega\right].
\]
For every \(1\le p\le\infty\) these predetermined smooth receivers satisfy
\[
 \|(Y_l)_l\|_{\ell^p}\ \ge .65\,
 \|(\operatorname{cap}(D_j)-\operatorname{cap}(K_j))_j\|_{\ell^p}.
\]
The constants are independent of \(N\), the number and curvature of local components, and the size of each individual change. This distinguishes any two such actual configurations. No finite-dimensional parameterization of the shape in a ball, common ordering across balls, or measurement at a second incidence is used.

## Exact telescoping and the focused receive waves

Change the configuration one ball at a time, keeping the physical incoming plane fixed. Successive global solids are nested in one orientation, with an identical wall outside the active ball. Denote the local inner and outer bodies by \(I_j,O_j\), and take \(\epsilon_j=1\) for \(K_j\subset D_j\), \(-1\) for the reverse. The reciprocity identity for each step has zero integrand on all unchanged walls because the inner physical field vanishes there. Denote by \(H_{J_j}\) the positive isolated Helmholtz lift, on \(B_{3R}(c_j)\setminus J_j\), of the isolated static total \(1-p_{J_j}\) on the reporting sphere and zero on the wall. Put
\[
 B_j=\int_{\partial O_j}(\partial_\nu H_{O_j})\,H_{I_j}\,dS
 \ge \operatorname{cap}(O_j)-\operatorname{cap}(I_j)\ge0 .
\]
This number is independent of the incident direction, the receive mode and the hybrid configuration used at that step. Zero increments may be discarded. Averaging each reciprocal exterior wave with \(e^{ik\omega\cdot c_l}\) gives a genuine Helmholtz receive solution with entire incident field \(j_0(k|y-c_l|)\), by the spherical plane-wave identity. This is only a reciprocal representation of the angular receiver.

Write \(\tau=2x/(1-3x)\), \(\sigma=\tau\eta\), \(C_0=(1/3+x)/(1-3x)\), and let \(e=E(x)+(3/2)(1+C_0)\sigma/(1-\sigma)\), \(E(x)=x[6+(1+3x)/(1-3x)]\). By the [cluster estimate](forward-capacity-order-separated-clusters.md), the actual field in the inner configuration on the active outer wall of cluster \(j\), after removing the local phase \(e^{ikd\cdot c_j}\), lies in \(H_{I_j}\{|z-1|\le e\}\). For \(l=j\), the normalized adjoint conormal is in \((\partial_\nu H_{O_j})\{|z-1|\le e\}\): the isolated focused wave is the normalized average of the centered plane incidences, all of which obey the same disk estimate, and all other-cluster feedback obeys the same contraction bound. Therefore its real diagonal measurement coefficient after division by \(\epsilon_jB_j\) is at least \(m(e)=(1-e)^2\), since \(e<1/2\).

## Leakage between different receive centers

For receiver \(l\), its incident field is bounded in the reporting region of \(j\) by \((I+S)_{jl}\) (by \(1\) on the diagonal and by \(1/(k|y-c_l|)\) off it). For every hybrid configuration the outgoing single-wall Dirichlet lifts have an entrywise interaction majorant \(\tau S\), on wall or report. Their input trace norms are bounded entrywise by \(V_{jl}=[(I-\tau S)^{-1}(I+S)]_{jl}\). On the reporting sphere \(j\) the entire physical adjoint field is bounded by \((1+C_0)V_{jl}\): the incoming field and all other contributions cost at most \((I+S)_{jl}+(\tau S V)_{jl}=V_{jl}\); the own contribution is at most \(C_0 V_{jl}\). Since the static reporting trace is at least \(2/3\), positivity of the Helmholtz lift bounds its conormal at the outer wall by \((3/2)(1+C_0)V_{jl}\partial_\nu H_{O_j}\). This bound is uniform over the different hybrids used for different \(j\). Exact phase cancellation in the off-diagonal terms is unnecessary.

Write \(Y=A(\epsilon_j B_j)_j\) real-linearly. The diagonal is bounded below by \(m(e)\). Both the maximum row sum and maximum column sum of the absolute off-diagonal entries are at most
\[
 L=(1+e)\tfrac32(1+C_0)
       \left[\eta+\frac{\sigma(1+\eta)}{1-\sigma}\right].
\]
Indeed \(V\) is symmetric, and deleting its diagonal leaves the \(S\) term plus a tail with row and column sums at most \(\sigma(1+\eta)/(1-\sigma)\). Thus the off-diagonal operator has norm at most \(L\) on every \(\ell^p\) by interpolation (or the weighted sum inequality). Substitution of \(x=.02,\eta=.025\) gives \(m(e)-L>.65\); the bounds improve for smaller values. This proves the claim.

**What worked.** A plane-wave expansion centered on each known cluster gives one fixed real measurement per possible local change. The shrinking interaction is controlled in both index directions, so the stability margin persists as the number of affected clusters grows. Changes at different sites may have opposite signs.

**Where the comparison stops.** If the shapes *cross within the same ball*, the local signed pressure integral need not control their capacity or geometry. Earlier full-column uniqueness for small separated rooms covers a different situation: it uses the entire angular pattern and allows arbitrary rivals. [Full-column room result](soft-yukawa-comparison.md)


The sharper wall estimates give a lower factor greater than .90241. An arbitrary open receiver aperture suffices by approximation of separately specified fields on the disjoint balls, with a possible loss in noise stability. Fewer than \(N\) continuous real measurements necessarily admit equal readings for different configurations even with only one sphere per ball, by applying the deterministic Borsuk–Ulam theorem to the vector of radii. [Proof and sharp measurement count](mixed-order-focus-and-cap-audit.md)
