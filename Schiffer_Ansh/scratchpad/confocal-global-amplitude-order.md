# Global outgoing amplitude order and one modulus for every confocal soft size

For every sufficiently large adjacent pair selected in the [planar ellipse](planar-ellipse-two-mathieu-receivers.md), [prolate](prolate-two-axial-modes-unknown-wall.md) or [oblate](oblate-two-modes-all-aspects-and-labels.md) two-mode reconstruction, the higher outgoing amplitude is strictly larger at **every** positive admissible size, for any fixed focal parameter and for each permitted angular parity or order. Consequently the relative soft phase \(G=\arg R_{\rm lo}-\arg R_{\rm hi}\) increases strictly throughout the family. For every prescribed incident plane wave one can select two active weights such that the **single real reading** \(\tfrac12|E_{\rm lo}-E_{\rm hi}|\) identifies every sound-soft radius. It is the magnitude of one linear functional of the scattered far field; the two additive calibration constants cancel. Its square, the angularly combined scattered intensity, also suffices.

In the oblate family and for a planar ellipse, the limiting focal disk/segment is included. Its relative phase can have either sign a priori from the earlier estimate. We treat the sign and the resulting scalar choice explicitly in §3.

## 1. An inward comparison that needs three initial inequalities

Use inward natural time \(dt=-d\mu\) for the planar ellipse and \(dt=-dz/p\) for a three-dimensional spheroid, with \(p=z^2-\sigma c^2\), \(\sigma=+1\) prolate and \(-1\) oblate. For the physical radial mode, \(R_{tt}=\beta R\), where

\[
\beta=\lambda-z^2 \quad\hbox{(plane)},\qquad
\beta=p(\lambda-z^2)+\sigma m^2c^2\quad\hbox{(three dimensions)}.
\]

Define \(S_j=|R_j|^2,\ P_j=\Re(\bar R_jR_{j,t}),\ K_j=|R_{j,t}|^2\). On each forbidden subinterval we have the exact system

\[
\dot S_j=2P_j,\qquad \dot P_j=K_j+\beta_jS_j,\qquad \dot K_j=2\beta_jP_j. \tag{1}
\]

If \(S,P,K\) are nonnegative and strictly ordered for the two modes at one point, and \(\beta_{\rm hi}\ge\beta_{\rm lo}\ge0\) inward from there, the three inequalities persist for every finite inward time. This follows by ordinary Volterra iteration of (1) for each mode and for their difference, with nonnegative source and coefficients. A possible singular endpoint at infinite inward time requires no uniform interval length.

Let \(b=100(1+c_*)\), \(b_1=b+1\) for the plane and prolate families, and \(b=(1-\eta)N,\ b_1=(1-\eta/2)N\) with the fixed sufficiently small \(\eta>0\) from the oblate proof. On the whole range \(z\ge b\) the previous signed-Laplace estimates already give \(H_{\rm hi}>H_{\rm lo}>0\) and \(-H'_{\rm hi}>-H'_{\rm lo}>0\) for \(H=|u|^2\), derivatives here being in outward \(z\). Uniformity includes every planar choice of the two angular parities. In prolate ground orders the same inequalities follow directly from the positive Laplace density. In either dimension, \(S_j=H_j/a\), \(P_j=(a'H_j/a-H_j')/2\), with \(a=\sqrt p\) in the plane and \(a=p\) in three dimensions. In both cases \(a'>0\) at positive \(z\). Hence \(S_{\rm hi}>S_{\rm lo}>0\) and \(P_{\rm hi}>P_{\rm lo}>0\) on this whole outer range.

To get the missing derivative-energy inequality at \(b\), first bound \(K_{\rm lo}(b_1)\le C N^C S_{\rm lo}(b_1)\). On the exterior side of \(b_1\) take an inward-time interval of length \(h=N^{-4}\), ending at \(t(b_1)\). It lies inside \(z\ge b\), with \(z=b_1+O(1)\); this uses \(dz/dt=-\sqrt p\) or \(-p\), respectively, with \(p=O(N^2)\). We have \(\sup|R|\le |R(b_1)|\) there by \(P_{\rm lo}>0\), and \(\sup|\beta|\le C N^4\). Taylor's formula applied to \(R(t-h)\) bounds \(|R_t(t)|\le (2/h+h\sup|\beta|/2)|R(b_1)|\), as asserted. These crude polynomial powers suffice.

On the strip traversed inward from \(b_1\) to \(b\) let \(\beta_{\min}=\min\beta_{\rm lo}\) and \(g_{\min}=\min(\beta_{\rm hi}-\beta_{\rm lo})\). For the fixed radial strip, \(\beta_{\min}\ge c_1N^2,\ g_{\min}\ge c_1N\), and its natural-time length is bounded below independently of \(N\). For the oblate strip, \(\beta_{\min}\ge c_\eta N^4,\ g_{\min}\ge c_\eta N^3\), and the time length is at least \(c_\eta/N\). These assertions follow from the displayed \(\beta\), \(\lambda_j=N^2+O(N+c_*^2)\), \(\Delta\lambda\ge N\), and the bounded azimuth shift difference \((2N+1)c^2\). In particular throughout that strip \(\ddot S_{\rm lo}\ge2\beta_{\min}S_{\rm lo}\), with \(\dot S_{\rm lo}(b_1)>0\). Hyperbolic cosine comparison gives

\[
 S_{\rm lo}(b)\ge \cosh(c_2N)\,S_{\rm lo}(b_1).
\]

The third equation of (1) gives \((K_{\rm hi}-K_{\rm lo})^{\boldsymbol\cdot}\ge g_{\min}\dot S_{\rm lo}\) on the same strip, because both ordered \(P\)'s are positive. Integration proves

\[
 K_{\rm hi}(b)-K_{\rm lo}(b)
 \ge -C N^C S_{\rm lo}(b_1)+g_{\min}\big(S_{\rm lo}(b)-S_{\rm lo}(b_1)\big)>0.
\]

This is also valid when the lower mode's derivative has no monotone logarithmic slope. The lower mode has \(K_{\rm lo}>0\) by its nonzero Wronskian.

## 2. Verifying the remaining core, including the oblate centrifugal sign

In the plane, \(\lambda-z^2>0\) and the potential gap is \(\Delta\lambda>0\) throughout the core. For a prolate spheroid \(\lambda-z^2>0\) on the same range, \(p>0\), and the azimuth terms are nonnegative and ordered, including the two zonal modes. For an oblate spheroid \(\beta/p=\lambda-z^2-m^2c^2/p>0\) on \(0\le z\le b\). Indeed \(x+m^2c^2/(x+c^2)\) is convex in \(x=z^2\); its endpoint maxima are at most \(m^2\) and \(b^2+O(c_*^2)\), both below the native eigenvalue for \(N\) large. The gap is \(p\Delta\lambda\) for the zonal pair and \(p\Delta\lambda-(2N+1)c^2>0\) for consecutive azimuthal ground modes. The strict inequality \(\Delta\lambda>2N+1\) was proved from the angular ground-state mass estimate in the oblate note. Thus (1) propagates the three strict inequalities to every smaller positive radius, and on to the ordinary oblate/planar endpoint in natural time. On compact ordinary time intervals the difference in \(S\) even stays at least its positive initial value.

Since \(H_j=aS_j\), the strict global order gives \(G'=1/H_{\rm lo}-1/H_{\rm hi}>0\) at every positive radius. The winding proofs give \(G(\infty)=\pi/2\). In the prolate case the Frobenius endpoint phases both tend to \(-\pi/2\) on the chosen lifts, so \(G(c+)=0\). The modulus \(|E_{\rm lo}+E_{\rm hi}|=2\cos G\) is strictly decreasing from \(2\) to \(0\) there, even for axial incidence. An independent [prolate argument](prolate-axial-global-modulus-order.md) obtains this axial conclusion by selecting adjacent degrees with a large irregular-mode ratio.

## 3. Select the pair at the ordinary focal endpoint

At the planar/oblate endpoint, global amplitude ordering alone leaves the initial relative phase \(G_0\) undetermined. For an upper mode with odd meridian parity the ordinary-endpoint first-kind value is zero and its phase is exactly \(-\pi/2\) in the chosen lifts. For each even meridian mode its regular value at the endpoint is strictly positive, and its phase is \(-\pi/2+e_j\) with \(0<e_j\le\varepsilon_j\to0\) by the earlier core bounds. Consequently an odd upper mode always gives \(G_0\ge0\), irrespective of the lower mode parity. A sequence of even meridian modes also admits arbitrarily large adjacent degrees with \(e_j>e_{j+1}\), since a strictly positive sequence tending to zero cannot be eventually nondecreasing.

* For an oblate axial wave choose \(N\) even, so the high zonal degree \(N+1\) has odd meridian parity. Both zonal weights are active at each pole. For oblate nonaxial waves, all the angular azimuthal ground modes are active, and every one has even meridian parity \(n-m=0\). Choose a descending adjacent step of their positive \(e_n\)'s as above. The two resulting pairs of weights are fixed for a given focal parameter and cover every direction, including equatorial and axial incidence.
* For a planar ellipse choose a sufficiently large descending adjacent step \(N,N+1\) for the all-cosine-parity sequence. The two cosine-like angular functions are active at the two axial incident directions, by the uniform Fourier approximation in the planar note. For nonaxial incidence the odd Mathieu eigenfunctions of degrees \(N+1,N+2\) are consecutive Dirichlet Sturm eigenfunctions on the ordinary angular interval \((0,\pi)\), so they have no common interior zero by strict interlacing, with the other angular half-circle obtained by reflection. Choose whichever of those upper odd modes is active. At its immediately preceding degree pick an active parity by the uniform sine/cosine approximation already proved. Hence five fixed available weights suffice across all planar waves: both parities at \(N,N+1\) and the odd mode at \(N+2\). Only the selected two enter the single weighted integral for that particular incidence.

For each such selected pair the known \(G_0\ge0\), its positive-radius derivative is strictly positive, and its upper limit is \(\pi/2\). Therefore \(2\cos G=|E_{\rm lo}+E_{\rm hi}|\) strictly decreases to zero. Equivalently \(\tfrac12|E_{\rm lo}-E_{\rm hi}|=\sin G\) strictly increases to one. The difference implements the same reconstruction using only scattered amplitudes, since \(E_j\) is one plus a known multiple of the raw angular far coefficient. Thus a single combined intensity \(\tfrac14|E_{\rm lo}-E_{\rm hi}|^2\) suffices on the whole finite-radius range. This includes the two-sided segment or disk as proved in the preceding screen analyses. [Oblate endpoint analysis](oblate-one-soft-reading-and-disk-limit.md) · [Planar endpoint analysis](planar-ellipse-two-mathieu-receivers.md)

There is a sharp distinction even for these same two modes. Every nonconstant *real linear* statistic of their complex coefficients has the form \(C+\Re(aE_{\rm lo}+bE_{\rm hi})\). At infinity \(E_{\rm hi}/E_{\rm lo}\to-1\) while \(E_{\rm lo}\) has phase \(-2z+\text{constant}+O(1/z)\). For \(a\ne b\) the real statistic crosses \(C\) infinitely many times by its alternating signs on sequences spaced a quarter wavelength apart. For \(a=b\ne0\) the [large-radius expansion](spheroid-one-reading-unknown-label-large-radius.md) (or its planar form) gives a nonzero \(z^{-1}\) oscillatory term with the same linear phase, and the same infinitely many crossings. The modulus after adding the known reference retains precisely the phase-difference information lost by projecting onto one fixed real axis.

**What worked.** The outer transform supplies two inequalities. A short forbidden slab supplies a third by integrating the derivative-energy difference. Three nonnegative quantities then transfer by an exact linear system through the entire remaining core. This gives strict radial amplitude order with no focal-endpoint regularity or derivative-ratio assumptions.

**Where it stops.** The relative phase is ordered for every sufficiently high adjacent pair. Monotonicity of its cosine at ordinary focal endpoints requires the indicated selection of angular weights. The already proved unknown-label results use two complex measurements at general sizes, or one complex reading at sufficiently large true sizes. These radial comparisons assume the confocal frame is supplied.
