# Quantitative use of an individual live interface trace

This note gives the finite power modulus connecting the [Wronskian transmission inequality](dipole-quasimode-transmission.md) to local boundary observability. Let \(v,\phi,\Phi,w,\delta\) have the meanings there. The chosen link carries one actual normalized real chamber eigenfunction with \(\|\operatorname{Tr}_e w\|_2>0.00025/3\), \(\|w\|_\infty\le4\), and \(\|\nabla w\|_2<8\).

## 1. Locate a subinterval and bound the smooth chart constants

Use normal and tangential coordinates \(x,y\). For a straight edge the chart is rigid. For a circular edge use \(r=a e^{\pm x}\), angular coordinate \(y\) translated so the desired midpoint is zero; positive \(x\) is the new side. The conformal scale and inverse scale are at most 2. In these coordinates the potential in the Helmholtz equation is constant or \(\mu a^2 e^{\pm2x}\). Put \(L=10^{-15}\) and \(r_*=10^{-40}\).

Remove physical arclength \(10^{-12}\) from each endpoint of the chosen edge. The discarded squared trace mass is at most \(32\times10^{-12}\). The remaining mass exceeds \(6\times10^{-9}\) on a total length at most 2. Subdivide into chart intervals of length \(2r_*\), discarding a last incomplete interval. Thus some interval \(I=(-r_*,r_*)\), after translation, has mean \(w^2>10^{-9}\). The conversion between arclength and \(dy\) on an edge is a constant and cancels in its mean. Because \(|w|\le4\), a fraction greater than \(5\times10^{-11}\) of \(I\) has \(|w|\ge10^{-5}\).

The centered new-side square \(0<x<L,\ |y|<L/2\) meets no other edges. On this square one may use the bound \(|\phi|\ge m x\), \(m=10^{-35}\). For instance, the Bessel product used in the [cell propagation estimate](dipole-interior-propagation.md) gives \(|J_1(ts)|/(s\sqrt N)\ge10^{-6}|s-a|(1-s)\) for \(0\le s\le1\), with \(N=\pi J_0(t)^2/2\). On a straight edge both radial gaps are at least \(10^{-13}\) throughout the square, and \(\phi=J_1(ts)x/(s\sqrt N)\) up to sign. On a circular edge, \(|s-a|\ge 0.5|x|\), \(1-s>0.4\), and the physical height above the diameter is at least \(10^{-13}\). The normalized dipole has chart second derivatives below \(10^4\) by its plane-wave representation and the bounds on the chart derivatives.

Let \(U\) be the exact bounded Helmholtz comparison on the new half, zero on its base, constructed by the free rectangle approximation. Write \(\bar U\) for its zero extension to the old half, \(g(y)=\partial_xU(0,y)\), and \(\rho=\|v-\bar U\|_{L^2(\text{two half-squares})}\), in physical area. The estimates below use only the bounds \(10^{800}\) for \(|U|,|\nabla U|,|D^2U|,|g|,|g'|,|g''|\) on the central chart of radius \(4r_*\); the [tangential analyticity estimate](dipole-edge-conormal.md) gives smaller constants. Normal differentiation and arclength factors cancel in \(w\partial_n U\,d\ell_e=\pm wg\,dy\).

## 2. The flux controls a positive fraction of the conormal

For \(0<h<r_*\), let \(w_h\) be tangential convolution of the trace on the full line or full circle with a nonnegative cubic B-spline kernel supported on \([-h,h]\), of integral one. Four convolutions of a uniform interval give \(\|\partial_y^j w_h\|_\infty\le4(4/h)^j\) for \(j=0,1,2\). Moreover
\[
 \|w_h-\operatorname{Tr}w\|_{L^2(dy)}\le24\sqrt h .
\]
For a translation by \(s\le h\), compare the two boundary values by going to height \(0<z<s\), translating by \(s\) there, and returning. Square using the three-term inequality, integrate in \(y\) and average in \(z\). Each of the three segments contributes at most \(s\|\nabla w\|_2^2\) before the factor three. The Dirichlet energy is conformally invariant in the circular collar, and \(w\) is extended by zero off the disk for the straight line. The assertion follows since \(\|\nabla w\|_2<8\). Sobolev traces follow by density.

Pick nonnegative \(C^2\) cutoffs \(\xi(y)\) and \(\zeta(x)\) at scale \(r_*\), equal to one on \(I\) and at \(x=0\), supported within distance \(3r_*\) of the midpoint, bounded by 1 with derivatives through order two at most \(1000r_*^{-j}\). Use the physical test \(\eta=\zeta\xi w_hg\) in the Wronskian inequality. It is \(C^2\) with compact support; its use follows also by smooth approximation. The product rule, the fixed chart scale, and the displayed \(10^{800}\) bound give \(\|\eta\|_{C^2}\le10^{1000}h^{-2}\). In the one-sided quotient \(b=U\eta/\phi\), divide both \(U,\phi\) first by \(x\) using \(U(0,y)=\phi(0,y)=0\) and the integral of their normal derivatives. Their divided \(C^1\) norms are bounded by the respective \(C^2\) norms, and \(|\phi/x|\ge10^{-35}\). Thus
\[
 M_0+M_1\le10^{2000} h^{-2}.
\]
These constants absorb the conversion between Euclidean distance and chart coordinate, in both \(x\) and \(y\).

Let \(\epsilon=\max(147\sqrt\delta,\epsilon_\phi^{1/3},\rho)\), where \(\epsilon_\phi\le4\sqrt\delta\) bounds the protected \(H^1\) error. Below we use \(\epsilon\le 10^{-10^6}\), so set \(h=\epsilon^{2/5}<r_*\), and take the one-sided cutoff width \(\ell=\epsilon_\phi^{2/3}\) in the Wronskian estimate. The strip area factor satisfies \(C_e\le10\). Its bound and the foregoing product inequalities give
\[
 \left|\int \xi w w_h g^2\,dy\right|
 \le 10^{2010}h^{-2}\epsilon .
\]
Replacing \(w_h\) by \(w\) costs at most \(10^{1610}\sqrt h\), by Cauchy–Schwarz and the trace smoothing error. Since \(\xi\ge0\) and equals one on \(I\),
\[
 \int_I w^2g^2\,dy \le 10^{3000}\epsilon^{1/5}.
\]
Where \(|w|\ge10^{-5}\), the subset on which \(|g|>10^{1600}\epsilon^{1/10}\) has length at most \(10^{-190}\) by Chebyshev. It follows that **at least a fraction \(10^{-12}\) of \(I\)** has
\[
 |g|\le 10^{1600}\epsilon^{1/10}.
\]
This conclusion allows arbitrary sign changes of the live eigenfunction along the interface.

## 3. Explicit input accuracy for a new seed

Fix a target \(0<s<1\) for the new seed's physical \(L^2\) norm. Put
\[
 E(s)=10^{-1100000}s^{1000},\qquad
 \eta_{\rm old}(s)=10^{-50}E(s)^2,\qquad
 \Delta_{\rm edge}(s)=10^{-600}E(s)^{18}.
\]
Suppose \(\|v\|_{L^2(\text{whole old cell})}\le\eta_{\rm old}(s)\) and \(\delta\le\Delta_{\rm edge}(s)\). The [one-sided free approximation](dipole-edge-approximation.md) gives
\[
 \rho\le10^8\left[
    \left(\frac{\sqrt\delta}{m^2L^2}\right)^{1/9}
    +\sqrt{\eta_{\rm old}/L}+\eta_{\rm old}/L\right]\le E(s).
\]
The last inequality uses \(m^2L^2=10^{-100}\). Also \(147\sqrt\delta,\epsilon_\phi^{1/3}\le E(s)\). The preceding conormal bound is then at most \(10^{-108400}s^{100}\) on a fraction \(10^{-12}\) of \(I\).

The [analytic boundary interpolation estimate](dipole-edge-conormal.md) applies on that interval, after restriction to the central subrectangle with rescaling length \(L/4\). Its closure only meets the smooth interior of the base, so local \(H^1\) suffices even when the full square has corner jumps. The complex interpolation exponent is \(\log2/\log(400/10^{-12})>0.02\), its normalized holomorphic conormal bound is below \(10^{800}\), and imaginary-translation propagation from the base costs at most 2 in these small coordinates. The normalized observed conormal includes the additional factor \(L/4\). In particular \(|U|\le s/4\) on a chart ball of radius \(r_*/4\) centered a distance \(r_*/2\) into the new side. The chart image contains a physical ball of radius \(10^{-42}\) with its center at distance at least \(10^{-42}\) from all edges. The physical \(L^2\) norm of \(v\) there is at most \(E(s)+s/4<s\).

**What worked.** The square of the live trace functions as a positive weight for the conormal. Tangential mollification makes its use legitimate with a controlled cost, and the analyticity step only needs a fixed positive fraction of one short interval.

**Scope.** These are deliberately conservative local rates. The edge estimate assumes the stated preceding-cell smallness and the correspondingly tiny spectral excess. It does not produce propagation at excess \(10^{-8}\).
