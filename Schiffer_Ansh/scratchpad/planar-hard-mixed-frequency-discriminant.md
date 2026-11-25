# Every planar hard component has a nontrivial one-wave frequency discriminant

Take a fixed bounded \(C^2\) soft/hard obstacle in the plane with connected exterior. Take one prescribed incident traveling plane wave for each test frequency. In any combination of labels, the derivative of the single complex column with respect to arbitrary admissible smooth normal motions is injective outside a locally finite set of positive frequencies. The exclusion is uniform at sufficiently small \(k>0\) over incident directions. On a compact positive frequency band, the number of excluded frequencies for a constant direction has a direction-uniform finite upper bound. This is infinitesimal identification for the fixed shape, not global identification of all possible obstacles. For a single boundary component injectivity already holds at every \(k>0\) by the separate outgoing stress identity at the end.

## 1. A \(C^2\)-valid component detector

Near any point on a hard wall use a conformal half-disk coordinate \(x=\phi(t+ib)\), with \(b>0\) the physical fluid. For fixed \(0<\beta<1\), these local charts can be taken \(C^{1,\beta}\) up to a smaller boundary interval with nonvanishing derivative, by localizing a smooth-sided Jordan domain and applying the Kellogg–Warschawski boundary theorem. Write \(\ell(t)=|\phi'(t)|>0\); arclength has \(ds=\ell\,dt\). In physical coordinates the solution on a \(C^2\) wall need not come with a uniform continuous tangential second derivative estimate from the usual \(C^{2,\beta}\) Schauder theorem. In the conformal coordinate \(f=U\circ\phi\) has homogeneous flat Neumann data and \(\Delta f=-k^2|\phi'|^2 f\). Evenly reflect both coefficient and solution. The coefficient is \(C^\beta\); interior elliptic estimates give \(C^{2,\beta}\) on smaller charts. The same estimates give analytic dependence in this local trace norm on positive \(k\) and incidence. This follows from the analytic physical solution in \(H^1\), the local equation and the bounded interior Poisson estimates, or coefficientwise on small complex parameter disks. The chart is fixed once the physical obstacle is chosen. [Warschawski on boundary differentiability of conformal maps](https://doi.org/10.1090/S0002-9939-1961-0131524-8)

For a real normal speed \(h\) in the kernel of the shape derivative, outgoing uniqueness gives on a hard wall the weak identity
\[
 (H f_t)'=-k^2\ell^2 H f,\qquad H=h/\ell.
\]
Here and below \(f\) restricts to the boundary and primes are \(t\)-derivatives. Thus \(H\operatorname{Im}(\bar f f_t)\) is constant around the component, with the same arclength-invariant value in oriented charts. If \(h\) is nonzero on an arc this constant cannot be zero: zero would make \(f\) have constant complex argument on a smaller nonzero subarc; a real combination would have zero Dirichlet trace and the native zero Neumann trace, contradicting the incident traveling phase at infinity. Therefore \(h,f,f_t\) are nowhere zero on that component. The derivative of \(H f_t\) is continuous and \(f_t\ne0\), hence \(H\) is \(C^1\) there. Taking the determinant \([u,v]=\operatorname{Im}(\bar u v)\) with \(f_t\) shows
\[
 J(t,k,d)=k^2\ell(t)^2[f,f_t]-[f_t,f_{tt}]\equiv0.                 \tag{1}
\]
On a soft component, the zero shape derivative always forces \(h\partial_\nu U=0\), hence \(h=0\) by density of nonzero conormals. It suffices to prove, on every hard component, that (1) has some nonzero sample at sufficiently small positive \(k\). The local discriminant is intrinsic for this purpose, since changing conformal boundary parameters multiplies it by a nonzero real weight; terms differentiating the real speed cancel inside the determinant.

**What worked.** Flattening conformally retains enough regularity with original \(C^2\) walls for a classical determinant. It avoids differentiating the arclength parametrization of a uniformly \(C^2\) conformal map, which has not been assumed.

## 2. The static logarithmic mode for a mixed array

Assume at least one soft and one hard component. Fix a circle \(S_L\) enclosing the whole obstacle, with positive empty collar. In \(\Omega=B_L\setminus D\) impose zero Dirichlet trace on soft components and natural homogeneous Neumann trace on hard ones. Let \(A_0\) denote the real form \(\int_\Omega \nabla u\cdot\nabla\bar v-\langle \Lambda_0 u,v\rangle_{S_L}\), where \(\Lambda_0\) has Fourier multiplier \(-|m|/L\), zero for \(m=0\). This is coercive on the whole trial \(H^1\) space by the soft boundary Poincaré inequality. Define the real static solutions \(h_0,h_1\) by their outer loads \(g_0(v)=\int_{S_L}\bar v\,ds\) and \(g_1(v)=2\int_{S_L}(d\cdot\nu)\bar v\,ds\). Write \(\langle u\rangle\) for the outer trace average. The \(h_i\) have homogeneous interior wall data. In particular they are harmonic and real-analytic in the interior and across a hard arc in conformal coordinates by even reflection.

On the nonconstant modes, for small \(kL\) the exact outgoing circular DtN corrections to \(\Lambda_0\) satisfy
\[
 d_1=kH_0^{(1)}(kL)/H_1^{(1)}(kL)=O(k^2|\log k|),\qquad
 d_m=\frac{k^2L}{2(m-1)-Ld_{m-1}}\quad(m\ge2).
\]
Thus they are uniformly \(O_L(k^2|\log k|)\), also for negative Fourier indices by symmetry. On the constant mode keep the full scalar
\[
 \delta=\frac{k H_0^{(1)\prime}(kL)}{H_0^{(1)}(kL)}
 \sim \frac{1}{L\{\log(kL/2)+\gamma_{\rm Euler}-i\pi/2\}} .
\]
In particular \(-\Re\delta\asymp|\log k|^{-1}\), and \(|\delta|=O(|\log k|^{-1})\). These estimates are direct from the fixed-order small-argument Bessel expansion and the exact order recurrence. Expanding the incident normal load at the outer circle, its constant term is \(-\delta\,g_0\); its linear plane-wave term is \(ik\,g_1\) because \(\Lambda_0(d\cdot x)=-d\cdot\nu\). The remaining dual norm is \(O_L(k^2|\log k|)\); the linear plane trace has zero mean since the circle is centered at the coordinate origin.

The actual variational operator is \(A_0-\delta\,\langle u\rangle g_0+O_L(k^2|\log k|)\), including the volume mass term. Invert the rank-one part exactly and the rest by small norm perturbation. For \(k\downarrow0\),
\[
 U=\alpha(k)h_0+ik h_1+E_k,\quad
 \alpha=\frac{-\delta+ik\delta\langle h_1\rangle}{1-\delta\langle h_0\rangle},
 \quad \|E_k\|_{H^1(\Omega)}=O(k^2|\log k|),\qquad
 \Re\alpha\sim-\Re\delta>0 .                                    \tag{2}
\]
This resums every pure inverse-logarithm power in just one spatial direction. A bounded finite expansion in \(1/\log k\) cannot be treated as an \(o(k)\) remainder. In a hard half-chart the even reflected error solves \(\Delta E_k=-k^2|\phi'|^2 U\). The uniform \(H^1\) norm of \(U\), local \(W^{2,p}\) estimates using the planar \(H^1\) embedding into all finite \(L^p\), and then Schauder on a smaller chart upgrade the error in (2) to \(O(k^2|\log k|)\) in the \(C^{2,\beta}\) trace and function norms (take any fixed slightly smaller \(\beta<1\) if needed).

Now (1) on every hard component satisfies, uniformly on smaller fixed charts,
\[
 J=-k\Re\alpha\,(h_{0,t}h_{1,tt}-h_{1,t}h_{0,tt})
     +o(k/|\log k|).                                               \tag{3}
\]
The term \(k^2\ell^2[f,f_t]\) and all products with \(E_k\) are of smaller order. On a hard component \(h_{0,t}\) cannot vanish identically on an arc: Neumann data would give that \(h_0\) is constant throughout the connected fluid, a contradiction to its soft trace and nonzero outer load. If the bracket in (3) vanished identically, on a nonempty open arc with \(h_{0,t}\ne0\) the quotient \(h_{1,t}/h_{0,t}\) would be constant. Then \(h_1-c h_0\) would have a constant value and zero Neumann data on that arc, so would be constant everywhere. The common soft zero trace makes this constant zero; the two independent outer loads \(1,2d\cdot\nu\) rule that out. Thus the static determinant is nonzero somewhere on *every* hard component for *every* direction \(d\). No symmetry, connectedness of the obstacle itself, or relative placement assumption enters.

**What worked.** A soft component gives static coercivity. Keeping the outer constant mode as an exact rank-one perturbation isolates a second independent harmonic field driven by the first angular load. The bracket measures their independence locally on each hard component. **Limit.** This argument requires a soft component; the all-hard static operator has a constant kernel and has different leading physics.

## 3. All-hard arrays and the two simple static extrema

Suppose every boundary component is hard. Write \(g_{\rm st}\) for the exterior harmonic potential with homogeneous Neumann walls and \(g_{\rm st}(x)=d\cdot x+O(1/|x|)\) at infinity. Its harmonic conjugate exists globally in the exterior: periods are fluxes, and the Neumann flux on each individual component is zero. The conjugate is a constant on each wall, possibly a different one on each component. On the compactified exterior take its bordered Riemann surface and Schottky double. The complex differential \(d(g_{\rm st}+i\widetilde g_{\rm st})\) extends across every boundary by Schwarz reflection in the local conformal half-charts just described. The individual additive conjugate constants disappear from the differential. If there are \(m\) boundary components, the orientable double has genus \(m-1\), by Euler characteristic. The only poles of the differential are the physical infinity and its mirror, both of order two and with nonzero leading coefficient from the unit uniform flow. The divisor degree \(2(m-1)-2\) for a meromorphic one-form therefore gives exactly \(2m\) zeros counted with multiplicity. Each boundary trace of \(g_{\rm st}\) is nonconstant, since otherwise it would have constant Cauchy data on a wall arc. It has a distinct maximum and minimum; by the real reflection these are differential zeros. All \(2m\) zeros are thus simple, two on each boundary, with none inside either sheet. In particular \(p=(g_{\rm st}\circ\phi)_t\) has a simple zero in the intrinsic conformal coordinate at each extremum. Even in physical arclength this yields \(p_s^{\rm phys}=\partial_s g_{\rm st}=c(s-s_0)+o(|s-s_0|)\), \(c\ne0\), since \(ds/dt=\ell>0\) is continuous.

For completeness use a physical outgoing single layer with density \(\mu_k\). The exterior static Neumann normal operator on the full boundary is invertible on continuous densities. Its jump term is a nonzero multiple of the identity plus the compact double-layer adjoint: in two dimensions a \(C^2\) curve makes its static on-wall kernel continuous including the diagonal, with diagonal limit given by curvature. For a zero-kernel density the total charge vanishes by Gauss flux on the exterior annulus, because the far static growth is its logarithmic charge. The layer then decays, the zero-flux exterior energy gives zero exterior field, interior Dirichlet uniqueness gives zero in the solids, and the normal jump gives zero density. The small Helmholtz normal operator differs by \(O(k^2(1+|\log k|))\) since the constant logarithmic term in the kernel differentiates to zero. Expansion of the incident Neumann data gives
\[
 \mu_k=ik\mu_1+k^2\mu_2+O(k^3(1+|\log k|)),
\]
with real \(\mu_1,\mu_2\), and the linear incident field has zero integrated flux so \(\int\mu_1=0\). On a bounded exterior neighborhood of every wall, the layer itself has the expansion \(S_k=S_0+C(k)\int+O(k^2(1+|\log k|))\) as continuous-density to uniform-potential operators, with spatially constant \(C(k)=O(1+|\log k|)\). Thus after absorbing that constant,
\[
 U=1+ikg_{\rm st}+k^2 b+C_k+E_k,\qquad
 C_k=k^2 C(k)\!\int\mu_2,\qquad
 E_k=O(k^3(1+|\log k|)^2)
\]
uniformly on compact collars. Here \(b=-(d\cdot x)^2/2+S_0\mu_2\) is real, solves \(\Delta b=-1\), and has homogeneous Neumann trace. The analogous static formula for \(g_{\rm st}\) is \(d\cdot x+S_0\mu_1\). In a hard conformal half-chart the even error obeys \(\Delta E_k=-k^2|\phi'|^2(U-1)\). From the small uniform field bound, interior estimates first give \(U-1=O(k)\) in \(C^\beta\) and then \(E_k=O(k^3(1+|\log k|)^2)\) in \(C^{2,\beta}\) on the smaller chart. In particular \(q=(b\circ\phi)_t\) is genuinely \(C^1\) there. The argument uses no pointwise assertion of a globally bounded physical-coordinate Hessian on a \(C^2\) wall. [Earlier Neumann layer expansion audit](ellipse-remainder-audit.md)

At the hard-wall trace in these coordinates,
\[
 k^{-3}J\longrightarrow \ell^2 p+p q'-q p'.                         \tag{4}
\]
In particular \([f_t,f_{tt}]/k^3\to q p'-p q'\), which fixes both derivative signs. Spatially constant \(C_k=O(k^2|\log k|)\) has no effect on this limit. If (4) vanished identically near a simple root \(t_0\) of \(p\), evaluating at the root would give \(q(t_0)=0\). On one punctured side,
\[
                (q/p)'=-\ell^2/p .
\]
The left primitive \(q/p\) stays bounded because \(q\in C^1,\ q(t_0)=0\) and \(p\) has a simple zero. The integral of the right side diverges logarithmically since \(\ell(t_0)>0\). This contradiction yields a nonzero sample on every component. [Spheroid-audit proposal, checked independently here](ellipse-remainder-audit.md)

**What worked.** The meromorphic differential counts all static stagnation points simultaneously. The logarithmic contradiction near its simple boundary roots survives at the stated wall regularity after working in a conformal coordinate. **Limit.** The static double applies to real Neumann potential flow. It gives injectivity off a locally finite frequency set; it does not remove possible positive-frequency exceptional arrays with several components.

## 4. Frequency consequences and two exact static controls

On a given hard component cover its wall with finitely many oriented conformal charts and choose a fixed smooth positive partition there. Integrate the square of each corresponding local \(J\) with nonnegative fixed weights and sum, choosing chart supports compact relative to their domains. This gives a real-analytic scalar \(D_i(k,d)\) on \(k>0,d\in S^1\) whose zero set is precisely \(J\equiv0\) on that component. The partition can be chosen smooth in the intrinsic double. Nonzero weights and compact charts suffice; analyticity is in the parameters only. Both expansions in §§2–3 are uniform in \(d\) on the compact unit circle, and their leading coefficient depends continuously on \(d\) in every indicated norm. Since this coefficient is not identically zero for any \(d\), the positive square integral of it has a positive uniform minimum. Thus for sufficiently small \(k\) all the finitely many \(D_i\) are positive for all incident directions. For each fixed \(d\), or each globally prescribed real-analytic \(d=d(k)\) on \(k>0\), the \(D_i(k,d(k))\) are nonidentically zero real analytic functions. Their union of zero sets is locally finite and (1) excludes every nontrivial wall velocity at all other \(k\). On compact positive bands the two-parameter restricted zero set is subanalytic on finitely many charts. Finite fibers over the compact direction parameter have a uniform finite cardinality bound by finite analytic stratification or definable uniform finiteness.

For a single connected planar obstacle with a hard wall the full conclusion actually holds at every \(k>0\). Take a real \(a\perp d\), \(a\ne0\); \(v=a\cdot\nabla U\) is outgoing with nonzero far amplitude \(ik(a\cdot\omega)F\). Green's imaginary flux across a large circle is positive. In physical arclength the individual hard-boundary density is \((a\cdot\tau)(a\cdot\nu)j_H\) where \(j_H=J/\ell^3\) wherever classical physical arclength derivatives exist, by the Neumann condition and the Helmholtz equation. Thus a zero \(J\) identically on the only hard component contradicts net radiating flux. At the original \(C^2\) regularity one can pass to the boundary through the conformal half-charts: \(f_t,f_{tt}\) have continuous traces, \(\phi'\) is nonvanishing and \(C^\beta\); the problematic derivative of the real arclength factor multiplies \(f_t\) and drops out of the imaginary pairing. For a detailed \(C^2\) weak derivation see below. A single soft component already has injective shape derivative at all frequencies by its conormal trace. With several hard components the positive flux only tests their sum. [Outgoing directional pressure identity](soft-similarity-frequency-audit.md)

Here are two independent physical static checks. For a single hard disk of radius \(a\), incident direction \(e_1\), use \(\theta\) and \(\ell=a\). The static boundary traces are \(g_{\rm st}=2a\cos\theta\) and \(b=-(a^2/2)\cos2\theta+\mathrm{constant}\). The latter follows from the quadratic incident and a decaying second angular mode with zero total Neumann data; the radial term has a logarithmic correction. The limiting quantity (4) is exactly \(-2a^3\sin\theta\cos2\theta\), with a nonzero sample \(2a^3\) at \(\pi/2\).

For a genuinely mixed pair use bipolar coordinates
\[
 x=\sinh\tau/(\cosh\tau-\cos\theta),\qquad
 y=\sin\theta/(\cosh\tau-\cos\theta).
\]
Use the soft disk to the left of \(\tau=-\log2\), the hard disk to the right of \(\tau=\log2\), and a vertical incident direction. The fluid is the intervening periodic strip, with \((0,0)\) its point at infinity. Let \(H_0\) be the mixed harmonic function with pole \(-\log\sqrt{\tau^2+\theta^2}\) at that point. Its strip right-wall trace is
\[
 H_0(\log2,\theta)=\log2+2\sum_{m\ge1}c_m\cos(m\theta),\qquad
 c_m=\frac{\sinh(m\log2)}{m\cosh(2m\log2)} .
\]
Indeed each Fourier coefficient of \(-\Delta H_0=2\pi\delta_{(0,0)}\) solves the 1D equation \((-d^2/d\tau^2+m^2)u_m=\delta_0\) with left Dirichlet and right Neumann conditions. The cosine trace for \(m\ge1\) follows from the elementary Green function with these mixed endpoints. The vertical static dipole \(H_1=-2\partial_\theta H_0\) retains both conditions and has physical leading growth \(y\) at infinity, since \(y=2\theta/(\tau^2+\theta^2)+O(1)\). Thus \(H_0,H_1\) are, respectively, the logarithmic and vertical static fields in (2), up to normalization of the first and addition of a multiple of that first field to the second, which leaves determinant nonvanishing unchanged. Equivalently extend the two static disk-truncation solutions by logarithm plus decaying angular modes or by the given dipole plus bounded modes; scattered differences with zero soft/Neumann data and bounded far limit vanish by the two-dimensional energy identity. At \(\theta=0\), \(H'_0=0\) and \(H_1'=-2H_0''\), so (3)'s static bracket is
\[
       2(H_0'')^2>2(12/17)^2=288/289 .
\]
Here \(c_1=6/17\), all other coefficients are positive, and the tail in \(|H_0''|\) after \(M\) terms is bounded by \(2(M+2)2^{-M}\). [Rational two-disk check](planar-hard-mixed-static-check.py)

**What worked.** The mixed two-disk computation checks the determinant on an actual hard wall, with a finite, signed margin independent of any conformal conversion. **Limit.** The small-frequency samples diagnose the fixed-shape discriminants. Their continuation yields no quantitative universal spacing or location for the possible exceptional \(k\)'s.

## 5. Phase-lift condition in all dimensions

A separate exact local result works on a hard boundary component \(\Gamma\) in any dimension at any frequency. Let \(h\) be an admissible \(C^1\) real normal velocity in the shape kernel and \(f=U|_\Gamma\). Its equation is
\[
 \operatorname{div}_{\Gamma}(h\nabla_\Gamma f)+k^2 h f=0,\qquad
 \operatorname{div}_{\Gamma}(hJ_f)=0,\quad J_f=\operatorname{Im}(\bar f\nabla_\Gamma f).
\]
For each connected component of \(\{h\ne0,\ f\ne0\}\) the phase \(f/|f|\) must have a loop of nonzero winding. Otherwise it has a single-valued real argument \(\theta\) on that component. Test the conservation equation there with a bounded real truncation \(\theta_N=\max(-N,\min(\theta,N))\), cut off in the bands \(\epsilon<|h|<2\epsilon\) and \(\epsilon<|f|<2\epsilon\), extended by zero off the component. Multiply by the fixed sign of \(h\) there. With the usual locally Lipschitz cutoffs these are admissible weak tests by approximation. The cutoff terms tend to zero by dominated convergence: on the first band \(|h|/\epsilon\le2\); on the second band \(|J_f|\le|f||\nabla f|\), so \(|J_f|/\epsilon\le2|\nabla f|\). The bounded trace gradients and \(C^1\) velocity on the compact wall make the majorants integrable. On the remaining main term, Fatou gives
\(\int |h||f|^2|\nabla\theta|^2{\bf1}_{|\theta|<N}=0\). Let \(N\) grow. Hence \(f\) would have constant phase on an open wall patch with \(h\ne0\), contradicting zero Neumann data and traveling incidence by Cauchy uniqueness. Since \(f\) cannot vanish identically on an active open patch, this gives an obstruction to any nontrivial velocity. In particular if each component of \(\{f\ne0\}\) on each hard wall has a phase lift, the full shape derivative is injective. Even with winding elsewhere, velocities supported in a nonvanishing simply connected phase neighborhood are visible.

There is also a deterministic half-plane test. Multiplication of the first weak equation by a smooth approximation to \(\operatorname{sign}h\) yields the equation with \(|h|\) replacing \(h\); the additional term is supported in \(|h|\lesssim\epsilon\) and is bounded there after using its factor \(|h|\). The same proof localizes to a chosen connected component of \(\{h\ne0\}\) by cutting off near \(h=0\). Testing there by a function tending to one gives \(\int |h| f=0\). The trace on a signed active component therefore cannot lie in an open complex half-plane with boundary through the origin. The phase-lift obstruction also covers sets whose trace crosses every such half-plane.

**What worked.** Conservation of the boundary phase current localizes to the velocity's active set even with zeros of the complex trace and no uniform lower bound for its modulus. **Limit.** A nonzero winding somewhere on the wall is only a necessary condition for invisibility, not sufficient.

For the \(C^2\) flux passage used in §4, take the intrinsic fluid conformal coordinate \(b>0\) and let \(T=\phi_t/\ell_b,\ N=\phi_b/\ell_b,\ \ell_b=|\phi'(t+ib)|\), with \(N\) pointing into the fluid at the wall. Put \(A=(a\cdot T)/\ell_b,\ B=(a\cdot N)/\ell_b\), so \(v=A f_t+B f_b\). We have \(f_b=O(b),\ f_{tb}(t,0)=0,\ f_{bb}(t,0)=-f_{tt}(t,0)-k^2\ell^2 f(t,0)\). Interior holomorphic differentiation of \(C^\beta\) boundary-controlled \(\phi'\) gives \(|\nabla A|+|\nabla B|=O(b^{\beta-1})\) on smaller charts; choose \(\beta>1/2\). Thus \(v\) is locally \(H^1\) up to the wall, and inside \(\operatorname{Im}(\bar v v_b)\) the potentially divergent \(A A_b|f_t|^2\) is real. Every other differentiated-frame term contains a factor \(f_b\) and is \(O(b^\beta)\). Passing to the limit leaves precisely \(A B J\). The conformal arc factor cancels the physical normal differentiation factor on each parallel \(b\)-line, and \(ABJ\,dt=(a\cdot T)(a\cdot N)J\,ds/\ell^3\) at the wall. A smooth local partition and Green's identity inside each chart identify this limit with the actual weak flux; the terms containing the partition gradient are integrable and cancel after summation. This justifies (1)'s use in the connected all-frequency pressure test without assuming a \(C^{2,\beta}\) physical wall.
