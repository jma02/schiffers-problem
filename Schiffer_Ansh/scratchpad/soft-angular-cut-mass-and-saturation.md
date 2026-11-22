# Measured phase tests for hidden Dirichlet chambers

Take a single incident traveling plane wave at wavenumber \(k>0\). Suppose a proposed bounded hidden fluid chamber \(C\) carries the continued complex field \(U=a+ib\), with zero Dirichlet trace on its whole boundary. Extend by zero to an enclosing Lipschitz set \(B\). Write \(\rho=|U|\), \(\theta=\arg U\) modulo \(2\pi\), \(J=a\nabla b-b\nabla a\), and \(M=\int_C\rho^2\). The starting identities are
\[
 \theta_\#(\rho^2|\nabla\theta|^2 dx)=T\,d\theta/(2\pi),\qquad
 \int_C|\nabla\rho|^2=k^2M-T,\qquad
 Q_{k^2,C}(v_f,v_g)=T c(f,g),
\]
where \(v_f=\rho f(\theta)\) and \(c(f,g)=(2\pi)^{-1}\int_0^{2\pi}(f'g'-fg)\). These formulas follow by testing the current and modulus equations with periodic functions. The globally Lipschitz homogeneous functions \(v_f(U)\) vanish at \(U=0\). Cutting off where \(0<\rho<2\epsilon\) costs \(O(\int_{\{0<\rho<2\epsilon\}}|\nabla U|^2)\), tending to zero even with vortices and an irregular zero frontier. See [angular phase trials](soft-phase-trial-index.md), §2. All DtN parameters below are squared wavenumbers. All pairings involving real functions use the real energy form.

## 1. A single measured cut forces phase kinetic energy

Let an oriented measured interface \(\Sigma\) divide \(C\) into two pieces, with the chosen normal pointing out of the plus piece. For pieces touching the wall all other boundaries are Dirichlet. Piecewise Lipschitz test domains suffice; the zero-extension cutoff also allows intersection with an irregular zero frontier when \(\Sigma\) divides the known surrounding box. Push the signed flux across \(\Sigma\) onto the phase circle,
\[
 \lambda=\theta_\#(J\cdot\nu\,dS),\qquad \lambda(\mathbb S^1)=0.
\]
Use the zero extension or the proposed chamber portion on the interface. The two nonnegative angular kinetic measures \(\mu_\pm\) obey \(\int P' d\mu_\pm=\pm\int P\,d\lambda\) for every smooth periodic \(P\). Consequently they have BV densities, with distributional derivatives \(\mp\lambda\). Let \(L\) be the centered periodic BV primitive of \(\lambda\). Then \(\mu_\pm=(t_\pm/(2\pi)\mp L)d\theta\), \(t_++t_-=T\). Nonnegativity on both sides gives
\[
 T\ \ge\ 2\pi\,\operatorname{ess\,osc}L
     =2\pi\sup_I\left|\int_{\Sigma\cap\{\theta\in I\}}J\cdot\nu\,dS\right|.
\]
Intervals can be taken to have non-atomic endpoints. The bound is the exact minimum among abstract pairs of nonnegative measures satisfying the two derivative equations. For a cut network one instead adds, cell by cell, the constants needed to offset the minimum of each cell's centered angular density.

On a collective exterior with measured nonzero outer trace over \(S\), the total angular measure is \((T/(2\pi)+P_S)d\theta\), where \(P_S\) is the centered BV primitive of \(-\theta_\#(J\cdot\nu_S\,dS)\). A known free subregion \(E\) has kinetic density \(m_E\) and gives \(T\ge2\pi\,\operatorname{ess\,sup}(m_E-P_S)\) by domination. This remains meaningful if the density is reconstructed as a measure without a phase coordinate chart.

**What worked.** A nonuniform distribution of signed cut flux imposes a quantitative angular energy on the entire hidden chamber even when its total flux is zero. **What stopped.** The primitive on one side alone has a free additive constant, and the cut data must belong to the proposed chamber or be masked to it.

## 2. Mass from the trace of a planar Jordan curve

In the plane let a measured smooth Jordan curve \(\Gamma\) lie in \(C\), and define
\[
 D_\Gamma(t)=\int_0^\infty |\operatorname{wind}(U(\Gamma),r e^{it})|r\,dr.
\]
Take \(U\) smooth near \(\Gamma\). The zero extension is continuous and in \(H^1_0(B)\). For its Jordan interior and exterior, Stokes' formula with an arbitrary smooth compactly supported test function \(H\) on the target gives opposite signs of
\(\int_{\mathbb C}H(w)\operatorname{wind}(U(\Gamma),w)\,dw\) for the signed integrals of \(H(U)\det DU\). One can justify Stokes by smoothing the zero extension away from a collar of \(\Gamma\), keeping the trace fixed; strong \(H^1\) convergence gives \(L^1\) convergence of the Jacobian. The formula on the smooth trace follows from the planar winding-number form of Green's theorem; equivalently the two signed pushforward Jacobian measures have the indicated density. Their total variations are dominated by the pushforwards of the absolute Jacobians. For any nonnegative bounded angular weight \(h\),
\[
 2\int h(t)D_\Gamma(t)\,dt\ \le \int_C h(\theta)|\det DU|\,dx
 \ \le \sqrt{T/(2\pi)}\,\|h\|_2\sqrt{k^2M-T}.
\]
The last step uses \(|\det DU|\le |\nabla\rho|\rho|\nabla\theta|\). Dualizing nonnegative \(h\) yields
\[
 T(k^2M-T)\ge 8\pi\|D_\Gamma\|_2^2,\qquad
 k^2M\ge4\sqrt{2\pi}\|D_\Gamma\|_2 .
\]
The zero extension automatically counts hidden holes. The Dirichlet trace on \(\Gamma\) is sufficient. If a measured region \(E\) is known to be included, subtracting its measured mass gives a lower bound on \(M_{C\setminus E}\).

In dimensions \(n\ge2\) a signed version uses any smooth closed \((n-2)\)-form \(\xi\) of pointwise comass at most one on the box and any oriented separating measured hypersurface \(\Sigma\). Put
\[
 \beta(h)=\tfrac12\int_\Sigma h(\theta)(a\,db-b\,da)\wedge\xi .
\]
The derivative of the one-form before wedging with \(\xi\) is \(h(\theta)da\wedge db\), with the factor \(1/2\) included. The cutoff at zeros has vanishing error as above. By Stokes on the two sides and the bound \(|da\wedge db\wedge\xi|\le|\nabla\rho|\rho|\nabla\theta|\), \(2|\beta(h)|\le\sqrt{T/(2\pi)}\|h\|_2\sqrt{k^2M-T}\). The functional has an \(L^2\) density, whose squared norm obeys the same bound as \(D_\Gamma\). The planar absolute winding can be stronger because its test weights can change sign with target radius.

**What worked.** An interface can force energy and mass solely from the winding and size of its measured image. **What stopped.** The winding bound is zero when the trace retraces an arc exactly. It requires a curve or interface inside the proposed chamber, which may be unavailable from measurements in the exterior without continuation.

## 3. Strictly subcritical cells in a globally supercritical box

Suppose known Lipschitz cells \(G_i\) partition \(B\) along finitely many interfaces. Their geometry is arbitrary. For \(\sigma<\min_i\lambda_1^D(G_i)\), denote by \(D_\sigma(f,g)\) the sum of the regular interior DtN pairings for the measured traces \(v_f,v_g\) on the cell interfaces and zero on \(\partial B\). Under the chamber hypothesis these traces are those of the zero extension of \(U|_C\); they include an indicator of the proposed chamber wherever a cut passes through multiple fluid regions. Require compatible \(H^{1/2}\) traces on whole cell boundaries. These requirements hold when supplied by an \(H^1\) candidate continuation. For any smooth real periodic \(f\), minimization of \(Q_{\sigma,G_i}\) among competitors with fixed trace gives
\[
 D_\sigma(f,f)+(\sigma-k^2)\int_C\rho^2 f(\theta)^2\,dx
 \ \le\ T c(f,f).                                      \tag{1}
\]
Indeed, subtract the unique cell Helmholtz lift and use the coercivity of \(Q_{\sigma,G_i}\) on the zero-trace remainder. The polarized inequality holds as a quadratic form.

If \(\min_i\lambda_1^D(G_i)>k^2\), then at \(\sigma=k^2\), every finite Gram matrix \(T c-D_{k^2}\) must be positive semidefinite for the *same* \(T\). In particular
\[
 T\le -D_{k^2}(1,1),\qquad
 T\ge D_{k^2}(f,f)/c(f,f)\quad(c(f,f)>0).
\]
For \(k^2<\sigma<\min_i\lambda_1^D(G_i)\), summing (1) for the two quadratures gives
\[
 M\ \le\ -\frac{D_\sigma(\cos,\cos)+D_\sigma(\sin,\sin)}{\sigma-k^2}.
\]
The modulus alone yields \(T+(\sigma-k^2)M\le-D_\sigma(1,1)\). These upper bounds can be compared with the independently measured lower estimates in §§1–2. Only the complex Dirichlet trace on the interfaces is needed for (1) or the winding test. Knowing the normal trace also permits the signed-flux test and a separate mass upper on each cell,
\[
 (\sigma-k^2)M_{C\cap G_i}\le
 \Re\int_{\partial G_i}\bar U\,\partial_{\nu_i}U
   -\Re\langle U,\Lambda_{i,\sigma}U\rangle .
\]
In the integral use the continued physical Cauchy data on the cut portions of the proposed chamber and zero flux on the other portions.

The number of subfrequency modes of \(B\) can be arbitrarily large with just two subcritical cells. For instance \(B=(0,L)^{n-1}\times(0,H)\), \(\pi/k<H<2\pi/k\), has arbitrarily many first-vertical-mode Dirichlet eigenvalues below \(k^2\) as \(L\) increases. Its halves cut horizontally each have first eigenvalue at least \(4\pi^2/H^2>k^2\). This example certifies the spectral scope of (1); a physical trace must still give an inconsistent inequality to exclude a particular chamber.

**What worked.** Local coercivity turns the angular identity into an upper bound for its otherwise undetermined constant. This applies at arbitrarily high global index. **What stopped.** Supercritical cells permit unconstrained negative energies in the minimization. Interface data do not automatically specify the assignment of each of their nonzero portions to the proposed hidden chamber.

## 4. A rectangular test with physical traces at arbitrarily high spectral index

Let \(A=\prod_{j=1}^{n-1}(0,L_j)\), \(A_e=\prod_j(-e,L_j+e)\), \(B=A_e\times(-t-h,t+h)\). Choose
\[
 0<2t<\pi/k,\qquad 0<h<\pi/k,\qquad 0<e<\pi/(2k).
\]
Write \(\Gamma=\partial(A\times(-t,t))\). A proposed hidden Dirichlet chamber \(C\subset B\) is assumed to contain this connected measuring surface. It can have arbitrary holes on either side. Its restriction to \(\Gamma\) is the continued measured field. Put \(r_\pm(y)=|U(y,\pm t)|\). Then
\[
 T\le k\{\tan(kt)-\cot(kh)\}\int_A(r_+^2+r_-^2)\,dy.                 \tag{2}
\]
Indeed, \(-T=Q_{k^2}(\rho)\). On a vertical line above \(A\), discard the nonnegative horizontal gradient, then minimize on the three intervals determined by the two traces \(r_\pm\). The outer intervals each contribute \(k\cot(kh)r_\pm^2\). On the middle interval the exact energy is
\[
 k\frac{\cos(2kt)(r_+^2+r_-^2)-2r_+r_-}{\sin(2kt)}
 \ge -k\tan(kt)(r_+^2+r_-^2).
\]
These minima follow from the sine interpolant and the strict Dirichlet gap on each interval. On the horizontal rim partition points by their *first* coordinate outside the range \((0,L_j)\), and by its sign. With all other coordinates fixed in such a piece, this coordinate lies on an interval of length \(e\) with the outer trace zero. The one-sided Dirichlet Poincaré constant is \(\pi^2/(4e^2)>k^2\), regardless of other boundary values. Thus all rim pieces have nonnegative energy. This proves (2) for the zero-extended modulus with no regularity requirement on its nodal set.

For \(kt=\pi/6\) and \(kh=\pi/2\), a vertical incident plane \(e^{ikz}\) on \(\Gamma\) would give \(T\le 2k|A|/\sqrt3\). Yet its current \(J=k e_n\) puts positive phase flux \(k|A|\) on the top at phase \(+\pi/6\) and the opposite flux at phase \(-\pi/6\), with zero lateral flux. The lower bound in §1 gives \(T\ge 2\pi k|A|\). Both inequalities cannot hold.

This is a robust test for physical one-wave scattering. Use the fixed phase arc \(I=(\pi/12,\pi/4)\); on \(\Gamma\), a sufficiently small uniform perturbation of the plane trace keeps every top point in the arc and every bottom point outside it. A sufficiently small \(C^1\) perturbation also bounds the unsigned lateral flux error by a constant times its area and keeps the top flux arbitrarily close to \(k|A|\). For \(L_j=L\ge L_0>0\), the lateral-area to \(|A|\) ratio is \(4t(n-1)/L\), bounded independently of horizontal size. A true sufficiently small smooth soft ball at the center of the wafer has its incident total field approach \(e^{ikz}\) in \(C^1\) uniformly over all these ports: the top and bottom are at distance at least \(t\), and the lateral walls at least \(L_0/2\) from the center. For instance fix the centers of the expanding boxes at the origin, and use the ordinary small-ball spherical expansion away from that fixed ball, with far-field decay uniform in the radius of observation (logarithmic smallness in dimension two). Alternatively, fix *any* actual bounded physical obstacle, then translate a box of each desired size far enough that the whole port is arbitrarily close to the incident wave in \(C^1\), by the outgoing far expansion. This latter argument needs no small-volume theorem. In either example the tests reject a chamber having the specified location and port, with growing sidelength giving arbitrarily many box eigenvalues below \(k^2\). The first example allows a true scatterer inside the wafer itself.

**What worked.** A phase-resolved signed flux on a closed measured surface and a one-dimensional modulus energy estimate give opposite strict bounds despite an arbitrarily large global mode budget. **What stopped.** The calculation excludes chambers containing the specified port within the specified thin vertical height. It cannot expose separate chambers outside the port or infer that a rival must create this particular chamber.

## 5. Saturation of the collective-exterior index fixes an upper angular budget

There is a second case where upper control is available without cutting a hidden chamber. Take the [collective exterior and outer measuring surface](soft-phase-trial-index.md), §2. Assume the enclosing \(B\) is off Dirichlet resonance, the outer \(S\) has nonzero measured \(U\), and \(\Omega\) is the portion of the collective exterior in \(B\). Set \(w_f=v_f-p_f\), where \(v_f\) is extended by zero off \(\Omega\) and \(p_f\) is the regular whole-box Helmholtz lift of its trace on \(S\). The earlier measured identity is
\[
 Q(w_f,w_g)=H(f,g)+T_\Omega c(f,g).
\]
Here \(H\) consists of the measured outer flux and modulus boundary terms minus the DtN pairing, and \(T_\Omega\) is the unrestricted angular kinetic integral over \(\Omega\). Every \(w_f\) is energy-orthogonal to all Dirichlet trials in a room disjoint from \(\Omega\).

A known open patch \(E\subset\Omega\) supplies \(N_<(E)\) strictly subfrequency eigenfunctions extended by zero. It is enough to know a finite negative trial space there. These localized trials are orthogonal to \(w_{\cos},w_{\sin}\), because the measured quadratures and the two regular lifts each solve Helmholtz in \(E\). Adjoin the negative eigenspace of their measured two-dimensional Gram. Denote the resulting negative block by \(A\), its size by \(q\), and its basis by \(X_i\). The couplings \(s_f=(Q(X_i,w_f))_i\) are entirely known: localized trials use integrals in \(E\), with the regular lift term zero, and quadrature couplings use \(c(\cos,f)=c(\sin,f)=0\).

Let conjectured hidden rooms carry a total \(\ell\) nonpositive Dirichlet modes; even the lower estimate of three per connected room suffices. If \(q+\ell>N_<(B)\) the index already excludes them. If \(q+\ell=N_<(B)\), then for *every* real angular \(f\),
\[
 \widetilde H(f,f)+T_\Omega c(f,f)\ge0,\qquad
 \widetilde H(f,g)=H(f,g)-s_f^\top A^{-1}s_g.                      \tag{3}
\]
If (3) failed, subtract the \(A\)-projection from \(w_f\). The remaining negative direction, the \(q\)-dimensional block, and the disjoint rooms' nonpositive directions would be a nonpositive space of dimension greater than \(N_<(B)\). Negative definiteness on the first two blocks ensures their independence from the room block. Because \(B\) is nonresonant, its maximal nonpositive dimension equals its strictly negative index. This proves (3). In particular
\[
            0\le T_\Omega\le\widetilde H(1,1).
\]
Combined with any positive Fourier mode this is a scalar feasibility test. The lower local angular estimate of §1 can also be used. The measurable patch's coupling to a general \(f\) need not vanish; the Schur term keeps it.

### A six-mode physical instance

Take \(k=1\), incident direction \(d=e_5\) in dimension five. Let \(R_*\) be the first positive root of \(J_{5/2}\). Just to the right, the ball \(B_R\) has exactly six strictly subfrequency modes, the radial ground state and its first five dipoles. Strict increase in angular order for the radial problem and interlacing of \(J_{3/2},J_{5/2}\) put all remaining modes above the pole. Fix an annulus \(E=\{b<|x|<R_E\}\) with \(R_E<R_*\) close and \(b>0\) sufficiently small. Its ground eigenvalue is below one by a cutoff of the ball ground state at the small hole (vanishing point capacity), and monotonicity with the full \(B_{R_E}\) puts its second eigenvalue above one. Assume \(E\) is a measured clear patch shared by the candidates. One can impose the a priori central enclosure \(\bar B_b\) on them.

Place two actual soft balls of radius \(\epsilon\) at fixed \(y_1=s e_1\), \(y_2=s(e_2+e_5)\) with small \(2s<b\), \(\sin s\ne0\). At \(R_*\) the incident dipole is zero. The total degree-one trace vector there has leading term
\[
 C_*\epsilon^3\sum_j e^{i d\cdot y_j}
           J_{5/2}(|y_j|)|y_j|^{-5/2} y_j + O(\epsilon^4),
 \qquad C_*\ne0 .
\]
For detail, expand on a single 5D sphere in regular modes \(r^{-3/2}J_{\ell+3/2}(r)\) and outgoing \(r^{-3/2}H_{\ell+3/2}^{(1)}(r)\). Their boundary coefficient ratio is \(O(\epsilon^{2\ell+3})\), with a nonzero leading monopole multiple of \(\epsilon^3\); on fixed separated shells the series and each fixed derivative converge absolutely, by the factorial Bessel bounds. Equivalently rescale the single-layer equation on each fixed unit sphere: its self block after factoring the Newtonian scaling is the invertible Newtonian single layer plus \(O(\epsilon^2)\); the other block is \(O(\epsilon^3)\) for fixed separated sites. The smooth incident boundary datum is \(e^{i d\cdot y_j}+O(\epsilon)\), so the scattered trace on a fixed remote sphere is a common nonzero multiple of \(\epsilon^3\sum e^{i d\cdot y_j}\Phi_1(x-y_j)+O(\epsilon^4)\). The degree-one addition formula gives the displayed vector, including the same nonvanishing outgoing radial factor at \(R_*\). The real and imaginary projected physical vectors have limiting real span \(\operatorname{span}(y_1,y_2)\) after removing their common small scale, since the phases \(1,e^{is}\) are real-linearly independent. This plane excludes \(e_5\).

For the angular trial \(f=\sin(2\theta)\), its incident-only dipole is a nonzero multiple of \(e_5\), since \(J_{5/2}(2R_*)\ne0\). To verify the last claim, a positive zero \(r\) obeys \((3-r^2)\sin r-3r\cos r=0\). The first root is greater than \(\sqrt3\) (for example by order monotonicity from \(J_{1/2}\) whose first root is \(\pi\)), so substitution of \(\tan r=3r/(3-r^2)\) into the doubled version with the denominator cleared gives \(3r^4=0\) if \(2r\) is a root. Thus it is not one. For fixed small \(\epsilon\), the three physical traces still have independent real dipole vectors and the trace \(U\) is nonzero on a collar of the sphere.

For \(R\downarrow R_*\) from above, \(H(f,g)\) equals \(-c_*(R-R_*)^{-1}\langle v_f^*,v_g^*\rangle+O(1)\), \(c_*>0\), with \(v_f^*\) now denoting the dipole projection of the boundary trace \(\rho f(\theta)\) at \(R_*\). This is the ordinary positive DtN pole, and the remaining measured flux terms stay bounded. For all functions used here their traces vary smoothly with \(R\) since \(U\ne0\) on the collar. The two quadrature deficit eigenvalues are negative. After their Schur projection the same expansion holds with \(v_f^*\) replaced by its orthogonal projection away from the two quadrature vectors; this follows by inverting their strictly positive residue Gram on its two-dimensional coefficient space. Eliminating the \(R\)-independent negative trial in \(E\) changes only bounded terms. The couplings \(Q(X_E,w_f)=Q_E(X_E,v_f)\) are independent of \(R\).

A hidden room has at least three nonpositive modes, so \(3+1+2=6\) saturates the count. Equation (3) with the constant angular function bounds \(T_\Omega\le O(1)\), since the remaining singular coefficient of \(\widetilde H(1,1)\) is nonpositive. But \(\widetilde H(f,f)\to-\infty\) for the second harmonic, while \(c(f,f)=3/2\). This contradicts (3) at every sufficiently close right-hand nonresonant radius. This example tests the new positive-angular-mode argument under an available central confinement. The very small obstacle pair already lies within other low-frequency sufficient conditions.

**What worked.** At a saturated spectral budget, the radial trial supplies the upper bound needed to use positive angular modes and can exclude a physical six-mode enclosure. **What stopped.** When the localized and room indices leave extra unsaturated slots, one cannot infer (3) for every trial from the same argument.

## 6. The winding subgroup counts strictly subfrequency modes and room volume

Take a *connected component of the complex-nonzero set*, still denoted \(C\), relatively compact in the known fluid with zero Dirichlet frontier (it may approach actual zero walls). Write \(m\mathbb Z\) for the image of \(\pi_1(C)\) under the phase map \(U/|U|:C\to\mathbb S^1\). The earlier phase-lift obstruction excludes the zero subgroup: a real lift tested against bounded truncations in the current equation gives \(T=0\), incompatible with the two physical quadratures being real-linearly independent. For \(m\ge1\), the covering-space lifting criterion supplies a globally defined \(p=e^{i\psi}:C\to\mathbb S^1\) satisfying \(p^m=U/|U|\). Its differential has the local identity \(d\theta=m\,d\psi\), and its own winding image is the whole of \(\mathbb Z\).

Although this global root may depend on the spatial point over a given value of \(U\), the trial \(v_f(x)=\rho(x) f(\psi(x))\) belongs to \(H^1_0(C)\) for every smooth periodic real \(f\). Its local gradient is bounded by a constant times \(|\nabla U|\). Cutting off on \(0<\rho<2\epsilon\) gives compactly supported approximants in \(C\), because \(\rho\) tends to zero on its compact frontier and \(|v_f|\le C\rho\). The error from differentiating the cutoff tends to zero in \(L^2\). The current equation tested with \(P(\psi)\) then gives
\[
 \int_C P'(\psi)\rho^2 |\nabla\theta|^2=0
\]
for every periodic \(P\), since \(J\cdot\nabla\psi=\rho^2|\nabla\theta|^2/m\). The pushforward of the full kinetic energy by the *root* angle is consequently uniform. The product identity in the introduction becomes
\[
 Q_{k^2}(v_f,v_g)=\frac{T}{2\pi}\int_0^{2\pi}(m^{-2}f'g'-fg)\,d\psi .
\]
The real trigonometric polynomials through degree \(m-1\) therefore give a strictly negative space of dimension \(2m-1\), since \(T>0\). Adding the two pure degree-\(m\) harmonics gives a nonpositive space of dimension \(2m+1\). These are independent because \(\psi\) takes every circle value and \(\rho>0\) in \(C\). Thus
\[
 \lambda^D_{2m-1}(C)< k^2,\qquad \lambda^D_{2m+1}(C)\le k^2.        \tag{4}
\]

A stronger volume bound than an unrestricted high-index eigenvalue inequality follows by taking \(2m\) disjoint sign sectors \(I_j=(j\pi/m,(j+1)\pi/m)\). On \(C_j=\{\psi\in I_j\}\), \(v_j=\rho\sin(m\psi)\) has zero trace. Its extension by zero lies in \(H^1_0(C_j)\): apply the same \(\rho\) cutoff and then cut off the Lipschitz signed amplitude at a level tending to zero. The angular function \(\sin(m\psi)\mathbf1_{I_j}\) is periodic Lipschitz. The energy identity extends either by smoothing on the angle circle in \(W^{1,2}\) with uniform function convergence (the root energy is uniform) or by the truncated real-phase eigenfunction equation. On each sector \(Q_{k^2}(v_j)=0\). All \(v_j\) are nonzero by surjectivity. Faber–Krahn on each distinct open \(C_j\) proves
\[
 |C|\ge 2m\,\omega_n (j_{n/2-1,1}/k)^n .                           \tag{5}
\]
The arguments do not require any symmetry, simplicity, or prior separation of angular and radial variables. On an annular room known to contain no complex zeros, the measured winding of one generator gives \(m=|\operatorname{wind}U(\Gamma)|\). More generally it is the gcd of the windings on any generating family of loops. Formulas (4)–(5) then place a measurable topological charge into the room index and volume budgets. In a box too small for four ground-state ball volumes, any hidden nonzero room must have *primitive* winding, meaning that some loop has winding one after reversing orientation if needed. On an arbitrary room, one observed loop of winding \(w\) only implies \(m\mid w\).

With an oriented measured separating interface and a consistent choice of root on it, §1 also improves to \(T\ge2\pi m\sup_I|\int_{\Sigma\cap\{\psi\in I\}}J\cdot\nu|\), because the derivative of the restricted kinetic density now equals \(\mp m\,\psi_\#(J\cdot\nu)\). A common constant rotation of the root leaves the arc supremum invariant.

**What worked.** Lifting to the full period of the phase produces \(2m-1\) negative modes, two further nonpositive modes, and \(2m\) separately volume-costing sign sectors. **What stopped.** An additional loop of coprime winding collapses the group index to one. A local high-winding loop alone supplies no large-\(m\) certificate without control of other periods.

## 7. An exactly measured single trial with any higher angular harmonic

The saturated test (3) has an elementary scalar-free equivalent, and the six-mode example can be read directly from it. For any real mean-zero periodic \(h\), put
\[
 \gamma_h=\sqrt{c(h,h)},\qquad f_\pm=h\pm\gamma_h .
\]
The quantity under the square root is nonnegative by the circle Poincaré inequality. Both shifted functions obey \(c(f_\pm,f_\pm)=0\). Each individual measured corrected trial \(w_{f_\pm}\) therefore has exactly known energy \(H(f_\pm,f_\pm)\), with its couplings to the known block of §5 also measured. This supplies scalar-free tests with arbitrary high Fourier harmonics, including odd ones. Every angular null \(f\) has this form by taking \(h=f-\operatorname{average}f\). In the six-mode example, if the residual dipole of \(h=\sin(2\theta)\) is outside the two measured quadrature directions, at least one of the two shifts retains that property since their sum is \(2h\). Its negative residue proves the same exclusion without estimating \(T_\Omega\).

More generally fix a measured lower bound \(T_0\) for \(T_\Omega\), such as zero or the observed-patch estimate of §1. On any space of tested angular profiles containing the constant and a positive \(c\)-direction, the existence of a common feasible \(T\ge T_0\) in (3) is *equivalent* to both scalar-free inequalities
\[
  \widetilde H(f,f)\ge0\quad(c(f,f)=0),\qquad
  \widetilde H(f,f)+T_0 c(f,f)\ge0\quad(c(f,f)<0).
\]
For proof, necessity is immediate because \(c<0\) uses the smaller proposed constant. For sufficiency, take any vectors scaled to \(c(x,x)=1,\ c(y,y)=-1\). Rotate this ordered pair by an ordinary two-dimensional rotation of its two coefficients. For some rotation the first vector has zero \(c\)-energy by continuity, and then the second does as well since the sum of the two \(c\)-energies is zero for every rotation. Their \(\widetilde H\)-energy sum is also invariant, so the first scalar-free test gives \(\widetilde H(x,x)+\widetilde H(y,y)\ge0\). Consequently
\[
 \sup_{c(x,x)>0}-\widetilde H(x,x)/c(x,x)
   \le \inf_{c(y,y)<0}-\widetilde H(y,y)/c(y,y).
\]
Each side is bounded on its relevant side by choosing one sample of the opposite sign. The second scalar-free test puts \(T_0\) below the same infimum. A common \(T\) exists. This reasoning works for any number of smooth profiles, including an infinite linear trial space, since the inequalities are scalar and every comparison uses just two vectors.

**What worked.** A constant shift exactly cancels the angular energy of any chosen higher harmonic, and a two-vector rotation characterizes the consistency of the entire measured pencil. **What stopped.** Consistency of this necessary variational pencil does not construct a matching rival or establish that its scalar is physically realized.
