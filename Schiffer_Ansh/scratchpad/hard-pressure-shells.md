# One traveling wave on nested sound-hard walls

The four experiments below use the physical incident wave \(e^{ikx\cdot d}\). The pressure and thin-shell tests can be used separately. The thin-shell theorem is in Experiment 4.

## 1. Signed pressure along any deformation

Use the far-field normalization and the constant \(C_N=(2\pi/k)^{(N-1)/2}e^{-i\pi(N-1)/4}\) of [the soft signed-flux calculation](monotone-scattering-path.md). Let \(D_t\) be a smooth path of smooth bounded Neumann obstacles with connected exteriors, \(h_t\) its outward normal velocity, \(u_t\) its total field, and \(F_t=F_t(\cdot,d)\) its far-field column. Define
\[
 p_t=k^2|u_t|^2-|\nabla_{\Gamma_t}u_t|^2,\qquad
 b_t=(2k)^{-1}\int_{\Gamma_t}h_t p_t,\qquad
 \ell=\int_0^1\|\partial_tF_t\|_{L^2(S^{N-1})}\,dt .
\]
Then equality of the endpoint columns requires
\[
              2\pi\left|\int_0^1 b_t\,dt\right|\le\ell^2. \tag{1}
\]
For general endpoints and \(\Delta F=F_1-F_0\), the measurable relative forward pairing satisfies
\[
 \left|-\Im\{\overline{C_N}\Delta F(d)+\langle F_0,\Delta F\rangle\}
                     -\int_0^1 b_t\,dt\right|\le\ell^2/\pi. \tag{2}
\]
The inner product is antilinear in the first argument. These tests permit changes of sign of \(b_t\). Both length and integrated pressure are invariant under increasing reparametrization.

Indeed the Eulerian derivative \(w=\partial_t u_t\) is outgoing and has Neumann data
\[
          \partial_\nu w=\operatorname{div}_{\Gamma_t}(h_t\nabla_{\Gamma_t}u_t)+k^2h_tu_t .
\]
Differentiate the boundary condition, use \(\partial_t\nu=-\nabla_\Gamma h\) in a normal parametrization, and eliminate \(\partial_{\nu\nu}u=-\Delta_\Gamma u-k^2u\). Green's formula for \(\bar u_t,w\), followed by tangential integration by parts, gives \(b_t=-\Im\langle C_N\delta_d+F_t,\partial_tF_t\rangle\). The physical point-mass pairing follows by approximation with smooth incident densities as in the linked soft calculation. If \(z=F_t-F_0\) is closed, the integral of \(b_t\) equals \(-\Im\int\langle z,dz\rangle\). An arc-length parametrization, subtraction of the mean, Cauchy–Schwarz and periodic Wirtinger bound the modulus by \(\ell^2/(2\pi)\). A constant curve also satisfies this inequality. For an open curve, close it by appending \(\Delta F-z(t)\) in the original time order. This doubles the length and doubles its signed area, giving (2).

For every shape there is one strictly signed pressure moment:
\[
 \boxed{\ \int_{\Gamma}p(d\cdot\nu)
            =-2k^2\int_{S^{N-1}}(1-\omega\cdot d)|F(\omega,d)|^2\,d\omega<0.\ } \tag{3}
\]
Translate the obstacle by \(td\). Its far field becomes \(e^{ikt(1-\omega\cdot d)}F(\omega,d)\); its forward derivative is zero. Substitution proves (3). The far field cannot vanish identically: Rellich would imply the incident wave has zero normal derivative on the entire wall, impossible at a smooth support point in direction \(d\). Continuity and compactness make the modulus of (3) bounded away from zero uniformly in \(d\) for fixed true shape and \(k\).

**What worked.** The length–area inequality uses the integrated signed response without dividing by a potentially vanishing shape derivative. The strict transport moment (3) rules out identically vanishing pressure at any frequency. **What failed.** The velocity \(d\cdot\nu\) has both signs on every bounded smooth body, so the strictly signed moment is a translation certificate and does not supply global outward monotonicity.

## 2. An exact sign change under strictly outward motion

For a three-dimensional sphere of radius \(a\), take the uniform outward normal velocity \(h=1\) and write \(x=ka\). The scattering operator has spherical multipliers \(S_l=-\overline{h_l'(x)}/h_l'(x)\), where \(h_l=j_l+i y_l\). Using the radial ODE and \(\Im(\bar h_l h_l')=x^{-2}\) gives
\[
 \Im(\overline{h_l'}h_l'')=(1-l(l+1)/x^2)/x^2 .
\]
Apply the flux identity to the harmonic decomposition, using the addition theorem \(\sum_m|Y_{lm}(d)|^2=(2l+1)/(4\pi)\). Up to a strictly positive factor the physical \(b_t\) equals
\[
        Q(x)=\sum_{l\ge0}(2l+1)
               \frac{1-l(l+1)/x^2}{x^2|h_l'(x)|^2}.
\]
The exact rational calculation in [hard_pressure_check.py](hard_pressure_check.py) gives
\[
       -0.401<Q(1)<-0.400,\qquad 0.122<Q(2)<0.123 .
\]
To bound the tail use \(x^2|h_l|^2=\sum_{j=0}^l (2j)!(l+j)!\,x^{-2j}/[4^j(j!)^2(l-j)!]\), obtained by multiplying the finite Hankel polynomials by their conjugates (or the radial recurrence). It has nonnegative coefficients and highest coefficient \(((2l-1)!!)^2\). Thus \(\Re(h_l'/h_l)\le-1/x\) and the absolute summand is at most
\[
 (2l+1)(1+l(l+1)/x^2)x^{2l+2}/((2l-1)!!)^2 .
\]
The script bounds the remainder geometrically from \(l=43\), and rounds individual finite rational terms outwards before summing. Uniform convergence on compact positive \(x\) intervals gives continuity. Hence a radius \(1<ka<2\) has exactly zero radial pressure for every plane-wave direction. Conversely, strict radial pressure at \(ka=2\) is stable under sufficiently small smooth perturbations of the reference shape and velocity, uniformly in \(d\). For these paths, every sufficiently short nonconstant interval has nonzero relative forward pairing by (2), since \(|\int b_t|\) is bounded below proportionally to interval duration and \(\ell^2\) is bounded above quadratically. This describes an open class of nonspherical deformations at a specified finite frequency.

**What worked.** The exact pure-wave sum shows that indefinite pressure persists after all angular modes are combined, even for a strictly expanding sphere. **What failed.** Cancellation makes a universal pointwise sign along growing paths impossible. Zero instantaneous pressure does not imply that the full far-field derivative vanishes.

## 3. The static added mass controls homothetic pressure

For a fixed smooth bounded three-dimensional obstacle \(D\), let \(\psi_d\) be the decaying harmonic solution in its connected exterior with \(\partial_\nu\psi_d=-d\cdot\nu\). Put \(\Phi_d=d\cdot x+\psi_d\), and \(M_D(d)=\int_{\mathrm{ext}(D)}|\nabla\psi_d|^2\). This is strictly positive for every \(d\) by the support-point argument in Experiment 1. Then on the path \(D_s=sD,\ s>0\), with normal velocity per unit \(s\), one has
\[
 \frac1{k^2}\int_{\partial D_s} h_s p_s
            =-3s^2 M_D(d)+O(k),\qquad k\downarrow0. \tag{4}
\]
The error is uniform in \(d\) and in \(s\) in a fixed compact subinterval of \((0,\infty)\). If \(D\) is strictly star-shaped about the dilation center, this is a strictly outward deformation.

To see the low-frequency expansion, represent \(u^s\) as a Helmholtz single layer with density determined by its exterior normal derivative, whose datum is \(-\partial_\nu e^{ikx\cdot d}\). At zero frequency this second-kind operator is invertible: a density in its kernel produces a decaying exterior harmonic field with homogeneous Neumann data, hence zero; continuity gives a zero interior harmonic Dirichlet field, and the jump of the normal derivative gives zero density. Compactness of the weakly singular remainder on smooth walls gives Fredholm index zero. The kernel perturbation is analytic in \(k\) near zero in the usual boundary Hölder spaces in dimension three, by the Taylor expansion of \(e^{ikr}/r\). It follows that \(u=1+ik\Phi_d+O(k^2)\) in \(C^1(\Gamma_s)\), uniformly on the indicated compact parameters. Thus \(p_s/k^2=1-|\nabla_\Gamma\Phi_d|^2+O(k)\).

For a general shape velocity \(h\), the added-mass derivative is
\[
                 M_D'[h]=\int_\Gamma h(|\nabla_\Gamma\Phi_d|^2-1).
\]
Indeed integration by parts gives \(M=\int_\Gamma\psi_d\,d\cdot\nu\). Write \(A=\int_\Gamma\dot\psi\,d\cdot\nu,\ B=\int_\Gamma h\,d\cdot\nabla\psi,\ C=\int_\Gamma h|\nabla\psi|^2\), where the dot denotes the Eulerian derivative. Differentiating the exterior energy yields \(M'=2A-C\); differentiating its boundary representation yields \(M'=A+B\), by transport of the flux of \(\psi d\), using a smooth local extension across the surface. Hence \(M'=2B+C\), the displayed formula since \(\nabla\Phi\) is tangent on the wall. Scaling gives \(M_{sD}=s^3M_D\), proving (4). For a homothetic path at low frequency (2) also signs the relative forward pairing uniformly: the far-field derivative is \(O(k)\) uniformly on compact shape paths by the same single-layer expansion and its smooth shape dependence, whereas \(|\int b_t|\) has order \(k\) times the radius increment. The sharper \(O(k^2)\) bound on the far-field derivative is unnecessary.

**What worked.** Although the pressure changes sign on individual boundary patches already at low frequency, the dilation-weighted average has the strict sign of an explicit positive-definite quadratic form for every smooth reference shape. **What failed.** At finite frequency (4) has an uncontrolled remainder, and Experiment 2 excludes continuation of this sign to all frequencies.

## 4. Nearly uniform thin shells without a rival slope bound

Let \(D\subset\mathbb R^N,\ N\ge2\), have a connected smooth compact boundary \(\Gamma\) and connected exterior. Fix \(k>0\) and \(0\le\eta<1\), and let \(\lambda_j\), starting at \(\lambda_0=0\), be the eigenvalues of the ordinary Laplace–Beltrami operator \(-\Delta_\Gamma\), with multiplicity. Assume that
\[
             \left[\frac{1-\eta}{1+\eta}k^2,\,
                   \frac{1+\eta}{1-\eta}k^2\right]
       \text{ contains at most one }\lambda_j\text{ counted with multiplicity}. \tag{5}
\]
There is a width \(\epsilon>0\), independent of the incident direction, with the following property. Suppose \(\bar D\subset K\), with \(K\) an admissible smooth sound-hard obstacle, and that the entire shell \(C=K\setminus\bar D\) lies in the outer normal collar of width \(\epsilon\) of \(\Gamma\). For \(p\in\Gamma\) let \(H(p)\) be the one-dimensional measure of the shell on the outward normal fiber \(p+t\nu(p)\), within that collar; it can have several intervals. If for some \(c>0\)
\[
                 (1-\eta)c\le H(p)\le(1+\eta)c
                 \quad\text{for a.e. }p\in\Gamma ,
\]
then a single traveling wave in **every** prescribed direction distinguishes \(D\) and \(K\). No derivative bound on \(H\) or on the rival wall enters the test.

If this fails, there are such collisions in collars \(\epsilon_j\downarrow0\), with \(d_j\to d\) on a subsequence. The physical total field \(u_j\) of the fixed true obstacle has zero normal derivative on both boundaries of \(C_j\): it is smooth throughout the shell and agrees with the rival field in the connected exterior of \(K_j\). Green's identity therefore gives \(\int_{C_j}(\nabla u_j\cdot\nabla f-k^2u_j f)=0\) for every smooth \(f\), including real surface tests extended constantly on normal fibers. Let \(U_j=u_j|_\Gamma\). For \(\rho_j=H_j/c_j\), normal coordinates give
\[
 \int_\Gamma \rho_j(\nabla_\Gamma U_j\cdot\nabla_\Gamma f-k^2 U_j f)
                          =O_f(\epsilon_j).
\]
In fact in these coordinates the volume Jacobian is \(\det(I+tS)\), and the inverse tangential metric contains \((I+tS)^{-2}\), with shape operator \(S\) in the associated sign convention. Both differ from their boundary values by \(O(\epsilon_j)\). The values and pulled-back tangential gradients of \(u_j\) differ from those of \(U_j\) by \(O(\epsilon_j)\), uniformly in \(d_j\) by smooth boundary well-posedness for the fixed obstacle. Integration on each fiber and division by \(c_j\) introduces only the bounded factor \(\rho_j\). Thus no tangential derivative of the rival height is taken.

A weak-star limit \(\rho\) obeys \(1-\eta\le\rho\le1+\eta\). Since \(U_j\to U=u_d|_\Gamma\) in \(C^1\), the real and imaginary traces are eigenfunctions at \(k^2\) for the weighted variational problem with energy \(\int_\Gamma\rho|\nabla_\Gamma v|^2\) and mass \(\int_\Gamma\rho|v|^2\). They are linearly independent over \(\mathbb R\): otherwise a fixed real phase projection of \(u_d\) would have zero Cauchy data on \(\Gamma\), and continuation from the wall to infinity contradicts its traveling incident asymptotics. The weighted resolvent is compact by the Sobolev embedding on the compact surface and the positive lower bound on \(\rho\). Min–max places the \(j\)-th weighted eigenvalue between \((1-\eta)\lambda_j/(1+\eta)\) and \((1+\eta)\lambda_j/(1-\eta)\). A double eigenvalue at \(k^2\) contradicts (5).

At the level of phase current the weak eigenvalue equation also implies
\[
       \operatorname{div}_\Gamma\big(\rho\,\Im(\bar U\nabla_\Gamma U)\big)=0.
\]
Test the two real equations by a smooth test times the other component and subtract. In particular for any given \(d\), the thin-shell conclusion for that \(d\) follows whenever there is a real \(f\) for which
\[
 \left|\int_\Gamma \Im(\bar U\nabla_\Gamma U)\cdot\nabla_\Gamma f\right|
       >\eta\int_\Gamma|\Im(\bar U\nabla_\Gamma U)\cdot\nabla_\Gamma f| .
\]
If such a test exists for each \(d\), compactness and continuity again give a direction-independent collar width. The metric-only condition (5) bypasses evaluating the waves in individual directions.

Condition (5) is open in the metric provided the other eigenvalues are separated from the closed displayed interval, as they automatically are for a fixed spectrum satisfying (5). It applies at a simple surface resonance and to arbitrarily large reference bodies after small scalings placing \(k^2\) in a spectral gap, with \(\eta>0\) then chosen small enough. For explicit analytic three-dimensional examples with a simple positive surface resonance, deform the unit sphere by the radial graph \(1+\delta f(\omega)\) with \(f=\sum_i a_i\omega_i^2\) and distinct real \(a_i\). To first order its two-dimensional metric is \((1+2\delta f)g_{S^2}\), so the Dirichlet energy has zero derivative while the mass derivative is \(2\int fvw\). The three slopes of the eigenvalues issuing from 2 are \(-4(\sum a_j+2a_i)/5\): insert the orthogonal Cartesian modes \(\omega_i\), and use reflection symmetry to diagonalize. These distinct slopes split the first positive cluster for all sufficiently small nonzero \(\delta\). Scaling sets its chosen simple eigenvalue equal to \(k^2\). Condition (5) then holds for sufficiently small positive \(\eta\), and persists on an open neighborhood of nonspherical true shapes.

**What worked.** Using a smooth true field on the entire shell allows collapse to the weighted surface equation even with unbounded oscillations of the rival boundary. The two independent real traces exclude a simple surface resonance, which a first-eigenvalue lower bound alone misses. **What failed.** For arbitrary nested rivals the shell need not be thin, and unrestricted fiber concentration can make the limiting weight singular. The splitting and pressure tests give no general exclusion in that case.
