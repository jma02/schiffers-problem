# Infinite cylinder and slab exclusions from one traveling wave

Let \(K\) be any nonempty bounded admissible sound-soft scatterer in \(\mathbb R^3\), allowing disconnected solids. Normalize \(I=e^{ikd\cdot x}\) and the physical far field by \(w(r\omega)=e^{ikr}F(\omega)/r+O(r^{-2})\). Set \(S=\int_{S^2}|F|^2\), \(H=-\Re F(d)/\Im F(d)\), so \(k S=4\pi\Im F(d)>0\). All enclosure tests use the full physical solution, with no weak-scattering approximation. Translations only multiply \(F\) by a unit phase and leave the forward value unchanged.

## 1. A direct proof on the infinite tube

Suppose an infinite circular cylinder of radius \(b\) about any affine axis contains \(K\). For \(\nu=0\), let \(J_\nu,Y_\nu\) be ordinary cylindrical Bessel functions and \(j_{\nu,1}\) the first positive zero of \(J_\nu\). Define \(x_H\in(0,j_{0,1})\) by
\[
                    -Y_0(x_H)/J_0(x_H)=H .
\]
Then \(k b\ge x_H\), regardless of axial length, center or orientation. In fact the positive radiation off the equatorial receiver circle gives a strict inequality for an actual realization. The scattering phase of the measured forward value supplies the entire weak bound. A separate compact-charge proof was found independently in the spheroid audit worktree.

Work first with strict containment and \(kb<j_{0,1}\). Write \(C=B_b^2\times\mathbb R\), with coordinate \(z\) along the axis. Let \(W=U^0-I\), extending the physical total field by zero inside the solid. Then \((-\Delta-k^2)W=\rho\), the physical surface charge supported on \(\partial K\), and \(F(\omega)=\widehat\rho(k\omega)/(4\pi)\). The compact source may be paired with \(H^1\) locally and \(W|_{\partial K}=-I\). Both \(W,\nabla W\) are square integrable on the infinite cylinder, since away from a compact axial interval the radiating field and its gradient decay as \(1/|z|\). The cylinder Dirichlet form \(Q(v)=\int_C(|\nabla v|^2-k^2|v|^2)\) is coercive on \(H^1_0(C)\) by its transverse first eigenvalue \(j_{0,1}^2/b^2\). Let \(v\in H^1(C)\) be the regular homogeneous Helmholtz lift of \(W|_{\partial C}\), set \(\psi=W-v\). Weak integration and the conormal trace give
\[
 0<Q(\psi)=Q(W)-Q(v)
   =-4\pi\Re F(d)+\Re\int_{\partial C}\overline W\,(\partial_rW-\partial_rv).
 \tag{1}
\]
Indeed the source term is \(\Re\langle\rho,\overline W\rangle=-4\pi\Re F(d)\). Equality of the energy with zero would make \(\psi=0\) and \(\rho=0\), impossible. This proof includes axial incidence: it avoids any infinite-cylinder integral of the plane wave itself.

Take the nonunitary axial Fourier transform with covariable \(\eta\), and angular Fourier coefficients with factor \(1/(2\pi)\). For \(|\eta|<k\) set \(\kappa=\sqrt{k^2-\eta^2}\), \(\omega(\theta,\eta)=(\kappa\cos\theta,\kappa\sin\theta,\eta)/k\), and
\[
 f_m(\eta)=\frac1{2\pi}\int_0^{2\pi}F(\omega(\theta,\eta))e^{-im\theta}\,d\theta.
\]
The axial transform of the outgoing fundamental solution is \(iH_0^{(1)}(\kappa r)/4\). Its circular addition formula, or the outgoing radial jump for each angular harmonic, gives the outgoing radial field \(i\pi i^m f_m(\eta) H_m^{(1)}(\kappa r)\) at \(r=b\). Here \(e^{-i\kappa r'\cos(\theta-\phi)}\) has order-\(m\) coefficient \((-i)^m J_m(\kappa r')e^{-im\phi}\). The regular interior multiplier is \(\kappa J_m'(\kappa b)/J_m(\kappa b)\). Angular Parseval and the axial inverse factor \(1/(2\pi)\) cancel. Since \(J_mY'_m-J'_mY_m=2/(\pi x)\), the propagating part of the boundary pairing in (1) is
\[
  2\pi\sum_{m\in\mathbb Z}\int_{-k}^k
          |f_m(\eta)|^2\,\frac{Y_{|m|}(\kappa b)}{J_{|m|}(\kappa b)}\,d\eta .
\]
For \(|\eta|>k\) the transverse exterior solution decays, and its radial log derivative is that of \(K_{|m|}(\sqrt{\eta^2-k^2}\,r)\). The interior lift uses \(I_{|m|}\). The difference is negative, also by the sum of the two positive modified Helmholtz energies. All pairings can be obtained by Fourier truncation of the finite boundary energy. At \(\eta=\pm k\) there is no atomic contribution. The \(m=0\) logarithm is locally integrable. Strict radial separation from the source also gives convergence of the angular expansions.

On \(0<x<j_{0,1}\) all \(J_m(x)\) for nonnegative integer \(m\) are positive. The argument Wronskian makes \(Y_m/J_m\) increasing in \(x\); the adjacent-degree Wronskian gives
\[
 \frac{Y_m}{J_m}-\frac{Y_{m+1}}{J_{m+1}}
                       =\frac2{\pi x J_m J_{m+1}}>0 .
\]
Thus all the propagating weights are at most \(Y_0(kb)/J_0(kb)\). Since \(kS=2\pi\sum_m\int|f_m|^2\,d\eta\), (1) proves the assertion. The ratio \(-Y_0/J_0\) decreases continuously from \(+\infty\) to \(-\infty\) on the indicated interval. Closed containment follows by taking \(b'\downarrow b\). For strictness at \(b=x_H/k\) retain a closed interval with \(0<|\eta|<k\) carrying positive measured angular power. On that interval the upper bound using \(Y_0(kb)/J_0(kb)\) has a uniform strict margin also for nearby \(b'>b\). Every nonzero analytic column supplies such an interval in every axial pose.

## 2. The infinite slab and its measured reflection asymmetry

Fix an affine central plane and recenter the axes there, with normal \(n\) and coordinate \(z=x\cdot n\). First assume \(K\) is strictly inside \(|z|\le b\) and \(kb<\pi/2\). Let \(F_e,F_o\) be the even and odd parts of the rephased \(F\) under reflection in the linear central plane, and \(\mu=|\omega\cdot n|\). A necessary condition is
\[
   H S+\int_{S^2}
     \big[\tan(kb\mu)|F_e|^2-\cot(kb\mu)|F_o|^2\big]\,d\omega>0 . \tag{2}
\]
This angular test allows arbitrary horizontal extent. For a closed slab the necessary inequality becomes non-strict by a limiting enlargement. In particular write \(p=\|F_o\|_2^2/S\) and \(t=\tan(kb)\). Every such closed slab requires
\[
          (1-p)t^2+Ht-p\ge0 .
\]
For \(H<0\) the forward reading alone requires \(kb\ge\arctan(-H)\). If \(p>0\) the displayed quadratic gives a strictly positive lower width even when \(H\) is positive. When \(p=1\) the quadratic is read as a linear inequality. Cases \(kb\ge\pi/2\) are separate and automatically satisfy any bound below this threshold.

The slab requires a different energy justification. In general the grazing outgoing wave has logarithmically divergent \(H^1\) norm over the whole slab. Instead solve \((-\Delta-k^2)\psi=\rho\) with zero boundary data there by the transverse Dirichlet gap. The solution and its normal derivatives on the planes decay exponentially in the horizontal variable outside a compact set. For example, test the weak equation with \(e^{2a\min(\langle y\rangle,L)}\bar\psi\), use \(|\nabla\langle y\rangle|\le1\), and choose \(a^2<\pi^2/(4b^2)-k^2\). This gives a uniform weighted \(H^1\) bound, and ordinary boundary estimates on half-balls away from the compact source give the corresponding decay of the traces. Set \(v=W-\psi\); it is homogeneous in the slab and has boundary trace \(W\). The finite-energy pairing is
\[
    0<Q(\psi)=-4\pi\Re F(d)+
                 \Re\int_{z=\pm b}\overline W\,\partial_\nu\psi .
\]
Indeed \(Q(\psi)=\Re\langle\rho,\bar W-\bar v\rangle\) and Green's identity with the homogeneous \(v\) turns the second term into the indicated boundary integral. Horizontal truncation creates vanishing residual terms by exponential decay of \(\psi\) and polynomial bounds on \(W,v\).

For a propagating horizontal Fourier covariable \(\xi\), \(\kappa=\sqrt{k^2-|\xi|^2}>0\), the two outgoing half-space modes have coefficients \(2\pi iF(\omega_\pm)/\kappa\), where \(\omega_\pm=(\xi,\pm\kappa)/k\); both traces at the two planes have the same additional factor \(e^{i\kappa b}\). This follows from the partial Fourier transform \(i e^{i\kappa|z-z'|}/(2\kappa)\) of the outgoing fundamental solution. Interior even and odd homogeneous modes use \(\cos(\kappa z)\) and \(\sin(\kappa z)\). The real parts of their exterior-minus-interior normal derivatives divided by the trace therefore equal \(\kappa\tan(\kappa b)\) and \(-\kappa\cot(\kappa b)\), respectively. For the evanescent channels the corresponding multipliers are \(-\gamma(1+\tanh(\gamma b))\) and \(-\gamma(1+\coth(\gamma b))\), both negative. The Fourier duality pairing is legitimate: the transform of the compact-charge layer at the planes is locally integrable with only \(O(1/\sqrt{|k^2-|\xi|^2|})\) threshold singularity, whereas the normal trace of \(\psi\) is smooth and decays in Fourier space by strict clearance. The odd far amplitude is \(O(\kappa)\) at grazing. The Jacobian \(d\xi=k\kappa\,d\omega\) on the upper hemisphere and the inverse Fourier factor \((2\pi)^{-2}\) now give (2). This derivation makes no assertion that the separate ordinary slab energies of \(W\) and \(v\) exist.

The infimum of \(p\) over *all* central-plane locations and orientations is strictly positive precisely when no such affine rephasing has even complex column. For a plane at distance \(a\) from the fixed origin the parity cross term is \(\int_{S^2} e^{2ika\,\omega\cdot n}F(\omega)\overline{F(\omega-2(\omega\cdot n)n)}d\omega\). It tends uniformly to zero as \(|a|\to\infty\): choose rotating coordinates along a convergent subsequence of normals, use uniform convergence of amplitudes, then the one-dimensional Riemann–Lebesgue lemma in \(\omega\cdot n\). On bounded offsets the term depends continuously on pose. A simpler sufficient condition uses intensity alone, since \(\|F_o\|^2\ge\frac14\int(|F(\omega)|-|F(\omega-2(\omega\cdot n)n)|)^2 d\omega\). Non-mirror intensity in every orientation gives a positive uniform bound by compactness. Unlike the two-transverse-dimensional cylinder, the even slab channel remains finite at vanishing width; a flat source may have nonzero even emission.

### The evanescent data can exclude even a mirror plane

Compactness of the physical source implies that the complex extension of \(F\) to \(\zeta\cdot\zeta=1\) is determined by the real measured column: it is the restriction of \(\widehat\rho(k\zeta)/(4\pi)\), and the real sphere is a totally real uniqueness set of full dimension in the connected complex quadric. In the translated plane frame let \(F_e^\mathbb C,F_o^\mathbb C\) be the half-sum and half-difference of its values at \((\xi,\pm i\gamma)/k\), \(\gamma=\sqrt{|\xi|^2-k^2}>0\). The previously discarded term on the right of the energy identity is exactly the negative of
\[
  \int_{|\xi|>k}\frac{2e^{-2\gamma b}}{\gamma}
   [(1+\tanh\gamma b)|F_e^\mathbb C|^2
       +(1+\coth\gamma b)|F_o^\mathbb C|^2]\,d\xi . \tag{3}
\]
Indeed the two Fourier traces are \(2\pi e^{-\gamma b}F^\mathbb C_\pm/\gamma\). Any compact subregion of this integral can be subtracted in the measured test.

Consider any sequence of containing slabs for this same column with \(b\downarrow0\). The quadratic in Section 2 forces \(p\to0\). The offsets are bounded by the uniform limit \(p\to1/2\) at infinity, hence the limiting plane along a subsequence is a rephased mirror. On each fixed compact domain in \(|\xi|>k\), the even term of (3) converges by uniform analyticity after continuously rotating the coordinate frames. The propagating part is at most \(kS\tan(kb)\). Exhaust the evanescent domain. A necessary condition at this limiting plane is
\[
        \int_{|\xi|>k}2 |F^\mathbb C_e|^2\,d\xi/\gamma\ \le\ kHS. \tag{4}
\]
Consequently failure of (4) on each possible affine mirror forces a positive *uniform* containing half-width over all poses. Compact certification can use finite truncated evanescent intervals with strict margins. This condition is stronger than absence of an ordinary real mirror.

As a concrete example suppose \(F=A(\omega\cdot d)\) about some center and \(\int\omega|F|^2\,d\omega\ne0\). Every affine mirror must have normal perpendicular to \(d\), by invariance of the intensity moment, which is parallel to \(d\). Exact zonality then implies that the mirror contains the center: any nonzero normal shift would produce a nonconstant linear phase on an open set of nonzero amplitudes. In such a plane write \(\xi=k s d+u e\), with \(e\perp d,n\). Then for \(|s|<1\), \(|u|\ge k\), both complex observations give exactly the **real measured** \(A(s)\). For example, invariance under real rotations fixing \(d\) extends holomorphically to the connected complex circle acting in \(d^\perp\); equivalently, on each smooth connected fiber \(\zeta\cdot d=s\), the holomorphic continuation is constant by its real circle of equal values. Therefore (4) diverges logarithmically at almost every \(s\) with \(A(s)\ne0\), since \(\gamma\le|u|\). This proves uniform positive slab thickness for the unit soft ball's \(k=1\) column using its nonzero first intensity moment, including planes containing the incidence axis. The argument applies to any measured column with the stated zonality and moment.

For each plane with normal perpendicular to \(d\), even at arbitrary offset \(a\), the even squared amplitude in the preceding integration becomes \(\cosh^2(\gamma a)|A(s)|^2\). Integrating (3) over \(|s|\le1,\ |u|\ge k\) gives the explicit necessary inequality
\[
 H+\tan(kb)\ \ge\frac2\pi E_1(2kb),\qquad
 E_1(x)=\int_x^\infty e^{-t}\frac{dt}{t},\qquad 0<kb<\pi/2.
\]
The lower side uses only the real zonal amplitudes since \(S=2\pi\int_{-1}^1|A(s)|^2ds\). The bound tends to a strict violation as \(b\downarrow0\).

## 3. Audit of the finite prolate reference

In [the prolate calculation](prolate-long-guard-plancherel.md), the normalized Newton equilibrium measure of the spheroid is uniform in the round angular parameter. Its projection onto its axis is uniform on \([-fs,fs]\), and mass is \(4\pi f/\operatorname{arccoth}s\) for the \(1/(4\pi r)\) kernel. Monotonic decrease of \((1-e^{-mr})/r\) followed by interval centering gives the asserted bound \(\mathrm{Ein}(mfs)/(s\operatorname{arccoth}s)\). The capacity sign and factor \(4\pi\) are correct. The plane-wave spheroidal expansion on normalized round measure has eigenvalues \(i^\ell J_{\ell m}\), by separation and stationary phase at infinity using the standard radial normalization. A single azimuthal copy reduces to the axial Fourier kernel on \(d\eta/2\), with Plancherel norm at most \(\sqrt{\pi/(2c\xi)}\). The separated cylindrical Bessel power series permits the \(I_m\) upper bound. For \(m=1\), the squared block Hilbert–Schmidt bound is \((h^2/16)(\int_{-1}^1(1-\eta^2)d\eta)^2=h^2/9\). The stronger coefficient \(\ell^1\) assertion requires coefficients in the separated spheroidal basis, while finite ordinary harmonic *power* in a common azimuthal block is a valid lower bound. The benchmark uses the latter correctly.

Choosing Yukawa mass multiplier \(\sqrt{\log c}\) gives the claimed \(O(1)\) remainder in \(2\log c+\log\log c\) for the upper reference exponent. The earlier all-pose containment using an exterior radius \(R\), projection of that enclosing ball to the axial coordinate and the expanded prolate guard is valid. Independent execution of the interval checker reproduced the published \(0.00284291,\ 0.00103554\) forward-only finite-foci bounds and the \(0.02870400\) infinite-cylinder radius for the unit soft ball. Section 1 here bypasses the axial enclosing radius.

**Outcome.** The finite prolate estimates pass the audit with the coefficient-basis qualification. The positive direct cylinder lower bound follows from just the forward phase and an infinite-waveguide variational comparison. The two-channel slab comparison gives a separate, orientation-sensitive test of a full measured column. The fixed-\(k\) nonradiating nullspace of unrelated arbitrary surface charges cannot replace the specific soft identity \(W|_{\partial K}=-I\) in these conclusions.

## 5. A certified numerical lower bound on slab width in every pose

For the three-dimensional unit soft ball at \(k=1\), **every closed slab containing any matching bounded soft obstacle has half-width greater than \(0.006\)**. There is no prescribed center or orientation. This statement tests a set that remains unbounded in *two* directions.

Write \(F=A(\omega\cdot d)\), \(M=\int(\omega\cdot d)|F|^2\,d\omega\), \(S=\int|F|^2\,d\omega\), and \(\chi=|n\cdot d|\) for the plane normal \(n\). Reflection of the rephased column in the test plane changes the normal component of its intensity moment by \(2\chi |M|\). Factoring the difference of the two intensities and using Cauchy–Schwarz gives \(2\chi |M|\le4 S\sqrt p\). This argument is independent of the offset and also gives the stronger factor \(\sqrt{p(1-p)}\) in place of \(\sqrt p\). The checker uses the weaker bound.

For the evanescent term choose horizontal Cartesian frequency coordinates \((s,u)\) with the \(s\)-axis along the tangential projection of \(d\) and use \(|s|\le1,\ 1\le|u|\le32\). The two zonal arguments are
\[
 z,\bar z=\sqrt{1-\chi^2}\,s \ \pm i\chi\sqrt{s^2+u^2-1}.
\]
The unknown plane offset multiplies these two column values by exponential factors of mutually inverse moduli. The sum \(|F_e^\mathbb C|^2+|F_o^\mathbb C|^2\) is at least \(|A(z)A(\bar z)|\) by the arithmetic-geometric mean inequality. From \(\gamma=\sqrt{s^2+u^2-1}\le |u|\), equation (3), including both signs of \(u\), gives the following lower bound for \(E_b\):
\[
    4\int_{-1}^1\int_1^{32} e^{-2bu}|A(z)A(\bar z)|\,du\,ds/u.
\]
It must be at most \(S[H+(1-p)\tan b-p/\tan b]\). The ball coefficients are \(c_l=i(2l+1)j_l(1)/h_l^{(1)}(1)\) in \(A(s)=\sum c_lP_l(s)\). The first Legendre recurrence gives
\[
 M=8\pi\sum_{l\ge0}\frac{(l+1)\operatorname{Re}(c_l\bar c_{l+1})}{(2l+1)(2l+3)} .
\]
The small-argument alternating series for \(j_l(1)\) bounds its modulus by \(1/(2l+1)!!\). The negative \(y_l(1)\) obey \(|y_l(1)|\ge l!/2\) by the three-term recurrence and monotonicity of their magnitudes. Consequently \(|c_l|\le2/(l!)^2\), and the Legendre recurrence gives \(|P_l(z)|\le (2|z|+1)^l\). These bounds control the tails after degree 31 throughout every integration box.

The accompanying Python/Arb checker uses 360-bit interval arithmetic. At \(b=0.006,\ \chi\ge0.61\), the propagating quadratic is violated by more than \(0.001005\). On \(0\le\chi\le0.61\), it certifies the integral by lower rectangles, using 24 tilt bins, 44 bins in \(s\), and 56 logarithmic bins in \(u\). In every tilt bin the lower bound for \(E_b/S\) exceeds the allowed upper bound by more than \(0.05731\). The test also excludes a closed slab at exactly this width by continuity of its strictly violating finite-frequency integral when the test width increases slightly. The same test at \(b=0.008,\ \chi_*=0.68\) left a lower-bound deficit of \(0.0296\) on this grid. That failed certificate sets no upper bound on the actual minimum width. The benchmark uses the full known analytic continuation of a physical column, and makes no numerical stability assertion for noisy far fields.
