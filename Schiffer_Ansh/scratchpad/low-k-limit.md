# What an invisible low-frequency hard rival must do inside a fixed planar obstacle

Fix a bounded planar sound-hard obstacle \(D\), its wavenumber \(k>0\), and a prescribed incident direction \(d\). All rivals \(D'\) have the \(C^2\) regularity and connected exterior of Problem 1. The constants below can be chosen uniformly over \(d\).

## 1. A geometric restriction on a rival, without a conformal continuation of the true wall

For any fixed \(C^2\) obstacle \(D\), a single plane wave identifies it against every rival which is a \(K\)-quasidisk, for all sufficiently small \(k>0\) depending on \(D,K\). The diameter, location and curvature of the rival are initially unrestricted. A \(K\)-quasidisk here means the image of a round disk by a \(K\)-quasiconformal homeomorphism of the Riemann sphere. This includes many non-star-shaped rivals.

The [fixed-shape single-layer estimate and phase-current identity](hard-low-frequency-ovals.md) give \(\sup_{\overline E_D}|u_D^s|=O_D(k(1+|\log k|))\) and \(D'\subseteq D\) for any rival with identical far field when \(k\) is sufficiently small. Choose a fixed large ball \(B_L\) containing \(\overline D\). Both real total fields agree and are strictly positive on its boundary for small \(k\). In fact the true real component converges there uniformly to one. All these steps are independent of any quasidisk condition.

The first mixed eigenvalue on \(\Omega=B_L\setminus\overline{D'}\), with homogeneous Dirichlet condition on \(\partial B_L\) and Neumann on \(\partial D'\), is at least \(\lambda_1^{\mathrm{Dir}}(B_L)/(1+K^2)\). Indeed let \(f\) be the quasiconformal homeomorphism in the definition and \(R=f\circ(z\mapsto1/\bar z)\circ f^{-1}\), with the parametrizing disk taken to be the unit disk. This involution fixes the rival wall pointwise and exchanges its two sides. Its maximal dilatation is at most \(K^2\). Extend a smooth real test \(w\) with zero trace on \(\partial B_L\) by zero beyond \(B_L\) and by \(w\circ R\) inside \(D'\). The glued function is in \(H^1_0(B_L)\), with total Dirichlet energy at most \((1+K^2)\int_\Omega|\nabla w|^2\). To see the bound, \(\|DR\|_{\rm op}^2\le K^2|\det DR|\) almost everywhere, and change of variables through \(R\) bounds the reflected energy by \(K^2\) times the original one. Approximation at the outer face and the matching traces at the \(C^2\) inner face justify gluing. A possible pole of \(R\) maps into the zero exterior extension locally. Apply the Dirichlet Poincaré inequality on \(B_L\) and use density of the smooth tests. This is the usual planar quasi-invariance of Dirichlet energy. [Ahlfors, *Lectures on Quasiconformal Mappings*, Chapter I](https://www.ams.org/bookstore/pspdf/ulect-38-prev.pdf)

Let \(w\) now be the negative part of \(\Re u_{D'}\) on \(\Omega\). It has zero trace on the outer boundary and the Helmholtz equation gives \(\int|\nabla w|^2=k^2\int w^2\). If \((1+K^2)k^2<\lambda_1^{\mathrm{Dir}}(B_L)\), then \(w=0\). The positive outer data and the strong minimum principle give strict positivity inside \(\Omega\), which is connected. Its integral on any strict shell \(D\setminus\overline{D'}\) would be positive. On the other hand it is zero there by subtracting the flux identities on the two individual exteriors in \(B_L\) (both inner boundaries are Neumann). Hence \(D=D'\). In particular every unequal connected rival at sufficiently small \(k\) must require
\[
K\ge\sqrt{\lambda_1^{\mathrm{Dir}}(B_L)/k^2-1}
\]
in every such quasidisk parametrization.

**What worked.** Reflection gives a quantitative mixed spectral gap without controlling the rival's boundary area or a particular star center. **Where it stops.** The dilatation can grow without bound in the full admissible class, as exterior passages narrow.

## 2. A fixed true-wall collar free of every strictly smaller competitor

Assume now that \(D\) is a fixed Jordan obstacle with regular real-analytic boundary. There exist \(\epsilon_D,k_D>0\) such that for \(k<k_D\), every unequal admissible equal-data rival satisfies
\[
D'\subset D,\qquad \operatorname{dist}(\overline{D'},\partial D)\ge\epsilon_D.
\tag{1}
\]
No assumptions on the number of components or distortion of the rival are needed. A touching nested candidate equals \(D\) by [planar contact propagation](hard.md), including the case of a disconnected rival because its exterior is connected. It suffices to exclude strictly nested walls approaching the true one.

Translate the conformal center to zero. Let \(z=f(e^{s+i\theta})\) be the normalized exterior Riemann map of \(D\), \(f(t)=a t+O(1/t)\), \(a>0\), with \(s=0\) on the true wall and \(s>0\) in its exterior. The regular analytic boundary permits a univalent collar \(|s|<T_0\). There \(q=|e^{s+i\theta}f'(e^{s+i\theta})|^2>0\) is the metric factor, the equation is \((\partial_s^2+\partial_\theta^2)U+k^2qU=0\), and the true Neumann trace is \(U_s=0\). For \(d=e^{i\alpha}\), a fixed smaller collar has the uniform expansion
\[
U=1+C(k,\alpha)+ikX+k^2Y+o_{C^2}(k^2),\qquad
X=2a\cosh s\,\cos(\theta-\alpha).
\tag{2}
\]
Here \(C=O_D(k^2(1+|\log k|))\) is a spatial constant, \(Y\) is real analytic in the collar, \(\Delta_{\rm cyl}Y=-q\), and \(X_s=Y_s=0\) at \(s=0\). Only a local extension of (2) through the wall is used.

Some details justify this small-parameter expansion under analytic continuation. On a fixed closed *physical* collar expand the fixed-domain single-layer density by the static Neumann inverse. The kernel is the Laplace single layer plus a spatial constant \(O(1+|\log k|)\) and an error with operator norm \(O_D(k^2(1+|\log k|))\). The linear-order charge for the incoming linear potential vanishes by its static flux. This gives a uniform function-value error \(O_D(k^3(1+|\log k|)^2)\) after the displayed terms. The coefficient of \(ik\) is the harmonic uniform-flow potential, uniquely specified up to a constant by \(X_s(0)=0\) and decay of \(X-\Re(e^{-i\alpha}f)\) at infinity. To obtain \(Y\) write \(Y=-[\Re(e^{-i\alpha}f)]^2/2+H\); take the exterior harmonic \(H\) with at most logarithmic growth and the Neumann derivative making \(Y_s=0\). The constant ambiguity is immaterial. The Fourier coefficients of this prescribed derivative decay exponentially because \(f\) is analytic in a collar, so \(H\), including its logarithmic radial term, extends analytically slightly through \(s=0\). [Layer expansion for these coefficients](hard-low-frequency-ovals.md)

For completeness one can transfer the small error through the wall without any global extension of \(f\). On \(0\le s\le L\), for sufficiently small fixed \(L>0\), denote the error by \(R_k\); its derivative at zero vanishes. Its forcing in \((\Delta_{\rm cyl}+k^2q)R_k=-k^2q(C+ikX+k^2Y)\) is \(O_D(k^3(1+|\log k|))\) in a strip of fixed complex \(\theta\)-width \(b\), since \(f,X,Y,q\) are analytic there. Reflect \(R_k,q\) and the forcing evenly to \([-L,L]\); only angular analyticity is used in this reflection. Uniformly in \(s\), the angular coefficients of \(q\) and of the divided forcing have absolutely summable weights \(e^{b'|n|}\) for \(b'<b\). Choose \(L<b'\). On the real reflected strip the sup norm of \(R_k\) is \(O_D(k^3(1+|\log k|)^2)\). Applying the one-dimensional Dirichlet Green kernel for \(-\partial_s^2+n^2\) to each mode gives the same bound on its weighted supremum using
\[
e^{(L-|s|)\min(|n|,B)/2}.
\]
In detail the boundary interpolation is bounded by \(2e^{-(L-|s|)|n|}\) times the boundary supremum for \(n\ne0\). The Green kernel is bounded by \(e^{-|n||s-s'|}/(2|n|)\); moving the weight in \(s\) leaves exponential decay at rate \(|n|/2\). Moving through a mode shift \(m\) costs at most \(e^{L|m|/2}\). The convolution term on high modes is bounded by a constant times \(k^2|n|^{-2}\) times the joint weighted supremum. All low modes have the required bound by the real-strip smallness. Absorb the high-mode factor and take \(B\to\infty\). Thus \(R_k(0)\) has Fourier coefficients \(O_D(k^3(1+|\log k|)^2)e^{-L|n|/2}\). Its initial derivative is zero. The inward Fourier Duhamel formula in a shrinking strip of width \(L/3-|s|\), for \(|s|<L/6\), absorbs the factor \(e^{|n||s|}\) of the free evolution. The analytic coefficient multiplication has bounded convolution norm there, and Grönwall propagates the \(O_D(k^3(1+|\log k|)^2)\) error. Summing the exponential tail and using the equation for the second radial derivative gives the \(C^2\) error in (2). This also constructs the single analytic continuation on the fixed collar. All coefficient and strip estimates are uniform in \(\alpha\).

Suppose (1) fails along \(k_j\to0\), with incident angles tending to \(\alpha\) after passage to a subsequence. Use (2) for the corresponding incidence, which also gives convergence of all the displayed coefficients as the angle tends to \(\alpha\). The outermost rival point in collar coordinates has \(s=s_j<0,\ s_j\to0\). Pass to a subsequence of its angles tending to \(\theta_*\). At that point the continued field and the physical rival agree on the exterior side: an outward radial coordinate segment connects it to the true exterior. The smooth rival wall is tangent to \(s=s_j\) there, hence \(U_s(s_j,\theta_j)=0\). Dividing \(\partial_s\Im U\) by \(ks_j\) and using the wall condition and (2) gives
\[
\cos(\theta_*-\alpha)=0.
\tag{3}
\]
The static tangential velocity \(X_\theta\) is consequently nonzero there.

On the true circle, write
\[
A(\theta)=\left.\partial_s(Y_sX_\theta-Y_\theta X_s)\right|_{s=0}
 =-qX_\theta-Y_{\theta\theta}X_\theta+Y_\theta X_{\theta\theta}.
\]
Every open semicircle where \(X_\theta\ne0\) contains a point with \(A\ne0\). Otherwise \((Y_\theta/X_\theta)'=-q/X_\theta\) throughout that semicircle. Near its endpoint \(X_\theta\) has a simple zero while \(q(0,\theta)>0\). A derivative of a meromorphic function has zero residue, contrary to the nonzero simple-pole residue on the right. This argument uses only the one-dimensional analyticity of the wall coefficients. It works at every \(\alpha\).

On the true wall the trajectory of the gradient of \(X\) through (3) reaches any chosen point of that same open semicircle in a finite positive or negative time in cylindrical coordinates. Fix a point there with \(A\ne0\). The corresponding trajectories of \(\nabla_{\rm cyl}(\Im U/k_j)\), started at the outermost rival points, stay in the fixed collar until that time and converge to this trajectory by the \(C^1\) vector-field convergence in (2). They lie on the rival wall throughout. To justify this last assertion, the continued field equals the rival field on one exterior-side neighborhood initially. A compact subarc of a rival wall in the collar can be covered by overlapping smooth graph charts with overlapping exterior sides, so that equality propagates along the arc by unique continuation. Both continued real gradients are therefore tangent there by the rival's boundary condition and conformality. Local tangent-flow uniqueness, with continuation along the compact time interval, keeps the trajectory on that arc. It stays at negative \(s\) since the walls are strictly separated for each \(j\).

In a neighborhood of the chosen target point (2) and the zero radial derivatives on \(s=0\) give
\[
\frac{(\Re U)_s(\Im U)_\theta-(\Re U)_\theta(\Im U)_s}{k_j^3s}
\longrightarrow A(\theta_0)
\]
along any sequence approaching \((0,\theta_0)\) with \(s\ne0\). Indeed divide each radial derivative by \(s\) using its integral of the second radial derivative. The nonzero limit forbids a rival wall at the end of the trajectory, as its normal would have to annihilate two independent real gradients. This contradiction proves (1).

**What worked.** At the point of closest approach in these coordinates, the static transverse derivative singles out a regular point on a known streamline. The energy flux of two real components detects a wall-free part of every such trajectory, giving a collar independent of both the direction and the sequence of rival shapes. In particular an area lower bound larger than the area of the fixed inner core in (1) suffices for uniqueness. **Where it stops.** A rival entirely inside the core still has room for several almost isolated cavities. The local continuation used here need not reach those cavities through the true shape.

## 3. A false rival would require two large opposite field excursions

Still under the hypotheses of Experiment 2, shrink its free collar once so its interior boundary \(\Sigma\) is a fixed smooth coordinate curve strictly outside every false rival. Write \(K\) for the bounded inside of \(\Sigma\). Let \(\Omega=D\setminus\overline{D'}\) and \(v=\Im u_{D'}/k\). The field in the collar agrees with (2). There is a fixed \(M>0\) with \(|v|\le M-1\) throughout that collar, and \(\int_{\rm collar}|\nabla v|^2\ge c_D>0\) uniformly for small \(k\) and all directions. The bound follows also directly from the nonconstant static function \(X\) and compactness of the incident angles. Inside \(\Omega\), \(v\) is a Neumann eigenfunction with eigenvalue \(k^2\). Its data on \(\partial D\) follow from the true wall condition and on \(\partial D'\) from the physical rival. Thus its mean on \(\Omega\) is zero.

Test with \(T_M(v)=\min(M,\max(-M,v))\). This yields
\[
c_D\le \int_{\{|v|<M\}}|\nabla v|^2
= k^2\int_\Omega v T_M(v)\le k^2 M\|v\|_{L^1(\Omega)}.
\]
In particular \(\|\Im u_{D'}\|_{L^1(\Omega)}\ge c_D/(Mk)\). Since the two sign masses of \(v\) are equal, both \(\psi_\pm=(\pm v-M)_+\) have \(L^1\) mass at least \(c'_D/k^2\) for sufficiently small \(k\), after subtracting at most \(M|D|\) on each side. Their supports avoid the collar, so they are disjoint trial functions for the mixed problem on \(K\setminus\overline{D'}\), with Dirichlet outer curve and Neumann rival wall. The weak eigenfunction equation gives
\[
\frac{\int|\nabla\psi_\pm|^2}{\int|\psi_\pm|^2}
=k^2\left(1+\frac{M\int\psi_\pm}{\int\psi_\pm^2}\right)
\le k^2(1+C_Dk^2),
\]
by Cauchy–Schwarz and the \(L^1\) lower bound. Their energy and \(L^2\) cross terms vanish. Therefore the **second** mixed eigenvalue is at most \(k^2(1+C_Dk^2)\). This excludes a proposed sequence of hidden rivals with only one mixed mode approaching zero, even if its lowest mixed eigenvalue approaches zero arbitrarily rapidly.

The intensity integral is at least \(c''_D/k^2\) by Cauchy–Schwarz. The derivative pairing in [the frequency experiment](stress.md) yields a corresponding two-dimensional estimate. In the convention \(u^s\sim r^{-1/2}e^{ikr}F\) the far-field coefficient of the outgoing fundamental solution is \(\gamma_k=e^{i\pi/4}/\sqrt{8\pi k}\). For \(H=\partial_k(F_{D'}-F_D)\) at the crossing, the same Green identity as there gives \(\gamma_k^{-1}H(d)-2ik\int H\overline F=2k\int_\Omega|u_{D'}|^2\). The single-layer density of the fixed true shape is \(O_D(k)\), so \(\sup|F|=O_D(\sqrt k)\) from the far-field kernel. It follows that \(\|H\|_\infty\ge c'''_D k^{-3/2}\) for all such low-frequency false rivals. The derivative is evaluated with each candidate shape held fixed.

**What worked.** Clipping the rescaled eigenfunction preserves nonzero energy on the common collar while forcing opposite excursions deeper inside the rival's exterior. This proves blowup of its physical field as \(k\downarrow0\) even though the measured far field is small. **Where it stops.** A simply connected obstacle can have two separate exterior indentations, each with a chamber joined through a thin neck. Two disjoint tests supported in those chambers have arbitrarily small mixed Rayleigh quotients as the necks narrow. These are examples of a geometric degeneration, not equal-data rivals. The estimates establish necessary resonance conditions without proving that a resonant competitor can reproduce the entire prescribed column.
