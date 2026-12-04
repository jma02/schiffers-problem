# Two tangent rays at the farthest point of a planar protrusion

Let \(D\) be a fixed smooth compact strictly convex planar solid of positive curvature. Fix the incident direction \(d\). Let \(K_k\) be any compact sound-soft rival with \(C^2\) wall, connected exterior, and the same single incident plane-wave far field as \(D\) at wavenumber \(k\). Neither convexity nor a common regularity bound on the rivals is needed. The statements below concern the native total field \(U_k\) of \(D\).

## The local test

For \(x\notin D\) let \(y=\pi_D x\), \(n=(x-y)/|x-y|\), and \(T=Jn\), where \(J\) rotates by a right angle. Write \(\tau_\pm\) for the two unit directions pointing from the tangent points of \(D\) towards \(x\), and \(\alpha\in(0,\pi)\) for their mutual angle. Then
\[
 |T\cdot(\tau_+-\tau_-)|\ \ge\ \sin\alpha .                         \tag{1}
\]
Indeed \(x-D\) lies between the two tangent lines in an open half-plane and \(x-y\) lies inside this cone. The unit bisector \(m\) has \(m\cdot n\ge\cos(\alpha/2)\). The difference \(\tau_+-\tau_-\) is perpendicular to \(m\) and has length \(2\sin(\alpha/2)\).

Suppose a sequence \(x_k\) stays in a fixed compact subset of the exterior, and complex numbers \(w_{\pm,k}\) with \(A_k=|w_{+,k}|+|w_{-,k}|>0\) satisfy
\[
 \sup_{|\xi|\le1}
 \left|U_k(x_k+\xi/k)-\sum_{\pm}w_{\pm,k}
             e^{i\tau_\pm(x_k)\cdot\xi}\right|=o(A_k).               \tag{2}
\]
For all sufficiently large \(k\), \(x_k\) cannot maximize \(\operatorname{dist}(x,D)\) over \(K_k\).

To prove this, the exact and frozen fields in (2) both satisfy \((\Delta_\xi+1)v=0\). Interior gradient estimates thus bound the difference of their gradients at \(\xi=0\) by \(o(A_k)\). At a common zero of \(U_k\) and \(\partial_T U_k\), we obtain
\[
 w_{+,k}+w_{-,k}=o(A_k),\qquad
 (\tau_+\cdot T)w_{+,k}+(\tau_-\cdot T)w_{-,k}=o(A_k).
\]
The tangent angle stays in a compact subinterval of \((0,\pi)\). By (1) the two-by-two system has bounded inverse, contradicting the definition of \(A_k\). In fact \(|U_k(x_k)|+k^{-1}|\partial_TU_k(x_k)|\ge cA_k\).

At any farthest point \(x_k\in K_k\setminus D\), set \(r=\operatorname{dist}(x_k,D)>0\). The parallel convex body \(\{x:\operatorname{dist}(x,D)\le r\}\) contains the whole union. Its supporting line at \(x_k\) has normal \(n\), and the open outer half-plane belongs to the unbounded common exterior. Locally the smooth rival has tangent \(T\). Its exterior near \(x_k\) is connected to that half-plane, so the native field equals the rival field by Rellich and continuation, and has Dirichlet zero on the local rival wall. Differentiation in its tangent gives the required simultaneous zeros. This also applies to detached components.

### Exact circle test at a single frequency

When \(B_{1/k}(x)\) lies in the host exterior, only the values on its circumference are needed. With normalized arc measure and \(\omega\in S^1\), the Fourier–Bessel expansion of a regular Helmholtz field gives
\[
 \int U_k(x+\omega/k)\,d\omega=J_0(1)U_k(x),\qquad
 \int(\omega\cdot T)U_k(x+\omega/k)\,d\omega
       =J_1(1)k^{-1}\partial_TU_k(x).
\]
All integrals in this paragraph use normalized measure. For arbitrary complex \(w_\pm\) with \(A=|w_+|+|w_-|>0\), put
\[
 \epsilon=A^{-1}\sup_{\omega\in S^1}
    |U_k(x+\omega/k)-w_+e^{i\tau_+\cdot\omega}
                    -w_-e^{i\tau_-\cdot\omega}|.
\]
At a farthest point, let \(S=w_++w_-\), \(B=(T\cdot\tau_+)w_++(T\cdot\tau_-)w_-\). The two moment identities imply
\[
 |S|\le\epsilon A/J_0(1),\qquad
 |B|\le 2\epsilon A/(\pi J_1(1)).
\]
Solving the two equations for the weights gives
\[
 \epsilon\ \ge\
 \frac{|T\cdot(\tau_+-\tau_-)|}{2/J_0(1)+4/(\pi J_1(1))}
 \ \ge\ \frac{\sin\alpha}{2/J_0(1)+4/(\pi J_1(1))}.                \tag{4}
\]
Thus a fit on a single observation circle below the explicit threshold excludes an extremal wall point at that frequency. This assertion requires no asymptotic property of the underlying obstacle.

## What would give (2)

In a compact portion of the strict geometric shadow, suppose a relative leading expansion
\[
 U_k=W_{+,k}+W_{-,k}+o(|W_{+,k}|+|W_{-,k}|)
\]
holds uniformly on a neighborhood. Write \(W_{j,k}=b_{j,k}e^{ikL_j}\) where \(\nabla L_j=\tau_j\), \(L_j\) is smooth, \(b_{j,k}\) is nonvanishing, and \(\sup |\nabla b_{j,k}/b_{j,k}|=o(k)\). These bounds permit an attenuation \(e^{-\gamma k^{1/3}A_j}\) with fixed smooth \(A_j\) and \(\Re\gamma>0\). Taylor expansion on the wavelength ball gives (2), including where the two leading rays cancel. The argument uses only a relative field estimate in value. Applying the Helmholtz equation after freezing both rays provides the derivative.

Under this expansion on all interior shadow compacta, no sequence of maximally protruding points can accumulate in the strict exterior shadow. This conclusion still permits accumulation at a shadow boundary, at the host boundary and at infinity. Control of the last case would require an angle-dependent version of (2) since the two tangent directions coalesce at large distance. The algebraic criterion has an exact quantitative counterpart there: if the relative error in (2) is \(o(|T\cdot(\tau_+-\tau_-)|)\), the same inverse-matrix argument works.

## A sharper test for arbitrary zero arcs

Consider the two creeping attenuations \(A_j=\int\kappa^{2/3}\,ds\) from the incident grazing points to their respective tangent feet, integrated along the two propagation directions. Let \(\rho_j>0\) be the distance to the foot and \(c_j=\kappa_j^{-1/3}/\rho_j\). With exterior normal \(\nu_j\), differentiating \(x=p_j(s)+\rho_j\tau_j(s)\) and \(d\tau_j/ds=-\kappa_j\nu_j\) gives \(\nabla A_j=-c_j\nu_j\). The phase \(L_j=d\cdot p_{\mathrm{launch},j}+s+\rho_j\) has gradient \(\tau_j\). The normals are opposite choices of \(J\tau_j\), so
\[
 |\det(\nabla(A_+-A_-),\nabla(L_+-L_-))|
     = |c_+-c_-|(1-\tau_+\cdot\tau_-).                             \tag{3}
\]

For a precise stronger hypothesis near the balance region, suppose
\[
 U_k/W_{-,k}=1+e^{G_k}+r_k,\qquad
 G_k=ik(L_+-L_-)-\gamma k^{1/3}(A_+-A_-)+B_k ,
\]
with \(\Re\gamma>0\), \(\nabla B_k=O(1)\), \(\|r_k\|_\infty=o(1)\), and \(\|\nabla r_k\|_\infty=o(k^{1/3})\). At a zero, \(e^{G_k}=-1+o(1)\). After multiplication by \(e^{-G_k}\), the real Jacobian of the normalized field has determinant with absolute value
\[
 k^{4/3}\Re\gamma\,|\det(\nabla(A_+-A_-),\nabla(L_+-L_-))|+o(k^{4/3}).
\]
At such a zero where \(|c_+-c_-|\) stays bounded below on a compact set, both quadratures vanish transversely. Thus every accessible rival wall arc is excluded throughout that part of the balance region, regardless of where its farthest point lies. For a fixed sufficiently distant downstream compact observation strip, unequal curvatures at the two incident grazing points imply \(c_+\ne c_-\): uniformly across a bounded transverse range away from the shadow edges, \(\rho_\pm/z\to1\) and \(\kappa_\pm\) tend to the respective grazing curvatures as downstream distance \(z\to\infty\). Reflection symmetry can give \(c_+=c_-\) on its axis. The farthest-point argument (1)–(2) still applies there.

## Scope of the experiment

The illuminated support argument excludes regions reached by zero-free reflected rays. The two-direction test above uses the tangent directions of the same native solution, including its equal-attenuation locus. Filippov's 1973 paper treats the Neumann Green function of a convex analytic curve with source and receiver on the curve. Zayaev's 1985 paper treats the planar Dirichlet Green function of a smooth convex body with source and receiver at arbitrary distances from its boundary. The precise relative estimate required here for a plane wave incident on the specified host, including uniformity of the point-source-at-infinity limit, has not been verified from those papers. An absolute \(O(k^{-N})\) error for every \(N\) does not imply (2) for exponentially small waves. [Illuminated support](../../scratchpad/illuminated-support-and-convex-hull-neighborhoods.md) · [Filippov, 1973 abstract](https://www.mathnet.ru/php/archive.phtml?jrnid=znsl&option_lang=rus&paperid=2606&wshow=paper) · [Zayaev, 1985 abstract](https://www.mathnet.ru/php/archive.phtml?jrnid=znsl&option_lang=rus&paperid=5360&wshow=paper)

Another proposed route uses a localized upstream source line. In the free plane the outgoing single layer of constant density on a full line produces a plane wave on its downstream side, by its tangential Fourier transform at frequency zero. Truncating outside all incoming normal footprints removes a nonstationary source integral. Even with exponential accuracy for that truncation, one still has to integrate the two point-source shadow branches over the retained interval. Their attenuations vary with source position. A fixed-source remainder, superalgebraically small relative to that source's less attenuated ray, can exceed the target plane-wave field at a more attenuated stationary source. Uniform control of this oscillatory remainder is a separate requirement.
