# One incident plane wave distinguishes a fixed obstacle from its thin smooth enclosures at every frequency

Let \(K\) be a fixed bounded smooth sound-soft solid in \(\mathbb R^n\), \(n\ge2\), with connected exterior. Write \(\Gamma=\partial K\), let \(\nu\) point out of \(K\), and write \(U_K=e^{ikd\cdot x}+u^s_K\) for its radiating total field for a real unit direction \(d\). Assume, for constants \(C,m\) independent of \(d\), that
\[
 \|\partial_\nu U_K\|_{L^2(\Gamma)}\le C(1+k)^m,\qquad k\ge1 .
\]
This holds in particular for smooth strictly star-shaped obstacles, including nonconvex ones, and for smooth obstacles with nontrapping exterior. The exterior Dirichlet-to-Neumann bound applied to the scattered field with trace \(-e^{ikd\cdot x}\) gives this hypothesis. [Baskin, Spence and Wunsch, Theorem 1.4](https://drbaskin.github.io/assets/pdf/bsw.pdf)

Let \(\mathcal A\) be a set of positive smooth functions on \(\Gamma\) with a common positive lower bound and common upper bounds on every \(C^j\) norm. For \(a\in\mathcal A\) let \(D_{h,a}\) enclose \(K\) with wall
\[
                  y_h(y)=y+h a(y)\nu(y),\qquad y\in\Gamma .
\]
There is \(h_0(K,\mathcal A)>0\) such that for **every** \(0<h<h_0\), \(a\in\mathcal A\), \(k>0\) and \(d\in S^{n-1}\), the full complex far fields of \(K\) and \(D_{h,a}\) for that one incident wave differ. In a finite candidate list containing \(K\), every enclosing entry of this form is thus eliminated simultaneously by the prescribed datum. The assertion concerns exact data and gives no numerical bound on \(h_0\) or on the difference of the far fields.

## Exposed patches for any thickness profile

Fix \(d\) and a smooth positive \(a\). An exposed point below means that its tangent supporting hyperplane meets \(K\) only there. On some open, positively curved, exposed patch, \(\beta=-d\cdot\nu>0\) and \(\nabla_\Gamma(a\beta)\ne0\).

Indeed, almost every \(\omega\in S^{n-1}\) has a unique maximizing point for \(x\mapsto x\cdot\omega\) on \(K\). The support function of the convex hull is Lipschitz, and at its differentiability points the derivative determines the tangential projection of every maximizer, while the support value determines the normal projection. Almost every such \(\omega\) is also a regular value of the Gauss map by Sard's theorem. At its maximizing point the shape operator \(S=d\nu\) is positive semidefinite and invertible, hence positive definite. Local strict curvature and the strict support gap off a neighborhood preserve exposure on a smaller open patch.

If \(\nabla_\Gamma(a\beta)\) vanished on every such illuminated patch, then \(|S d_T|=|\nabla_\Gamma\beta|\le\|\nabla_\Gamma\log a\|_\infty\beta\), where \(d_T\) is the tangential projection. In the strip \(0<\beta<1/2\) one has \(|d_T|\ge\sqrt3/2\). Applying the determinant bound in an orthonormal frame with first vector \(d_T/|d_T|\), and using the boundedness of \(S\), gives \(|\det S|\le C\beta\). The area formula for the Gauss map on the union of these patches now implies
\[
   |\Gamma|\ \ge\ \int_{0<-d\cdot\omega<1/2}
               \frac{1}{C(-d\cdot\omega)}\,d\omega=\infty .
\]
The contradiction proves the claim. Choose a smaller coordinate patch where \(\beta\) and one coordinate derivative of \(a\beta\) are bounded away from zero in modulus.

## Recovering a tested conormal from the incident wave

For either wall \(\Sigma\) with physical conormal \(q\) and incident wave \(P=e^{ikd\cdot x}\), the outgoing single layer \(S_\Sigma q\) equals \(P\) throughout the solid interior. This follows by extending the total field by zero inside and applying the outgoing Green representation to its difference from \(P\).

On a compact subpatch of strict positive curvature and exposure let \(y=y(s)\) be coordinates and \(\phi(s)\) a real boundary phase with \(|\nabla_\Sigma\phi|<1-\epsilon\). Set
\[
 c=\sqrt{1-|\nabla_\Sigma\phi|^2},\qquad
 p=\nabla_\Sigma\phi-c\nu,\qquad X(s,t)=y(s)+t p(s).
\]
This defines interior ray coordinates for small \(t>0\). Write \(\phi^-(X)=\phi(s)+t\), so that \(\nabla\phi^-=p\). Let \(J_t=|\det[X_s,p]|\), hence \(J_0\,ds=c\,d\sigma\). Choose \(\eta\) smooth with integral one and supported in a fixed short interval \(0<t_1<t<t_2\). For a smooth compactly supported boundary amplitude \(F\) and a polynomially bounded \(q\),
\[
 \int_\Sigma q\,F e^{-ik\phi}\,d\sigma
   =\frac{2k}{i}\int
       \left(F(s)\eta(t)\sqrt{J_0/J_t}+O_{C^j}(k^{-1})\right)
        e^{ik(d\cdot X-\phi^-(X))} J_t\,ds\,dt+o(1).                    \tag{1}
\]
All amplitudes on the right have compact support in the tube. This formula is uniform on smoothly convergent patch, phase and amplitude families with the stated strict inequalities and support margins.

To verify (1), test the interior layer against \(\chi(X)e^{-ik\phi^-(X)}\) in volume. For a source \(z\) on the wall the stationary equation for \(|X-z|-\phi^-(X)\) requires \(z\) on the backward ray from \(X\). The ray meets the wall at its foot only. The segment to the foot is interior and the continuation lies strictly in the outer supporting half-space. Along the stationary set \(s=s_0\), \(z=y(s_0)\), the phase equals \(-\phi(s_0)\). In an orthonormal frame perpendicular to \(p\) write \(B\) and \(C_0\) for the projected matrices of \(X_s\) and \(y_s\), respectively. The transverse Hessian is \(C_0^TB/t\), since \(B-C_0=t\,p_s\) in this frame and \(\nabla\phi^-(X)=p\). It is symmetric positive definite for small \(t\), with determinant \(J_0J_t/t^{n-1}\). The outgoing kernel has leading amplitude \((i/2k)(k/(2\pi i|X-z|))^{(n-1)/2}\) times \(e^{ik|X-z|}\). Stationary phase in \(s\) therefore gives leading boundary output
\[
       \frac{i}{2k} e^{-ik\phi(s_0)}
                   \int\chi(X(s_0,t))\sqrt{J_t/J_0}\,dt .
\]
Off a neighborhood of the stationary set integration by parts in \((s,t)\) gives arbitrary inverse powers of \(k\). The footprint and \(t\)-support can be chosen strictly inside the coordinate chart; the wall and the volume support have positive separation. The leading amplitude map has right inverse \(F\mapsto F(s)\eta(t)\sqrt{J_0/J_t}\). The higher stationary-phase coefficients are local differential expressions in the amplitude, supported on its footprint. Applying the same right inverse recursively with successive powers of \(k^{-1}\) realizes \(F\) through any fixed order, with uniform seminorms. After pairing with a polynomially bounded conormal the remaining error in (1) is \(o(1)\) by taking enough terms. [Planar derivation and the normalized-conormal version](thin-normal-shells-beyond-the-first-band.md)

## Transport between the two zero walls

Suppose a sequence of matches has \(h\downarrow0\). Extract \(a_h\to a>0\) in \(C^\infty\) and \(d_h\to d\). Rellich's lemma makes \(U_K\) vanish at the outer wall as well as the inner one. Its restriction to the shell is nonzero by unique continuation. A normal-fiber Dirichlet Poincaré inequality, using the bounded normal-coordinate volume distortion and \(h a_h\le Ch\), yields \(k^2\ge c_*/h^2\). Thus \(k\to\infty\) and, after extraction, \(kh\to b\in(0,\infty]\).

All needed physical bounds are polynomial also at the outer wall along this hypothetical sequence. Indeed \(U_K=P-S_\Gamma q_K\) in a fixed exterior collar. The layer maps \(L^2(\Gamma)\) into \(L^2\) of a fixed bounded neighborhood with at most polynomial growth in \(k\). This follows by the Schur test using the integrable fundamental-solution singularity \(r^{2-n}\) (logarithmic in dimension two) and the large-argument Hankel bound. Local elliptic estimates up to the fixed smooth homogeneous Dirichlet boundary, iterated on smaller collars using \(\Delta U_K=-k^2U_K\), bound \(\|U_K\|_{C^1}\) by another polynomial. On the outer wall \(q_D=\partial_{\nu_D}U_K\) by equality in the common exterior. Its area remains bounded. This avoids a resolvent assumption on the moving enclosure.

Use the exposed patch chosen above for \(a,d\), shrinking its footprint as necessary. It remains exposed and strictly curved at both walls for the sequence by \(C^2\) convergence and compactness away from the patch. Below, \(\beta_h=-d_h\cdot\nu\). On the inner wall test (1) with \(F=f\in C_c^\infty\) and \(\phi=d_h\cdot y\). The inward ray direction is exactly \(d_h\), so \(J_t=J_0\). Division by \(2k/i\) gives
\[
        \frac{i}{2k}\int_\Gamma q_K f e^{-ikd_h\cdot y}\,d\sigma
                         =\int_\Gamma f\beta_h\,d\sigma+O(k^{-1}).       \tag{2}
\]

Launch the *outward* reflected eikonal \(\psi(y+t p^+)=d_h\cdot y+t\), \(p^+=d_h+2\beta_h\nu\), on a fixed short tube. It has the same boundary phase and tangential derivative on \(\Gamma\). There is a test \(v=e^{-ik\psi}A\) with boundary amplitude \(A=f\) there, whose Helmholtz residual is \(O(k^{-N})\) in the shell for any prescribed \(N\). Solve the usual transport equations \(2\nabla\psi\cdot\nabla A_0+(\Delta\psi)A_0=0\) and the successive inhomogeneous equations along the outward rays, with \(A_0=f\) and higher coefficients zero at the initial wall. Their support stays over the chosen patch and their derivatives are uniformly bounded. A cutoff along the rays can be placed beyond the shell; the transverse edge has a support margin. The restriction of \(A\) to the outer wall tends smoothly to \(f\) in the inner coordinates. Green's second identity with \(U_K\), zero on both walls, then gives
\[
 \int_{\partial D} q_D A e^{-ik\psi}\,d\sigma_D
       = \int_\Gamma q_K f e^{-ikd_h\cdot y}\,d\sigma + o(1).            \tag{3}
\]
Use \(N\) larger than the polynomial bound for the physical total. The inner sign in the shell normal is opposite to the solid normal, giving the equality as written.

Apply (1) on \(\partial D\) with boundary phase \(\phi=\psi(y_h)\) and \(F=A|_{\partial D}\). Its tangential slope is uniformly below one. In these new interior ray coordinates \(X=y_h+t p_h\),
\[
 \begin{split}
 \phi^-(X)-d_h\cdot X
  &=\psi(y_h)-d_h\cdot y_h+t(1-d_h\cdot p_h)\\
  &=2h a_h\beta_h+O_{C^j}(h^2) .
 \end{split}                                                            \tag{4}
\]
Indeed the first boundary defect is its first normal derivative \(2\beta_h\) times the displacement \(ha_h\), up to \(O(h^2)\). The inward root \(p_h=d_h+O_{C^j}(h)\) by smooth dependence away from glancing. The identity \(1-d_h\cdot p_h=|p_h-d_h|^2/2\) gives the \(O(h^2)\) volume correction. These estimates hold for each fixed \(j\) and all \(t\) in the probe.

If \(kh\to\infty\), divide the outer integral in (3) by \(2k/i\) and use (4). One coordinate derivative of the phase divided by \(h\) stays bounded away from zero, and all its fixed derivatives stay bounded. One integration by parts with parameter \(kh\) makes the integral tend to zero. Formula (2) gives the nonzero limit \(\int f\beta\,d\sigma\) for a nonzero nonnegative \(f\).

If \(kh\to b<\infty\), (4) and the smooth limits of the Jacobians and amplitudes in (1) give instead
\[
       \int_\Gamma f\beta\,e^{-2ib a\beta}\,d\sigma
                    =\int_\Gamma f\beta\,d\sigma
\]
for every compactly supported \(f\) in the patch. Thus \(ba\beta\) takes values in \(\pi\mathbb Z\) throughout the patch, contradicting its nonzero coordinate derivative. These alternatives exhaust the possible frequencies.

The argument leaves open enclosures outside the indicated smooth thickness families, crossing competitors, and general trapping obstacles without the stated polynomial bound. The normalized thin-shell argument gives a separate frequency restriction in the trapping case. [Quantitative restriction for parallel shells](growing-transverse-wavenumber-in-parallel-shells.md)
