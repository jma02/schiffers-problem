# A thin shell with variable leading width

Let \(K\) be a bounded planar sound-soft Jordan solid with smooth boundary \(\gamma(s)\) parametrized by arclength modulo \(L\). Let \(\nu\) be its outward unit normal, \(\tau=\gamma'\), and \(\nu'=\kappa\tau\). An exposed arc here consists of points whose tangent lines strictly support \(K\) (each supporting line touches it only at the indicated point) and where \(\kappa>0\). For smooth, positive, periodic \(a_h\to a>0\) in \(C^\infty\), take the outer wall of \(D_h\) to be
\[
             \gamma(s)+h a_h(s)\nu(s).
\]
Suppose **every critical point of \(a\) lies on an exposed arc**. For each fixed \(B<\infty\), there is \(h_0>0\) such that for \(0<h<h_0\), \(0<kh\le B\), and every traveling incident direction \(d\), the full complex far fields of \(K\) and \(D_h\) differ. Thus every matching sequence would have \(kh\to\infty\).

This includes all smooth positive leading widths when \(K\) is positively curved and convex. For a nonconvex \(K\) one can place both critical points of a single-well profile in a single exposed arc by composing a positive translate of the cosine with a diffeomorphism of the boundary circle. The theorem allows degenerate critical points and several wells. The extension here concerns nonconvex, possibly trapping inner obstacles. For a positively curved convex inner wall the existing upstream-ray theorem already excludes arbitrary enclosures at high frequency. The separate nearly constant-width theorem applies to any fixed smooth \(K\) under its stronger control on the width error. [Upstream-ray theorem](homothetic-single-wave-all-frequencies.md) · [Nearly constant-width theorem and the interior layer probe](thin-normal-shells-beyond-the-first-band.md)

## Transverse projections

Suppose matching holds along \(h\to0\). Pass to a subsequence with \(E_h=(kh)^2\to E\) and \(d_h\to d\). The total field of \(K\), restricted to the shell, is a nonzero Dirichlet eigenfunction. Normalize it in the shell and write \(w\) for its unitary image in flat \(L^2(ds\,dt)\), \(0<t<1\), as in the linked note. Set \(D_s=-ih\partial_s\). Its exact form, with \(H=h a_h\), gives
\[
 P_hw=E_hw,\qquad P_h=P_{0,h}+hR_h,\qquad
 P_{0,h}=D_s^2-a_h(s)^{-2}\partial_t^2.
\]
The coefficients of \(R_h\) and all their ordinary derivatives are bounded uniformly. It is formally symmetric on Dirichlet states and has differential order at most two in \(D_s,\partial_t\). Indeed \((1+t\kappa H)^{-2}=1+O(h)\) in every smooth norm, and the terms involving \(H'/H\), multiplying \(\partial_t\) in the longitudinal square, acquire a factor \(h\) on rescaling that square.

Let \(e_m=\sqrt2\sin(m\pi t)\), \(V_{m,h}=(m\pi/a_h)^2\). The graph estimate
\[
 \|w\|_{\mathcal H_h^2}\le C(\|P_{0,h}w\|+\|w\|)
\]
bounds in \(L^2\) all monomials in \(D_s,\partial_t\) of total order at most two. To see uniformity, sum the following identity over the sine coefficients \(u_m\):
\[
 \|(D_s^2+V_{m,h})u_m\|^2
 =\|D_s^2u_m\|^2+\|V_{m,h}u_m\|^2
   +2\int V_{m,h}|D_su_m|^2-h^2\int V_{m,h}''|u_m|^2 .
\]
Here \(|V_{m,h}''|\le C V_{m,h}\), and the last term is absorbed using the preceding squared potential norm and \(\|w\|^2\). The middle mixed term bounds \(\|D_s\partial_t w\|^2\). Absorb \(hR_h\) to get \(\|w\|_{\mathcal H_h^2}\le C_B\). Hence \(E_h\ge\pi^2/\max(a_h)^2-O(h)\); in particular \(k\asymp h^{-1}\). Repeatedly commuting with \(D_s\) gives the same graph norm bound for \(D_s^j w\) for every fixed \(j\). Each commutator has an extra \(h\) and at most two derivatives on a lower longitudinal derivative of \(w\), while its induction-level \(L^2\) norm is already bounded by the previous graph estimate.

Choose fixed \(M\) with \(\inf_s V_{M+1,h}> B^2+1\) for small \(h\). Write \(Q\) for transverse modes above \(M\). On this subspace \(P_{0,h}-E_h\) has a uniformly bounded \(L^2\)-to-\(\mathcal H_h^2\) inverse by positivity and the graph estimate. Projection of the equation gives \(Qw=O_{\mathcal H_h^2}(h)\), in particular \(\partial_t Qw(\cdot,0)=O_{L^2_s}(h)\) by the one-dimensional trace inequality. Denote by \(u\) the first \(M\) coefficients and by \(R_{L,h}\) the compression of \(R_h\) to their span. Then
\[
  \big[\operatorname{diag}_{m\le M}(D_s^2+V_{m,h}-E_h)+hR_{L,h}\big]u
       =O_{L^2}(h^2).
\]
The finite matrix \(R_{L,h}\) is symmetric and its entries have order at most two in \(D_s\) with uniformly smooth coefficients. At the inner boundary, the scaled solid-outward conormal of the normalized physical state is
\[
     g_h=h^{3/2}\partial_\nu U_{\rm norm}
        =a_h^{-3/2}\sqrt2\pi\sum_{m\le M}m u_m+O_{L^2_s}(h).
\]
In particular \(\|g_h\|_2=O(1)\).

## Invariant measures for each transverse mode

Let \(\mu_m\) be the tangential semiclassical measures of \(u_m\) on a common subsequence (frequency variable \(\xi\) dual to \(D_s\)). Bounded longitudinal derivatives ensure tightness, and \(\sum\mu_m(T^*\partial K)=1\). The scalar equation with residual \(O(h)\) puts \(\mu_m\) on
\[
     p_m(s,\xi)=\xi^2+V_m(s)=E,\qquad V_m=(m\pi/a)^2 .
\]
These surfaces are disjoint for distinct \(m\). The mixed measures vanish, by Cauchy–Schwarz after localizing on either side of the pairing. Thus the measure of the conormal is
\[
          \mu_g=2\pi^2 a^{-3}\sum_{m\le M}m^2\mu_m .
\]
Each \(\mu_m\) is invariant under the Hamilton flow of \(p_m\). To verify the order of accuracy needed here, take the commutator of the finite symmetric system with a diagonal matrix whose only nonzero entry is \(\operatorname{Op}_h(b)\) in position \(m\), for \(b\in C_c^\infty(T^*\partial K)\). Divide its expectation by \(h/i\). The system residual contributes \(O(h)\). The diagonal entry of the perturbation contributes a scalar semiclassical commutator of size \(O(h)\) after division. All its off-diagonal terms tend to zero by the vanishing mixed measures, using compact symbol cutoffs around the support of \(b\); coefficients of the finite differential operators can be extracted in smooth topology. The leading diagonal commutator gives \(\int\{p_m,b\}\,d\mu_m=0\), including when the energy level contains critical points. These are the usual support and commutator arguments for defect measures. [Zworski, *Semiclassical Analysis*, chapter 5](https://doi.org/10.1090/gsm/138)

## The boundary probe also excludes atomic mass at normal incidence

The exact interior identity is \(S_k^+g_h=c_h\exp(ikd_h\cdot x)\) in \(K^\circ\). We first have \(|c_h|=O(k^{-1/2})\) by evaluating at a fixed interior point. The previously derived uniform Fourier probe on an exposed arc places \(\mu_g\), in \(|\xi|<\sqrt E\), on \(\xi=\sqrt E\,d\cdot\tau(s)\). Its nonstationary step actually excludes any point where the full inward ray
\[
     \omega_\zeta=\zeta\tau-\sqrt{1-\zeta^2}\nu,\qquad \zeta=\xi/\sqrt E
\]
differs from \(d\), since the interior phase gradient is \(d_h-\omega_\zeta\). In particular \((s_0,0)\) is excluded if \(d\ne-\nu(s_0)\). [Uniform layer probe](thin-normal-shells-beyond-the-first-band.md)

Suppose now \(d=-\nu(s_0)\) on an exposed arc. Use an arclength chart \(J\) about \(s_0\) with \(-d_h\cdot\nu\ge c>0\) for sufficiently small \(h\). On a short fixed interior tube \(X=\gamma(s)+t d_h\), take the exact phase \(\psi=d_h\cdot x\) and volume amplitude \(\chi(X)=f_0(s)\eta(t)\) with fixed nonnegative nonzero smooth cutoffs compactly supported in the chart and away from \(t=0\). The plane-wave pairing is exactly \(c_h\int\chi\,dx\), with integral bounded below uniformly. The stationary phase expansion for the layer, now with boundary slope \(d_h\cdot\tau\) and constant ray \(d_h\), bounds the same pairing by \(Ck^{-1}\|g_h\|_2\). Consequently
\[
                         |k c_h|\le C .
\]

Choose a fixed \(f\in C_c^\infty(J)\) equal to one near \(s_0\). For the affine boundary phase \(\zeta s\) the probe uses rays \(X=\gamma(s)+t\omega_\zeta(s)\) and phase \(\psi(X)=\zeta s+t\). In its stationary phase formula, choose the usual amplitude with leading wall coefficient \(f\) and unit-integral \(t\)-cutoff. For \(|\zeta|\le\zeta_0\) with \(\zeta_0>0\) small and fixed, this gives
\[
 \int f(s)g_h(s)e^{-ik\zeta s}\,ds
   =\frac{2k}{i}c_h\iint e^{ik\Phi_{h,\zeta}(s,t)}
          b_\zeta(s,t)\,ds\,dt+O_f(k^{-1}),
\]
where \(b_\zeta\) is a uniformly smooth compact amplitude and
\[
 \Phi_{h,\zeta}=d_h\cdot\gamma(s)-\zeta s+t(d_h\cdot\omega_\zeta(s)-1).
\]
Since \(\gamma''=-\kappa\nu\), \(d\cdot\gamma''(s_0)>0\). Restricting \(J\) and the fixed positive tube depth if necessary gives \(\partial_s^2\Phi_{h,\zeta}\ge c'>0\) uniformly, since \(\omega_\zeta''\) is bounded. The one-dimensional second-derivative van der Corput bound in \(s\) gives
\[
 \sup_{|\zeta|\le\zeta_0}\left|\int f(s)g_h(s)e^{-ik\zeta s}\,ds\right|
                              \le C_f k^{-1/2}.
\]
At discrete slopes \(\zeta=2\pi n/(Lk)\) these are Fourier coefficients up to the fixed circle normalization. Summing their squares for \(|2\pi n/L|\le\epsilon k\) gives \(O_f(\epsilon+k^{-1})\), with the constant independent of \(0<\epsilon<\zeta_0\). Smooth frequency cutoffs below this bound, passage to the measure, and \(\epsilon\downarrow0\) show \(\mu_g(\{s_0\}\times\{0\})=0\). This treats the direction for which the incoming field and the zero tangential momentum agree at the critical point.

## Every surviving orbit would meet an excluded region

On any regular trajectory with \(\xi\ne0\), its projection traverses the open component of \(\{V_m<E\}\) containing its base point. Every interior pair of points along a fixed sign branch is reached in finite Hamilton time since \(\dot s=2\xi\). This also applies to branches whose endpoints are equilibria reached only in infinite time. The component contains a local minimum of \(V_m\), equivalently a local maximum \(s_*\) of \(a\). Indeed the component is either the whole circle or has boundary values equal to \(E\) and reaches a lower minimum in its interior. This maximum of \(a\) lies in an exposed arc by hypothesis.

If the branch agreed with the incident tangential frequency on a whole neighborhood of \(s_*\), squaring would give
\[
                         a(s)|d\cdot\nu(s)|=m\pi/\sqrt E .
\]
This product cannot be constant there. For \(d\cdot\tau(s_*)\ne0\) the derivative of \(a\,d\cdot\nu\) is \(a\kappa\,d\cdot\tau\ne0\). For \(d=\pm\nu(s_*)\), \(a(s)\le a(s_*)\) nearby and positive curvature gives \(|d\cdot\nu(s)|<1\) at nearby distinct points. Thus the branch meets an open phase rectangle forbidden by the probe. Its tangential frequency is strictly nonglancing because \(V_m>0\). By invariance of support and positivity of the channel weights in \(\mu_g\), no point of this regular branch can belong to \(\operatorname{supp}\mu_m\). Ordinary turning points with \(\xi=0\) and \(V_m'\ne0\) reach such a branch in finite time and are excluded as well.

Only equilibria \((s,0)\) with \(V_m'(s)=0\) remain. They are all on exposed arcs. The full-direction probe excludes every such point unless \(d=-\nu(s)\). For a fixed \(d\) there is at most one strictly exposed point with that normal, since two would be on the same supporting line. The atomic estimate just proved excludes mass there. This contradicts \(\sum_m\mu_m(T^*\partial K)=1\) and proves the theorem.
