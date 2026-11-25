# One high-frequency plane wave distinguishes translated and dilated analytic convex ovals

Fix a finite list \(D_1,\ldots,D_M\) of real-analytic positively curved strictly convex planar obstacles, with no prescribed common symmetry. Consider **all** sound-soft obstacles \(aD_j+c,\;a>0,\;c\in\mathbb R^2\), and fix one incident direction \(d\). There is a constant \(L\), depending only on the reference list and \(d\), such that if the true scale satisfies \(ka\ge L\), its one-wave complex far field uniquely determines the physical obstacle within this entire class. Neither the scale nor the location of its competitor is bounded a priori. A finite list of rotated copies can be included in the reference list. Any one fixed smooth positively curved strictly convex template, even nonanalytic, also satisfies the result for all its translates and positive dilations.

## Experiment 1. Compare the phase across a single observation arc

Let \(n\in S^1\) be an illuminated outward normal with \(\beta=-d\cdot n>0\), and let \(\omega=d+2\beta n\) be the reflected observation direction. Write \(h_j(n)=\max_{\overline D_j} y\cdot n\) and \(\rho_j(n)=1/\kappa_j(n)\). The far-field convention below is \(w(r\omega)=r^{-1/2} e^{ikr}(F(\omega,d;k)+O(r^{-1}))\). On any fixed compact normal interval \(J\) inside \(\{\beta>0\}\), the physical boundary-current expansion and stationary phase give
\[
 F_j(\omega,d;\tau)=-\sqrt{\beta\rho_j(n)/2}\,
           e^{-2i\tau\beta h_j(n)}(1+O_J(\tau^{-1})).
\tag{1}
\]
For completeness, the far-field integral multiplies the physical normal trace by \(-e^{i\pi/4}e^{-i\tau\omega\cdot y}/\sqrt{8\pi\tau}\). Its phase is \((d-\omega)\cdot y=-2\beta n\cdot y\); its illuminated stationary point is the unique support point with normal \(n\). The arclength Hessian is \(2\beta\kappa_j>0\). The leading normalized current is \(-2i\beta\), giving the claimed common negative real prefactor. The other stationary point is in the deep shadow, where the normalized current is rapidly decreasing. The remaining integral is rapidly decreasing by nonstationarity and the global derivative estimates for the current. The bounds are uniform on the compact interval and for this finite list. This is the usual specular far-field formula. [Current bounds and derivation](illuminated-rays.md) · [Sini–Nguyen, §5, Eq. (53)](https://www.ricam.oeaw.ac.at/files/reports/11/rep11-28.pdf)

The exact scaling and translation law is
\[
 F_{aD_j+c}(\omega,d;k)
    =\sqrt a\,e^{ik(d-\omega)\cdot c} F_j(\omega,d;ak).
\]
Suppose two members of the class with scales \(a_1,a_2\) give exactly the same measurement. Put \(t=k\min(a_1,a_2)\) and let \(g(n)\) be the difference of their physical support functions. For \(t\) sufficiently large, (1) implies that the principal argument of \(e^{-2ik\beta g(n)}\) is bounded in magnitude by \(C/t\) throughout \(J\), since both leading amplitudes are negative real and the multiplicative corrections lie within \(O(1/t)\) of one. Continuity on the interval then fixes one common integer branch. Taking oscillations eliminates that integer:
\[
            \operatorname{osc}_{n\in J}(\beta(n)g(n))
                  \le C/(k t).
\tag{2}
\]
Only the continuum of observation directions in a single far field is used. Holding a single observation angle fixed would leave an integer phase ambiguity.

## Experiment 2. Promote subwavelength closeness to exact equality

All possible support differences lie in the finite-dimensional real space
\[
               V=\operatorname{span}\{h_1,\ldots,h_M,\cos\theta,\sin\theta\}.
\]
Support functions of positively curved real-analytic ovals are analytic because their inverse Gauss maps are analytic. On \(V\), \(g\mapsto\operatorname{osc}_J(\beta g)\) is a norm if \(J\) has nonempty interior. Indeed extend \(\beta\) globally as the analytic function \(-d\cdot n\). If its product with \(g\) is constant on \(J\), it is constant around the full circle. At a grazing normal the product is zero, hence it vanishes identically. Thus \(g=0\). Finite-dimensional norm equivalence bounds \(\|g\|_\infty\) by a fixed multiple of the left side of (2).

For two convex bodies \(d_H=\|g\|_\infty\) for the Hausdorff metric on their closures. Therefore (2) gives \(k d_H\le C'/t\). The [convex layer theorem](range.md) excludes every distinct equal-data pair at \(k d_H\le j_{0,1}\). Choosing \(t\) sufficiently large proves equality. A simpler positive layer threshold would suffice since \(C'/t\to0\).

For a single smooth reference oval, \(V\) need only be spanned by its support \(h\) and the two translation functions. If \(\beta(Ah+c\cdot n)\) is constant on the entire open illuminated semicircle, continuity at a grazing endpoint gives constant zero. The equation \(h+h''=\rho>0\) on that semicircle forces \(A=0\), then \(c=0\). Exhaust the semicircle by nested compact intervals of nonempty interior. The null spaces of the corresponding oscillation seminorms decrease to zero. Finite dimension implies that one of the compact intervals already gives a genuine norm. Use that interval in (2). This removes analyticity for an entire translation-dilation family without a symmetry assumption.

**What worked.** The error in the geometric-optics phase is \(O(1/t)\). The observed phase carries the additional multiplier \(k\). Norm equivalence converts that second factor into a Hausdorff distance much smaller than one wavelength, within a range in which exact equality is forced. **Where it stops.** In an arbitrary infinite-dimensional analytic family, continuation from an illuminated interval gives no such uniform norm inequality.

## Experiment 3. Eliminate initially small competing scales

Use \(\omega=-d\), which gives \(\beta=1\). For template \(j\), define \(M_j(s)=\sqrt s\,|F_j(-d,d;s)|\). The observed backscatter modulus multiplied by \(\sqrt k\) is exactly \(M_j(ka)\). Formula (1) yields \(M_j(s)\sim\sqrt{s\rho_j(-d)/2}\to\infty\). On every fixed finite interval \(0<s\le T\), all \(M_j\) are bounded. For \(s\) bounded away from zero this is continuity of the exterior problem. At small \(s\) it also follows from the [planar modal estimate](soft-enclosure-modes.md): rescale by \(s\) so the template fits in the fixed dimensionless disk of radius \(9/10\). The weighted outgoing-coefficient bound and finiteness of \(\sum_n(q_n+\eta)^{-1}\) give a common \(\ell^1\) bound on the cylindrical outgoing coefficients by Cauchy–Schwarz. Their fixed-direction far-field coefficient is the sum of these coefficients times unit phases and a fixed constant at normalized wavenumber one. Taking infinity can equivalently be performed in the outgoing far-field Fourier series, whose absolute convergence follows from the same bound. Scaling back gives the asserted boundedness of \(\sqrt s\,|F_j|\).

Choose \(T\) large enough for Experiment 2 and then \(L\) so large that the \(M_j(s)\) for \(s\ge L\) exceed the joint upper bound of all \(M_i(r)\) for \(0<r\le T\). A competing copy giving equal data to a true \(ka\ge L\) must itself have scaled frequency greater than \(T\). Experiment 2 applies.

**What worked.** One magnitude at backscatter excludes every initially small-scale copy, including copies at arbitrary translations. The subsequent angular phase comparison enforces equality. The constants are qualitative and may depend strongly on the reference shapes.

## Experiment 4. Admit an infinite-dimensional open family of analytic shapes

Use the real Banach space of periodic support functions with norm
\[
          \|h\|_{12}=\sum_{n\in\mathbb Z} e^{12|n|}|\widehat h(n)|.
\]
In its open subset \(\mathcal H=\{h:h+h''>0\}\) each \(h\) defines a positively curved embedded analytic convex oval through the support parametrization \(x(\theta)=h(\theta)n(\theta)+h'(\theta)n'(\theta)\). For every fixed incident direction \(d\), a dense open subset of \(\mathcal H\) consists of points with the following neighborhood property: there exists an open neighborhood \(\mathcal U\) of that point and \(k_0(\mathcal U)\) such that **for every \(k\ge k_0(\mathcal U)\), the single-wave map restricted to all of \(\mathcal U\) is injective**. The allowed \(h\)'s in \(\mathcal U\) have no finite Fourier cutoff. Restricting competitors to \(\mathcal U\) is essential to this statement.

Take the fixed normal interval \(J\) of length \(2\pi/3\) centered at \(-d\), so \(\beta\ge1/2\). For each positive integer \(m\), let \(E_m\subset\mathcal H\) consist of supports for which the relative error in (1) has absolute value at most \(m/k\), for all \(k\ge m\) and all \(n\in J\). Each \(E_m\) is relatively closed. At any fixed positive wave number and observation direction, the direct far field is continuous in the \(C^2\) shape topology, and the leading amplitude and phase depend continuously on \(h\) in this analytic norm. An arbitrary intersection of their closed inequalities remains closed. Their union is \(\mathcal H\) by the individual high-frequency expansion. The union of their relative interiors is open dense: apply Baire's theorem in each nonempty open subregion of the Banach open set. Any point in this union admits a bounded open neighborhood \(\mathcal U\subset E_m\) for some fixed \(m\). This establishes uniformity without any assumption about how the usual asymptotic theorem's constants depend on continuously varying shapes.

Suppose \(h_1,h_2\in\mathcal U\) give equal data at \(k\ge 4m\). Exactly as in (2), their difference \(g=h_1-h_2\) satisfies
\[
           \operatorname{osc}_J(\beta g)\le C_m/k^2.
\]
Choose \(c=(\beta g)(\theta_0)\) at a point of \(J\), and put \(H=\beta g-c\). Boundedness of \(\mathcal U\) in the indicated weighted norm gives \(\|H\|_{12}\le C_{\mathcal U}\), since \(\beta\) is a first harmonic. The low-pass trigonometric polynomial \(P_n\) of degree \(n\) formed from \(H\) satisfies
\[
 \|H-P_n\|_\infty\le C e^{-12n},\qquad
 \|H'-P_n'\|_\infty\le C(n+1)e^{-12n},\qquad
 \|P_n\|_{J}\le C_m k^{-2}+C e^{-12n}.
\]

For clarity, an elementary interpolation inequality will suffice:
\[
        \|P_n\|_{\infty}\le (3e)^{2n}\|P_n\|_J.
\]
Indeed \(z^nP_n\) on the unit circle is a polynomial of degree at most \(2n\). Use its \(2n+1\) equally spaced interpolation nodes along \(J\), including both endpoints. If \(L=2\pi/3\), the product of chordal separations from node \(j\) to the others is at least \((L/(\pi n))^{2n}j!(2n-j)!\), since \(|e^{ia}-e^{ib}|\ge2|a-b|/\pi\) for angular distances at most \(\pi\). The corresponding numerator in the Lagrange formula is at most \(2^{2n}\). Summing the reciprocals of the factorials and using \((2n)!\ge(2n/e)^{2n}\) gives \((2\pi e/L)^{2n}=(3e)^{2n}\). Also \(\|P_n'\|_\infty\le n(n+1)\|P_n\|_\infty\) by bounding the modulus of every coefficient by the full-circle supremum.

Taking \(n=\lfloor(\log k)/6\rfloor\) now gives
\[
 \|H'\|_\infty\le C_{\mathcal U}(1+\log k)^2
                       k^{-2+\log(3e)/3}=o(1/k),
\]
because \(\log(3e)<3\). In fact the decay exponent is approximately \(-1.3005\). For any angle take a nearest zero \(\theta_*\) of \(\beta\), at distance at most \(\pi/2\). Since \((\beta g)(\theta_*)=0\), division by \(|\beta(\theta)|\ge 2|\theta-\theta_*|/\pi\) gives \(\|g\|_\infty\le(\pi/2)\|H'\|_\infty\), including the zeros by continuity. Thus uniformly throughout \(\mathcal U\) every equal-data pair has \(k d_H=o(1)\), and the convex layer argument proves equality for all large single \(k\).

**What worked.** The fixed strip width yields enough quantitative analytic continuation from one illuminated observation arc to cross the exact wavelength-scale separation threshold, even while infinitely many independent shape coefficients vary. Smooth perturbations of arbitrarily high Fourier order inside the admissible analytic ball are covered by the same \(k_0\). Baire's theorem supplies deterministic open comparison neighborhoods, with no probability distribution on shapes.

**Where it stops.** The proof establishes uniform specular estimates on a dense union of neighborhoods, without supplying their radii or an explicit \(k_0\). It does not assert that every pair in the union lies in one common neighborhood. The fixed positive strip width and its numerical choice are part of this theorem. A different continuation estimate could lower the width required.
