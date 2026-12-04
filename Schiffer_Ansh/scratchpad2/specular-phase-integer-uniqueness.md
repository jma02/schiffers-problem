# One prescribed plane wave identifies a convex planar profile among all similarities of finitely many profiles at high frequency

The forward-angle estimate and phase comparison in this research proof await independent review.

Let \(D,H_1,\ldots,H_N\) be fixed bounded planar sound-soft convex bodies with smooth boundaries of strictly positive curvature. Fix the incident direction \(d\). For all sufficiently large \(k\), if \(K=z+\lambda O H_j\), \(z\in\mathbb R^2,\ \lambda>0,\ O\in O(2)\), has the same complex far field as \(D\) at that single incidence, then \(K=D\). The onset is uniform in \(d\) when \(D\) has analytic boundary. Each pose and scale may depend on frequency. The conclusion concerns the filled shapes, allowing different parameters to describe the same body.

The quantitative part is independent of exact equality. For these same families there exist positive constants \(c,C,C_0\) such that
\[
 \sup_{\omega\in S^1}|F_D(k;\omega,d)-F_K(k;\omega,d)|\le c k^{-1/6}
 \quad\Longrightarrow\quad
 |h_D(n)-h_K(n)|\le \frac{C}{k\beta},\qquad
 \beta=-n\cdot d\ge C_0 k^{-1/3}.
\]
Here \(h\) is support in the laboratory coordinates and the far field multiplies \(e^{ikr}/\sqrt r\). The constants in this quantitative implication can be uniform in \(d\) even for smooth \(D\). In particular, a difference exceeding \(C/k\) at the upstream support yields a complex receiver discrepancy larger than \(ck^{-1/6}\). The exact uniqueness conclusion also uses the zero-free inward continuation on the illuminated part of the true wall.

## 1. The angular phase from the native pressure

First restrict rival scales to a fixed compact subinterval of \((0,\infty)\). Write \(q=\partial_\nu U\), \(b=k^{-1}e^{-ikd\cdot y}q\) and \(A=(-d\cdot\nu)_+\). The real physical conormal estimate for a fixed strictly positively curved smooth wall is \(\|b+2iA\|_{L^1(ds)}\le C k^{-2/3}\). The constants are uniform over incident directions on each fixed profile. Rigid motions and the compact scale range give common constants, with no bound on translation. [Planar conormal estimate](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/fresnel-confinement-of-planar-rivals.md) and [joint direction uniformity](convex-rival-confinement-at-the-glancing-scale.md)

Use the exact receiver \(\omega=d+2\beta n\), put \(t=2k\beta\). The layer formula for \(F\) is \(C_k\int b(y)e^{-it n\cdot y}\,ds\), where \(C_k\) is common to every body, \(|C_k|=c_*\sqrt k\). At the support point \(y_n\) the curvature is \(\kappa_n\) and \(A=\beta\). At the opposite stationary point \(A=0\). Uniformly in \(d,n\), for \(t\ge1\),
\[
 \int A(y)e^{-it n\cdot y}\,ds
 = e^{-it h(n)+i\pi/4}\,\beta\sqrt{\frac{2\pi}{t\kappa_n}}+O(t^{-1}). \tag{1}
\]

For the uniform remainder, use Morse coordinates on fixed-size charts at the two stationary points and a nonstationary partition away from them. The arclength derivative of \(A\) has uniformly bounded variation because there are only two switching points, and the uncut smooth amplitude has bounded first two derivatives. The same holds after the smooth chart Jacobians and cutoffs. In either stationary chart split the effective amplitude as \(a(0)\chi(z)+z G(z)\), with \(\chi=1\) near zero. The compactly supported quotient \(G\) has uniformly bounded variation. Indeed, for \(E=a-a(0)\chi\), the identity \(E(z)/z=\int_0^1 E'(uz)du\) gives the uniform bound on either half interval, including the possible jump at zero. Integration against \(ze^{\pm it z^2/2}\) costs \(O(t^{-1})\) by Stieltjes integration by parts. The constant term gives the usual quadratic Fresnel integral. The nonstationary region costs \(O(t^{-1})\) by ordinary integration by parts. Translating the curve only multiplies its integral by a constant phase.

Relative to the leading term of the exact far field, the two errors from (1) and the native pressure are bounded by
\[
 C\left((k\beta^3)^{-1/2}+k^{-1/6}\beta^{-1/2}\right).
\]
Consequently the approximation has relative error below \(1/20\) throughout the connected support-normal arc \(\beta\ge C_0 k^{-1/3}\) for a sufficiently large fixed \(C_0\). The physical leading amplitude has modulus comparable to \(\sqrt\beta\), with the same constant phase factor for every body. The stipulated noise is at most another \(1/20\) of the smaller leading amplitude on this arc after reducing \(c\). The two leading phases therefore differ, modulo \(2\pi\), by less than one radian. By continuity there is one integer \(j\) on the entire arc such that
\[
 |2k\beta(h_D(n)-h_K(n))-2\pi j|<1. \tag{2}
\]

## 2. Bounding the integer without knowing either position

Parametrize the illuminated support semicircle by its angle \(\theta\) from one grazing endpoint, so \(\beta=\sin\theta\). For \(s=2C_0 k^{-1/3}\), all three normals at \(s,2s,3s\) lie in (2) when \(k\) is sufficiently large. For the support difference \(H=h_D-h_K\), the elementary radius-of-curvature identity gives \(H''+H=\rho_D-\rho_K\), with the right side uniformly bounded. In particular
\[
 H(s)-2\cos(s)H(2s)+H(3s)
   =\int_{-s}^s\sin(s-|v|)(\rho_D-\rho_K)(2s+v)\,dv=O(s^2).
\]
This difference annihilates every translation exactly. Insert (2). The first two coefficients of \(j\) cancel because \(2\cos(s)/\sin(2s)=1/\sin s\). Therefore
\[
 \left|\frac{\pi j}{k\sin(3s)}\right|\le C s^2+\frac{C}{ks},
 \qquad |j|\le C(1+ks^3)\le C'.
\]
Equation (2) gives the stated support bound. Retaining only fixed-angle specular estimates would leave the integer uncontrolled on the scale needed here.

## 3. Removing the scale prior and excluding an exact rival

At the single backward receiver \(\omega=-d\), (1) and the native pressure estimate give uniform upper and strictly positive lower constants for \(|F_H(T;-d',d')|\) at large \(T\), on each of the finitely many fixed profiles and all \(d'\). At bounded scaled frequency one has \(\sup_{0<T\le T_0,\omega,d'}\sqrt T|F_H(T;\omega,d')|<\infty\). For completeness the scaled-frequency-zero statement follows from the augmented planar layer system. The single-layer boundary operator is \(S_0+\alpha_T J+o(1)\), \(J\sigma=\int\sigma\), \(|\alpha_T|\to\infty\). Adjoining \(b=\alpha_TJ\sigma\) gives the invertible static limit \((\sigma,b)\mapsto(S_0\sigma+b,J\sigma)\). Thus \(\|\sigma\|_{H^{-1/2}}\) stays bounded uniformly in the incident direction, and the far field costs \(O(T^{-1/2})\). For intermediate positive \(T\) use continuity of the physical scattering solution. [Augmented logarithmic layer inverse](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/complex-incidence-shape-projection.md)

Translations preserve the far-field modulus. Scaling and rotation give \(|F_K(k;\omega,d)|=\sqrt\lambda\,|F_{H_j}(k\lambda;O^{-1}\omega,O^{-1}d)|\). If \(k\lambda\le T_0\), the rival backward amplitude is \(O(k^{-1/2})\), inconsistent with the true positive lower bound for near-matching columns. If \(k\lambda>T_0\), both fixed-profile backward amplitudes lie between fixed positive constants. Near-matching forces \(\lambda\) into a fixed compact subinterval of \((0,\infty)\). This justifies use of Sections 1–2 with unrestricted initial scale.

For an exact match (2) now yields \(|h_D(-d)-h_K(-d)|\le C/k\). The true illuminated wall's support-clearance theorem, applied only at its strictly illuminated upstream point, says that every matching rival which does not share \(D\) as a component satisfies \(h_D(-d)-h_K(-d)>\log(k)/k\) at sufficiently large \(k\). That theorem covers protruding rivals as well as strictly buried ones. These inequalities are incompatible. A connected rival sharing \(D\) as a whole component is \(D\). The host clearance is valid for each prescribed \(d\) on a fixed smooth host, with uniform onset over \(d\) for an analytic host. [Upstream support alternative, Section 5](all-dimensional-grazing-shadow-clearance.md)

The phase argument also applies to any family having common upper and lower curvature bounds, uniform stationary-chart bounds as in (1), and a common physical \(L^1\) conormal estimate as in Section 1. A possible sequence of distinct matching convex rivals at arbitrarily high frequencies must escape such uniform controls. This proof supplies no bound on the derivatives or the native conormal constants of arbitrary frequency-dependent convex rivals. The support estimate is stable for the stated receiver noise. The final exclusion of an actual competitor uses exact data and gives no noise threshold for separating different arbitrarily close shapes.
