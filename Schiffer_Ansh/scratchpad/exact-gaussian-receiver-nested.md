# Exact focused receivers separating nested soft walls at one fixed illumination

Use one traveling incident plane \(I=e^{ikd\cdot x}\). Normalize its measured full far-field column in three dimensions to \(Q(\theta)=\int_{\partial D}e^{-ik\theta\cdot x}q_D(x)\,dS\), with \(q_D=\partial_{\nu_D}U_D\) and \(\nu_D\) pointing out of the solid. Thus \(Q=-4\pi F\) when the outgoing field is \(e^{ikr}F/r+O(r^{-2})\). For any complex receiver density \(g\), define
\[
       v_g(x)=\int_{S^2} e^{-ik\theta\cdot x}g(\theta)\,d\theta,\qquad
       L(g)=\int_{S^2}Q(\theta)g(\theta)\,d\theta .
\]
The data give \(L(g)\) without a second illumination. Every candidate \(K\) must produce \(L(g)=\int_{\partial K}q_Kv_g\). These are bilinear conventions, with every complex conjugation in the designed density included explicitly. The same argument works in other dimensions with their standard far-field normalization.

## 1. Beam design and exact leakage

At concentration \(\alpha>0\), target \(x_0\) and axial unit vector \(s\), choose
\[
    g(\theta)=\frac{\alpha}{4\pi\sinh\alpha}
                         e^{\alpha s\cdot\theta+ik\theta\cdot x_0}.
\]
Its exact total variation is one. With \(z=s\cdot(x-x_0)\), \(\rho=|(x-x_0)-zs|\),
\[
            v_g(x)=\frac{\alpha\sinh\zeta}{\zeta\sinh\alpha},\qquad
         \zeta^2=(\alpha-ikz)^2-k^2\rho^2 .
\]
The quotient is entire in \(\zeta^2\), with its removable value at zero. The real directional integral of a plane exponential is \(\sinh|\xi|/|\xi|\); analytic continuation of its power series in \(\xi\cdot\xi\) proves the displayed formula. Near the axis its paraxial expression for large \(\alpha\) has waist \(\sqrt{\alpha}/k\), angular spread \(1/\sqrt\alpha\), and amplitude approximately
\[
       \frac{\alpha}{\alpha-ikz}\exp\!\left[-ikz-
                             \frac{k^2\rho^2}{2(\alpha-ikz)}\right].
\]
Only the exact expression is used in inequalities. For a region with \(\rho\ge R_\perp\), \(|z|\le L_\parallel\), and \(D_*=\sqrt{k^2R_\perp^2-\alpha^2}>0\),
\[
              \sup |v_g|\ \le\
       \frac{\alpha}{\sinh\alpha}\,
       \frac{\cosh(\alpha k L_\parallel/D_*)}{D_*}.                         \tag{1}
\]
Indeed \(|\zeta|\ge D_*\), and the real part of a square root of \(-s_0^2-2i\alpha kz\) has magnitude at most \(\alpha k|z|/s_0\), with \(s_0=\sqrt{k^2(\rho^2+z^2)-\alpha^2}\ge D_*\). Finally \(|\sinh(x+iy)|\le\cosh x\). This is a rigorous transmission bound for the receiver anywhere on the whole unknown inner wall.

## 2. An inner-density bound for arbitrary candidate geometry

Let a compact test region \(E_0\Subset E\) contain the trial obstacle \(K\), where \(E\) has smooth boundary and \(\lambda_1^D(E)>k^2\). Its Dirichlet Green function \(G_E(z,x)\) for \(-\Delta-k^2\) and its Poisson kernel are positive. Let \(H\) solve \((\Delta+k^2)H=0\) with boundary \(|U_K|\) on \(\partial E\). If a candidate supported in \(E_0\) explains \(Q\), its total field on this surface is known by continuation through the exterior of \(E_0\), when connected to infinity there. Failure of that continuation is already an exclusion. Alternatively any independent upper bound on the corresponding positive Poisson integral can replace \(H(z)\).

As a distribution in \(E\), the zero-extended modulus \(w=|U_K|1_{E\setminus K}\) satisfies \((\Delta+k^2)w\ge |q_K|\,dS_{\partial K}\). Inside the fluid this is the real modulus inequality for a complex Helmholtz solution, including its nodal set. On regular wall points its inward-to-fluid modulus derivative is \(|q_K|\) by the Dirichlet condition. One proof on the whole wall is positive regularization \(\sqrt{|U|^2+\tau^2}-\tau\), Kato in the fluid, weak convergence to a nonnegative measure, then exhaustion of open patches of nonzero conormal on which the normal slopes of \(|U|\) have their stated limit. On the rest the requested wall mass is zero. Positivity of the Green operator and equal exterior trace give
\[
         w(z)+\int_{\partial K}G_E(z,x)|q_K(x)|\,dS\ \le H(z).
\]
Thus, for every candidate of any component count, boundary area, reach, and shape in \(E_0\),
\[
               |L(g)|\le H(z)\sup_{x\in E_0}
                                         \frac{|v_g(x)|}{G_E(z,x)} .        \tag{2}
\]
An occupied core may also be removed from \(E\) if the candidate is known to contain it: use zero modulus on that core's boundary, and include all uncertain source support in \(E_0\). Subcriticality refers to \(E\), which can have a large diameter if sufficiently narrow.

In three dimensions for \(E=B_R(0)\), \(kR<\pi\), the origin formulas are
\[
  G_E(0,x)=\frac{\sin(k(R-|x|))}{4\pi |x|\sin(kR)},\qquad
          H(0)=\frac{kR}{\sin(kR)}\operatorname{avg}_{\partial B_R}|U_K|.
\]
The radial Green function decreases strictly on \((0,R)\): the derivative's negative numerator is \(kr\cos(k(R-r))+\sin(k(R-r))\), initially positive and with derivative \(k^2r\sin(k(R-r))>0\). For \(E_0\subset\bar B_b\) the resulting estimate is
\[
 |L(g)|\le\frac{4\pi kRb}{\sin(k(R-b))}
              \operatorname{avg}_{\partial B_R}|U_K|\,\sup_{E_0}|v_g|.      \tag{3}
\]

One can avoid continuation for **all** candidate shapes. For \(kb<kR<\pi/2\), let \(T_R\) be the outgoing exterior sphere Dirichlet-to-Neumann map and \(f=(\partial_\nu-T_R)I\). Its eigenvalues satisfy \(\operatorname{Re}T_R\le-1/R\), since \(|r h_\ell^{(1)}(kr)|^2\) is a positive polynomial in \(r^{-2}\). The lowest Robin eigenvalue of \(B_R\) with coefficient \(1/R\) is \(\pi^2/(4R^2)\), from the positive radial eigenfunction. Test the total-field variational equation in \(B_R\setminus K\) with \(\bar U_K\), extending by zero into the obstacle. The real Robin form bounds the mass term and contains \(R^{-1}\|U_K\|_{L^2(\partial B_R)}^2\), so
\[
   \operatorname{rms}_{\partial B_R} U_K\le
       \frac{R\,\operatorname{rms}_{\partial B_R} f}{1-4k^2R^2/\pi^2},
   \qquad R^2\operatorname{rms}^2 f
        =(kR)^{-2}\sum_{\ell\ge0}(2\ell+1)|h_\ell^{(1)}(kR)|^{-2}.
                                                                            \tag{4}
\]
The second identity is the Wronskian applied to the known incoming plane wave. This uniform forward bound requires no information about the true outer solid, including when that solid intersects the sampling sphere.

## 3. At arbitrary size for a buried star-shaped candidate

For a known true outer \(D\) define \(B_D(c)=\int_{\partial D}h_D |q_D|^2\), \(h_j=(x-c)\cdot\nu_j\). In a strict equal-data nesting, the global traveling-wave equality identifies the two shell-wall conormals with their respective native conormals. The shell Pohozaev formula then gives
\[
         B_K(c)+2k^2\int_{D\setminus\bar K}|U_K|^2=B_D(c).
\]
Here \(B_K(c)\ge0\) for a star center \(c\). If \(h_K>0\), weighted Cauchy gives the directional test \(|L(g)|^2< B_D(c)\int_{\partial K}|v_g|^2/h_K\) whenever \(v_g\) is nonzero in the weighted norm. A geometry-uniform version needs no lower bound on \(h_K\): the harmonic extension of the phase of the shell's conormal, or the integrated modulus inequality, gives \(\int_{\partial K}|q_K|+\int_{\partial D}|q_D|\le k^2\int_{D\setminus K}|U_K|\). Consequently
\[
 |L(g)|\ \le\
    \left(k\sqrt{|D|B_D(c)/2}-\int_{\partial D}|q_D|\right)
                                                     \sup_{E_0}|v_g| .       \tag{5}
\]
The simpler budget dropping the subtracted outer flux also suffices. The pressure and two-wall mass calculation are [the existing nested-shell virial identities](nested-soft-double-flux.md). The new feature is pairing this uniform inner-source budget with a directed, focused measurement and its exact leakage on the candidate region. Individual shell eigenstates satisfy the shell Green identity but need not produce this fixed measured number for the traveling wave.

## 4. Two strict positive tests with a single measured column

Scale \(k=1\), take a true sphere of radius \(A\), \(s=d\), \(x_0\perp d\), and set \(|x_0|^2=\alpha^2+w^2\), \(w>0\). Plane-wave spherical harmonics, the Dirichlet sphere solution and the boundary Wronskian give
\[
 L(g)=-4\pi i\,\frac{\alpha}{\sinh\alpha}\,S,\qquad
 S=\sum_{\ell=0}^\infty (2\ell+1)
       \frac{j_\ell(A)}{h_\ell^{(1)}(A)} j_\ell(w)W_\ell(\alpha/w).
\]
The sign of the overall pure imaginary prefactor changes if the native conormal convention is reversed. To evaluate the angular integral use the spherical exponential expansion at the complex vector \(\alpha d+ix_0\) with square \(-w^2\). Its regular modified Bessel mode is \(i^\ell j_\ell(w)\), and \(P_\ell(-i\alpha/w)=(-i)^\ell W_\ell(\alpha/w)\). Thus \(W_0=1,W_1=t,\ (\ell+1)W_{\ell+1}=(2\ell+1)t W_\ell+\ell W_{\ell-1}\), \(t=\alpha/w\). The positive real factor \(\operatorname{Re}(j_\ell/h_\ell)=j_\ell^2/|h_\ell|^2\) gives a certified measured lower bound. For \(l(l+1)>w^2\) the remaining \(j_\ell(w)\) are positive, from their regular ODE for \(t j_\ell(t)\) and its positive initial leading coefficient.

* **Arbitrary candidate geometry.** Take \(A=9/2,\ \alpha=w=3,\ |x_0|=\sqrt{18},\ E_0=\bar B_{1/3}(0)\). The focus is inside the outer sphere and the beam axis misses the entire candidate core. After division by \(4\pi\alpha/\sinh\alpha\), the measured real coefficient satisfies \(\operatorname{Re}S>7\). Every candidate in \(E_0\) would force \(|S|<1\) by (1), (3), and (4) with \(R=1\). Indeed \(D_*>5/2,\ \alpha b/D_*<2/5,\ \cosh(2/5)<11/10,\ \sin(2/3)>3/5\); the explicit sum in (4) is \(<4\), implying \(\operatorname{rms}U_K<4\). Independently the continued outer-sphere solution on \(R=14/5\) gives \(|S|<5/2\) via (3) alone. The angular rms there is \(<18/5\). This class contains a true shell resonance: the real Dirichlet determinant \(j_1(b)y_1(A)-y_1(b)j_1(A)\) has opposite signs at \(1/4\) and \(3/10\); an intermediate radius gives \(k^2=1\) with the three degree-one cavity modes. Every shape in the core nevertheless fails this single receiver test. The \(R=1\) bound depends only on the incident field and candidate enclosure, so the strict measured gap persists for arbitrary sufficiently small smooth nonspherical deformations of the true outer sphere, by ordinary continuous dependence of the far field.
* **Candidates with arbitrary source-wall area at larger size.** Take \(A=32,\ \alpha=15,\ w=20,\ |x_0|=25,\ E_0=\bar B_4(0)\). Allow every smooth \(K\subset E_0\) star-shaped about any one of its own points. Orthogonality gives \(B_D(0)=4\pi A^{-1}\sum (2\ell+1)|h_\ell^{(1)}(A)|^{-2}\); the star center can increase this by at most \(1+4/A\). Use (1) and the coarser form of (5). The measured \(\operatorname{Re}S\) exceeds 1,633,398, whereas the universal candidate budget is below 31,740. Their squared separation exceeds 2,648. A concentric inner radius \(3<b<4\) also gives a genuine degree-one cavity resonance: the phase \(r-\arctan r\) strictly increases, and \(32-\arctan 32-9\pi\) lies strictly between its values at \(3\) and \(4\). The test does not require the true state to have any coherent phase on a selected wall patch. Its observed complex angular projection already accounts for all such cancellation.

The [exact rational arithmetic checker](gaussian-receiver-star-check.py) encloses the spherical Bessel values by the finite rational recurrence for \(e^{-ir}h_\ell(r)\) and certified Taylor intervals for the trigonometric factors. The positive-polynomial identity for \(|rh_\ell(r)|^2\) follows from the finite spherical Hankel formula, with coefficient of \(r^{-2j}\) given by \((2j)!(\ell+j)!/[(j!)^2(\ell-j)!2^{2j}]\). It gives the ratio bound for the rms radial tail. The label “measured” in the numerical controls means the original sphere's exact one-plane-wave far-field column generated by that analytic forward solution. No additional incident beams are used.

**What worked.** The one measured angular functional, the exact receiver leakage, and a separate upper bound on the total candidate boundary source give a deterministic strict contradiction. Two independent upper bounds allow arbitrary solid geometry on a subcritical test region and arbitrary frequency/size for a star-shaped candidate. **What fails.** Gaussian localization by itself cannot bound the buried-wall source or prevent cancellation of the outer pairing. The proof checks the actual measured pairing, and a small value may leave a candidate undecided. The tests exclude specified nested families; a conclusion for all strict inner obstacles would require additional control on every possible source region.

## 5. Optimal finite sums of Gaussian receivers

The tests above provide a compact source region \(E_0\), weight \(a(x)\ge0\) and budget \(M\). Each physically allowed inner source is \(q_KdS=a(x)d\sigma(x)\) for a complex measure with \(\|\sigma\|_{\rm TV}\le M\). For (2) put \(a=1/G_E(z,\cdot)\), continued by zero at an interior pole \(z\), and \(M=H(z)\). A uniform unweighted budget has \(a=1\). For any continuous such \(a\) this model has the exact dual formula
\[
 M_{\min}=\sup_g\frac{|L(g)|}{\|a\,v_g\|_{C(E_0)}}
   =\min\Big\{\|\sigma\|_{\rm TV}:\quad
       Q(\theta)=\int_{E_0}e^{-ik\theta\cdot x}a(x)\,d\sigma(x)
                         \ \text{for all }\theta\Big\}.
\]
An empty feasible set has value \(+\infty\), as does a numerator nonzero on a zero denominator. The supremum may be restricted to finite complex linear combinations of the exact Gaussian densities in §1, at any one fixed \(\alpha>0,s\) and with focal points in any real open ball. Indeed these densities span densely in \(L^2(S^2)\): an orthogonal density gives a Herglotz wave, after multiplication by a nowhere-zero smooth angular factor, vanishing throughout that open set. Helmholtz continuation and Fourier injectivity force the density to vanish. If the displayed supremum is finite, \(a v_g\mapsto L(g)\) is a well-defined bounded linear functional on its image in \(C(E_0)\); extend it with unchanged norm by complex Hahn–Banach and represent by a finite measure. Fubini and density of the receivers enforce the entire displayed angular equality, while every candidate measure gives the reverse bound. In particular *whenever this geometry-plus-source-budget model can be separated at all*, finitely many coherent Gaussian receiver weights already separate it strictly. A feasible measure need not be a physical obstacle conormal.

For a trial finite sum \(g\) the actual measured value \(L(g)\) automatically includes cancellation from different receiver terms and from the outer wall. An angular \(L^2\) data error bounded by \(\delta\) costs at most \(\delta\|g\|_2\). A spatial \(h\)-net in \(E_0\) gives the upper bound
\[
 \|a v_g\|_{\infty,E_0}\le
 \max_{\rm net}|a v_g|+
          (\|a\|_\infty kh+\omega_a(h))\|g\|_1
\]
from \(|\nabla v_g|\le k\|g\|_1\) and the modulus of continuity \(\omega_a\). These two error bounds give a finite certificate of a strict measured separation without a paraxial discretization assumption.

**What worked.** The complete finite-beam family exhausts the exact dual test for a bounded source measure on the proposed core. A single well-placed receiver already suffices in the two physical examples. **Limit.** The dual formula detects absence of a source with the given budget. It cannot replace a forward bound or impose the nonlinear Dirichlet condition on feasible measures.

## 6. A fixed-frequency limitation on concentrating the receiver

Normalize \(\|g\|_1=1\). If \(|v_g(x_0)|=1\), equality in the triangle inequality makes the receiver phases align at \(x_0\). Up to one fixed phase, \(v_g(x_0+y)=\int e^{-ik\theta\cdot y}\,d\mu(\theta)\) for a probability measure. In particular \(|v_g(x_0+y)|\ge\cos(k|y|)\) when \(k|y|<\pi/2\). This applies to the exact Gaussian in §1. A normalized focus on the outer wall cannot be simultaneously dark at an inner wall point that close to the focus.

Even if the focus only has strength \(0<\beta<1\), uniform suppression on a ball \(B_r(c)\) has a positive lower bound at fixed \(k\) and \(R=|x_0-c|>r\). On the line through \(c,x_0\) take the \(m+1\) Chebyshev extremal nodes \(t_j=r\cos(j\pi/m)\) and interpolate the restriction of \(v_g\) by its degree-\(m\) polynomial. The Lagrange coefficients at \(R>r\) have alternating signs, and their absolute values sum to \(T_m(R/r)\) by interpolation of the alternating nodal values of the Chebyshev polynomial. All directional derivatives of order \(m+1\) have modulus at most \(k^{m+1}\), so the divided-difference integral gives the complex interpolation error at most \([k(R+r)]^{m+1}/(m+1)!\). Thus
\[
 \sup_{B_r(c)}|v_g|\ge
 \frac{\beta-[k(R+r)]^{m+1}/(m+1)!}{T_m(R/r)}
 \qquad\text{whenever }|v_g(x_0)|\ge\beta .
\]
Taking any \(m\ge1\) with positive numerator gives an explicit floor. Smaller inner fields at the same focus strength require a growing angular weight norm and higher noise sensitivity, or a change of geometry or frequency. This limit concerns the receiver alone; it does not preclude the strict positive data tests above.
