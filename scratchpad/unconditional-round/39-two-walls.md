# Opposite incident atoms as limits of a two-dimensional space on two walls

Fix a planar wavenumber \(k>0\) and unit direction \(d\). There are pairs of genuinely scattering nested disks with exactly two compatible native fields, and a fixed observation origin in the discrepancy annulus, with the following properties as the pairs vary.

- The two compatible incident fields \(P_m^\pm\) converge to \(e^{\pm ikd\cdot x}\) locally uniformly on the complexified plane. They obey the sharp common bound \(|P_m^\pm(x+iy)|\le e^{k|y|}\). Their smooth angular densities converge to the two opposite atoms strongly in every \(H^{-s}(S^1)\), \(s>1/2\).
- The physical total fields for these incidences converge to the same respective planes, uniformly on real balls of unbounded radii contained in the discrepancy annuli. The incoming field of the conjugate of the first total field equals the second incidence times a unimodular scalar tending to one. The two common scattered far fields are nonzero at every stage and tend to zero in \(C^\infty(S^1)\).
- For the explicit real native basis below, every strictly positive signed sample certificate from [the constant-intensity test](32-constant-intensity.md) using points in those growing balls has least eigenvalue tending to zero if the sum of absolute weights is at most one.

In particular, simultaneous type-\(k\) bounds and approximation of both opposite incident atoms, even with access to observations throughout growing portions of the chamber, admit this behavior on actual walls. Each pair separates every exact incident plane. The pairs and their enclosures vary. A second choice of radii preserves a nonzero far-field modulus in every observation direction and a nonzero limiting complex forward value. Its far fields tend to zero distributionally. The statement gives no positive conclusion or counterexample for the exact atom and a fixed pair. The [moving-circle construction](11-atom-tail.md) has a three-dimensional compatible space and approximates an atom by moving observations away from the chamber of a fixed pair.

## The walls and their exact dimension

Rotate coordinates so that \(d=e_2\). Write \(x_m=j'_{m,1}\), the first positive maximum location of \(J_m\), and \(M_m=J_m(x_m)\). Center both disks at \(c_m=(-x_m/k,0)\), and write \((r,\theta)\) for polar coordinates about \(c_m\). Choose one dimensionless inner radius \(A\in(0,1/4)\) as below. With \(t_m=J_m(A)/Y_m(A)\), the real radial solution \(R_m(s)=J_m(s)-t_mY_m(s)\) vanishes at \(A\). Let \(B_m\) be its first subsequent zero. The physical radii are \(A/k,B_m/k\).

The same \(A\) works simultaneously for all positive integers \(m\) to make the annular eigenspace at \(k^2\) exactly the angular doublet of order \(m\). Indeed \(B_m(A)\) is real analytic for \(A>0\) by simple zeros and analytic dependence of the solution with initial values \(0,1\) at \(A\). For fixed \(\ell\ne m\), \(\ell\ge0\), evaluate that order's solution with the same initial values at \(B_m(A)\). This analytic function does not vanish identically. As \(A\to\infty\), the width \(B_m(A)-A\) tends to \(\pi\) by Sturm comparison after transforming the radial equation to the interval Schrödinger equation with potential \((m^2-1/4)/s^2\). For fixed \(\ell\), the second Dirichlet eigenvalue on this interval then tends to 4, whereas its first strictly increases with angular order by the variational principle. Order \(m\) already has first eigenvalue 1. Exclude the countable union of the discrete zero sets in \(A\). Restriction embeds the compatible space in this eigenspace. Both separated modes give compatible native pairs by radial extension, hence the dimension is exactly two. [Restriction argument](common-sphere-test.md)

For large \(m\), \(t_m<0\) and
\[
0<|t_m|=O\left(\frac{(A/2)^{2m}}{m!(m-1)!}\right).
\]
On \((A,j_{m,1})\), the Wronskian gives \((R_m/J_m)'=-2t_m/(\pi s J_m^2)>0\). At \(j_{m,1}\) the two Bessel functions cannot both vanish. Thus \(B_m>j_{m,1}\). The standard turning-point estimates give \(x_m=m+\alpha' m^{1/3}+O(m^{-1/3})\), \(j_{m,1}=m+\alpha m^{1/3}+O(m^{-1/3})\), and \(M_m\asymp m^{-1/3}\), with \(0<\alpha'<\alpha\). Consequently the entire laboratory ball \(k|x|\le L_m\) lies strictly inside the discrepancy annulus whenever \(L_m\to\infty\) and \(L_m=o(m^{1/3})\). [Bessel zeros at large order](https://dlmf.nist.gov/10.21#vii) and [Bessel large-order expansions](https://dlmf.nist.gov/10.19)

## Incidence, reversal, and the scattering tails

Set
\[
 P_m^\pm=J_m(kr)e^{\pm im\theta}/M_m,
 \qquad U_m^\pm=\frac{R_m(kr)e^{\pm im\theta}}{(1-it_m)M_m}.
\]
Because \(R_m=(1-it_m)J_m+it_mH_m^{(1)}\), the difference \(U_m^\pm-P_m^\pm\) is outgoing, and both walls are Dirichlet for \(U_m^\pm\). Also \(\overline{U_m^+}=(1-it_m)U_m^-/(1+it_m)\). The common far fields are nonzero multiples of \(e^{-ik\omega\cdot c_m}e^{\pm im\arg\omega}\). Their \(C^j\) norms are \(O_j(m^{j+1/3}|t_m|)\) at fixed \(k\). Every exact incident plane separates the disks since its angular measure is singular and the entire compatible incident space is spanned by these two smooth Herglotz densities.

With normalized angular measure and \(\omega(\varphi)=(\cos\varphi,\sin\varphi)\), those densities are
\[
 h_m^\pm(\varphi)=i^{-m}M_m^{-1}
             e^{i x_m\cos\varphi\,\pm\,im\varphi}.
\]
Jacobi–Anger gives \(Hh_m^\pm=P_m^\pm\), including \(P_m^\pm(0)=1\). The pair of real native modes \(R_m(kr)(\cos m\theta,\sin m\theta)/M_m\) therefore has regular parts
\[
 z_m=(1-it_m)\left((P_m^++P_m^-)/2,
                         (P_m^+-P_m^-)/(2i)\right)^t.
\]
Both extend entire, and their imaginary parts on real space are \(-t_m\) times their real parts. Their limiting singular distributions are the standing cosine and sine combinations of the opposite atoms.

## Estimates in the discrepancy chamber and in angular frequency

For positive \(m\), \(\sup_{s\ge0}|J_m(s)|=M_m\). The function increases from zero to its first maximum \(x_m>m\). Thereafter \(Q=1-m^2/s^2>0\), and the Bessel equation makes \(J_m^2+(J'_m)^2/Q\) nonincreasing. In particular \(|P_m^\pm|\le1\) on the whole real plane. For a real point and unit vector, restrict the Herglotz integral to their complex line. In the upper half-plane, multiplication by \(e^{ik\zeta}\) gives a bounded analytic function whose real boundary modulus is at most one. The bounded maximum principle, also applied with the opposite orientation, proves \(|P_m^\pm(x+iy)|\le e^{k|y|}\).

On \(k|x|\le L_m\), the radial argument \(s=k|x-c_m|\) satisfies \(|s-x_m|\le L_m\), and
\[
 m\theta=kx_2+O(L_m m^{-2/3}+L_m^2/m).
\]
Integrate \((sJ'_m)'=-sQJ_m\) from \(x_m\), where \(J'_m=0\), using \(|Q|=O(m^{-2/3})\) on this interval. This gives \(J_m(s)/M_m=1+O(L_m^2m^{-2/3})\). In the same transition interval \(|Y_m(s)|=O(m^{-1/3})\) by the uniform Airy expansion. Thus \(P_m^\pm\) and \(U_m^\pm\) both converge uniformly to the respective planes on these balls. Normality and uniqueness of analytic continuation give compact-open convergence of the entire \(P_m^\pm\) on \(\mathbb C^2\). [Bessel transition region](https://dlmf.nist.gov/10.19#iii)

For the angular norm, all Fourier coefficients of both \(h_m^\pm\) are bounded uniformly in their Fourier index and \(m\). Indeed, after adding any integer linear phase, the angular integral without \(M_m^{-1}\) is \(O(x_m^{-1/3})\), by partitioning the circle into finitely many arcs where either the second or third derivative of \(x_m\cos\varphi\) has magnitude at least \(c x_m\), and applying the van der Corput estimate there. Convergence of each coefficient to that of \(\delta_{\pm d}\) follows from uniform physical convergence on a fixed laboratory circle of radius \(0<r_0<1/k\), where every regular radial factor \(J_{|j|}(kr_0)\) in the angular Fourier series is nonzero. Dominated summation proves the asserted strong convergence in \(H^{-s}\). For any fixed smooth test supported away from \(\pm d\), repeated integration by parts even gives pairing \(O_N(m^{-N})\) for every \(N\). The incoming densities nevertheless have constant absolute value \(M_m^{-1}\asymp m^{1/3}\), so their total variations diverge.

For a sample certificate take real weights with \(\sum a_j=0\), \(\sum|a_j|\le1\), and \(k|x_j|\le L_m\). The unit test vector \(c=(1,-i)^t/\sqrt2\) gives \(|c^*z_m|^2=(1+t_m^2)|P_m^+|^2/2\). Its variation from its value at zero is \(O(L_m^2m^{-2/3})\) throughout the sampling ball. Hence
\[
 \lambda_{\min}\left(\sum_j a_j z_m(x_j)z_m(x_j)^*\right)
                         \le C L_m^2m^{-2/3}\to0.
\]
This estimate allows arbitrarily many sample points within the indicated balls and uses the stated normalization of the real native basis. It leaves open sampling near the walls, bounded-enclosure estimates, and the exact rank-one question.


## A nonvanishing forward signal and full far-field modulus

The normalization in the first construction gives diminishing scattering. One can instead prescribe any \(\gamma>0\) and obtain the same two opposite incident limits, real basis limits, native-field convergence on the growing chamber balls, and sample bound, while *both* common scattered far fields obey
\[
 \inf_{\omega\in S^1}|(U_m^\pm-P_m^\pm)^\infty(\omega)|
                \longrightarrow \gamma\sqrt{2/(\pi k)}.
\]
Here the far-field convention is \(w(r\omega)=r^{-1/2}e^{ikr}(w^\infty(\omega)+o(1))\). At the forward observation direction of each incidence the complex value converges to \(-i\gamma e^{-i\pi/4}\sqrt{2/(\pi k)}\).

For this choice, keep the same centers and vary the dimensionless inner radius \(A_m\in(0,m)\). At zero \(J_m/Y_m\) tends to zero from below. At \(m\) the ratio tends to \(-1/\sqrt3\) by the turning-point expansion, and the first positive zero of \(Y_m\) is greater than \(m\) for large \(m\). Hence there is an open interval of choices with \(|t_m/M_m+\gamma|<1/m\). For each \(m\) avoid the same discrete exceptional sets, so \(h=2\) still holds. The inner distance \(x_m-A_m\ge x_m-m\) and the outer distance \(B_m-x_m>j_{m,1}-x_m\) now both exceed a positive constant times \(m^{1/3}\). All the local estimates above hold since \(t_m=O(M_m)=o(1)\). The two incident densities themselves are unchanged. [Large-order zeros](https://dlmf.nist.gov/10.21#vii) and [turning-point expansions](https://dlmf.nist.gov/10.19#iii)

For \(\varphi=\arg\omega\) the common far fields are exactly
\[
 (U_m^\pm-P_m^\pm)^\infty(\omega)
   =\sqrt{\frac{2}{\pi k}}\,e^{-i\pi/4}
     \frac{it_m}{1-it_m}
        \frac{e^{-im\pi/2}e^{i x_m\cos\varphi\,\pm\,im\varphi}}{M_m}.
\]
At \(\varphi=\pm\pi/2\) the angular and Hankel phases cancel for the corresponding incidence. The modulus is constant in angle. Globally the far pattern is a scalar of order \(t_m\) times \(h_m^\pm\), so it still converges strongly to zero in each \(H^{-s}\), \(s>1/2\). Thus this version preserves the full magnitude and forward value while the angular phases keep varying. It gives no approximation of a fixed nonzero *complex* far-field pattern across all angles.

## An exact fixed-pair obstruction on imaginary rays, and its sampling scale

For this paragraph allow every dimension \(n\ge2\). Suppose \(h=2\) and the two walls match the plane \(p_d=e^{ikd\cdot x}\). For any real native basis, the two regular fields \(z\) must be entire. There is a vector \(v\in\mathbb C^2\) whose real and imaginary parts are linearly independent, and a smooth density \(g:S^{n-1}\to\mathbb C^2\), such that their vector angular measure is
\[
 v\delta_d+\overline v\delta_{-d}+g(\omega)\,d\sigma(\omega).
\]
Indeed in the real and imaginary native quadratures of the matched total, the regular parts are half the sum and \(1/(2i)\) times the difference of \(p_d\) and the conjugated total's regular part. The latter is \(p_{-d}\) plus the smooth incident layer from time reversal. Those quadratures are independent by their two singular coefficients, and exhaust \(h=2\). In this basis \(v=(1,-i)^t/2\). Any change to another real basis is real invertible. [Time-reversed layer formula](32-constant-intensity.md)

Consequently the following estimate holds uniformly for unit real \(\omega\):
\[
 e^{-t}z(-it\omega/k)=
 v e^{-t(1-d\cdot\omega)}+
 \overline v e^{-t(1+d\cdot\omega)}
             +O((1+t)^{-(n-1)/2}).
\]
The integral kernel on the angular measure is \(e^{-t(1-\nu\cdot\omega)}\). Integration of its absolute value against surface measure gives the stated power by the quadratic distance to \(\omega\). In particular the two limiting evaluation vectors at the prescribed opposite directions have a nonzero complex determinant. Failure of continuation, existence of either limit with zero value, or a zero determinant excludes the prescribed plane on that fixed pair. The condition is only necessary. The displayed normalized evaluations recover the atoms after sending \(t\) to infinity, even for a finite measure with no assumption on the regularity of the remainder.

In the disk examples all these residues vanish. Nevertheless set
\[
 D_m(t)=e^{-t}P_m^+(-itd/k).
\]
For every \(T_m=o(m^{2/3})\), \(\sup_{0\le t\le T_m}|D_m(t)-1|\to0\). For any \(T_m/m^{2/3}\to\infty\), \(\sup_{t\ge T_m}|D_m(t)|\to0\). The same statements hold for the reversed incidence tested along \(-d\).

In fact for \(0\le t<x_m\), analytic continuation of the polar formula gives
\[
 D_m(t)=\frac{J_m(\sqrt{x_m^2-t^2})}{M_m}
            \exp\!\big(m\operatorname{arctanh}(t/x_m)-t\big).
\]
For \(t=o(m^{2/3})\) its radial shift is \(O(t^2/m)=o(m^{1/3})\), and the exponent is \(O(t m^{-2/3}+t^3/m^2)=o(1)\), uniformly up to \(T_m\). For arbitrary \(t\ge0\) the positive angular kernel gives \(|D_m(t)|\le C/(M_m\sqrt{1+t})\), which proves the other estimate. At the intermediate scale there is an explicit profile. For fixed \(\tau\ge0\), the transition expansion of \(J_m\) and the preceding exact formula give
\[
 \lim_m D_m(\tau m^{2/3})
    = e^{\tau^3/3-\alpha'\tau}
       \frac{\operatorname{Ai}\!\left(-2^{1/3}(\alpha'-\tau^2/2)\right)}
            {\operatorname{Ai}(-2^{1/3}\alpha')}.
\]
Thus even a sequence of imaginary displacements diverging with the physical pair can return the atomic answer in both directions. The exact limiting obstruction uses an unbounded imaginary ray for each fixed pair.

For a numerical check at \(\tau=1\), evaluating the preceding finite-order Bessel formula at \(t=m^{2/3}\) gives \(0.5333581,0.5278747,0.5256982\) for \(m=64,256,1024\), respectively. The Airy limit is \(0.5242664\). The exact atomic value would be one at every distance. These are numerical evaluations of the test fields, independent of the analytic limit argument.

There is also a sufficiency test if the two entire regular fields have the displayed atomic decomposition with a **real-analytic** remainder \(g\). The determinant condition fixes the unique row \(\ell\) with \(\ell v=1\) and \(\ell\overline v=0\). Write \(P=\ell z=p_d+H_b\), \(b=\ell g\). The plane matches if and only if there is a nonempty open angular patch on whose every ray \(|P(r\omega)|\le1\) for all sufficiently large \(r\). The threshold may depend on the ray. Necessity follows from the exact plane and uniqueness of its two atomic coefficients. For sufficiency, discard the directions where \(d\cdot\omega\) equals \(0,1,-1\). The stationary-phase expansion of \(r^{(n-1)/2}(|P(r\omega)|^2-1)\) is a real trigonometric sum plus \(o(1)\). Its positive frequencies are the distinct numbers \(k(1-d\cdot\omega)\), \(k(1+d\cdot\omega)\), and its coefficients are nonzero constant multiples of \(b(\omega)\) and \(\overline{b(-\omega)}\), respectively. Such a sum has mean zero. If it is nonzero, it assumes a strictly positive value and recurs arbitrarily far out there, by periodicity or torus recurrence. Thus \(b\) vanishes on the patch, and real analyticity gives \(b=0\) on the connected sphere. This proves \(P=p_d\). The analyticity hypothesis here holds for the smooth layer density forced by a genuine match, by its compact wall-source representation. Without a priori verification of the angular decomposition on a candidate pair, the ray bound alone does not provide this test.

Equivalently, the same analytic remainder can be tested by the *next* imaginary-ray coefficient on any nonempty open patch disjoint from the two poles. Indeed, for normalized surface measure,
\[
 \lim_{t\to\infty}t^{(n-1)/2}e^{-t}z(-it\omega/k)
      = \frac{(2\pi)^{(n-1)/2}}{|S^{n-1}|}\,g(\omega)
                         \qquad(\omega\ne\pm d).
\]
This follows by Laplace's method from the same angular integral. Under the stated decomposition and determinant condition, a fixed-pair match is equivalent to all these next-coefficient vectors lying on the complex line \(\mathbb C\overline v\) throughout that patch. Analytic continuation then puts the full smooth density on this same line, so \(\ell z\) has exactly the single incident atom. This criterion distinguishes the leading atomic directions from the additional information required of the smooth angular waves.

A full-complement version removes the preliminary assumption that an angular remainder is a measure or analytic. At \(h=2\), continuation of the real regular basis to bounded entire Helmholtz fields on real space is necessary at a match. Each such field is the Fourier transform of a distribution supported on the frequency sphere. The equation \((|\xi|^2-k^2)\widehat z=0\) excludes normal derivatives, so one may use an angular distribution \(\mu\). Its entire continuation gives
\[
 t^{(n-1)/2}e^{-t}z(-it\omega/k)
     \ \longrightarrow\ \frac{(2\pi)^{(n-1)/2}}{|S^{n-1}|}\mu
                      \quad\text{in }\mathcal D'(S^{n-1})
\]
when densities are identified relative to normalized surface measure. The integral operators with the displayed normalized zonal kernel are approximate identities up to the indicated mass. Convergence on smooth tests holds in every derivative because the operators commute with rotations, whose generators span the tangent bundle. This proves the formula by duality for arbitrary angular distributions.

Thus, if the two leading evaluation vectors at \(d,-d\) exist and are independent with the asserted conjugacy, select \(\ell\) as above. The plane matches exactly when the projected next-scale evaluations converge to zero as distributions on the entire punctured sphere \(S^{n-1}\setminus\{d\}\). They then force the angular distribution of \(\ell z\) to be supported at \(d\). Its physical field is a polynomial times \(p_d\) by the point-support structure theorem, and boundedness forces the polynomial to be constant. The leading evaluation at \(d\) fixes the constant to one. Necessity follows from the plane itself. This version requires the full punctured sphere in exchange for omitting all a priori assumptions on the angular remainder.
