# Sharp quadratic persistence of the modulus of the physical charge

Use the three-dimensional notation and two-sided harmonic sweep \(\Pi\) of [the diameter-free proof](soft-physical-charge-balayage.md). Suppose \(K\subset B_R(c)\), and write \(\delta=kR\), \(I_c=e^{ikd\cdot c}\), \(L(x)=d\cdot(x-c)\). Uniformly over all such smooth conductors, plane directions and positive sufficiently small \(\delta\),

\[
 I_c^{-1}q=\mu+ik\big(\eta_d-C\mu/(4\pi)\big)+O_{\rm TV}(\delta^2 C),\qquad
 \big\||q|-\mu\big\|_{\rm TV}=O(\delta^2 C).
\]

Here \(\eta_d\) is a real signed measure determined by the conductor. The exponent two in the second assertion is optimal already for the sphere. For a body of arbitrary diameter there need not be a single approximately constant incident phase; the other note retains its full spatial phase instead.

## 1. A real first correction

The real spherical-layer source \(3(d\cdot\nu)dS_{\partial B_R(c)}\) has Newton potential \(L(x)\) inside the ball, by the degree-one single-layer eigenvalue \(R/3\). Let \(\eta_d\) be its sweep onto \(\partial K\). Sweeping uniform sphere area gives \(R\mu\) by its constant Newton trace \(R\), hence \(|\eta_d|\le3R\mu\).

Write \(J=I/I_c-1-ikL\). Multiply by a radial cutoff \(\chi\) which is one on \(B_R\), zero off \(B_{2R}\), and \(1-3s^2+2s^3\) in between, \(s=|x-c|/R-1\). In the support \(|J|\le2k^2R^2\), \(|\nabla J|\le2k^2R\), \(|\Delta J|\le k^2\). The cutoff has \(|\nabla\chi|\le1.5/R\), \(|\Delta\chi|\le9/R^2\). Thus \(|\Delta(\chi J)|\le25k^2\) a.e., with no surface mass since \(\chi\) is \(C^1\). By Newton rearrangement \(\int_{B_{2R}} p\le 2R^2 C\). Sweeping this source gives \(\|\sigma_J\|\le50\delta^2C\).

For each \(y\in\partial K\), subtract the constant \(ik/(4\pi)\) from \((G-N)(x-y)\). Up to distance \(2R\) the remainder is

\[
 Z(r)=\frac{e^{ikr}-1-ikr}{4\pi r}.
\]

Beyond \(2R\) choose instead the continuous decaying Newton continuation \((e^{2ikR}-1-2ikR)/(4\pi r)\). The volume part of \(-\Delta Z\) has modulus \(k^2 N\) for \(r<2R\), of total mass \(2\delta^2\). The outside is harmonic and the derivative jump on its sphere has absolute mass \(2\delta |e^{2i\delta}-1|\le4\delta^2\). Sweeping cannot increase total variation, so the wall charge operator of the remainder has norm \(\|E\|\le6\delta^2\). The rank-one constant charge operator \(P\tau=\mu\int d\tau/(4\pi)\) satisfies \(P^2=(C/(4\pi))P\).

Set \(\tilde q=q/I_c\). Its physical boundary equation is

\[
 (1+ikP+E)\tilde q=\mu+ik\eta_d+\sigma_J.
\]

Here \(\|kP\|=kC/(4\pi)\le\delta\) by capacity monotonicity. For example at \(\delta\le1/10\), direct Neumann inversion gives \(\|\tilde q\|\le 3C\), then \(\|\tilde q-\mu\|=O(\delta C)\). Substitution on the right of \(\tilde q=\mu+ik\eta_d+\sigma_J-ikP\tilde q-E\tilde q\) gives the first assertion. The leading density relative to \(\mu\) is \(1+ik h\) with real \(|h|\le4R\), so \(0\le |1+ikh|-1\le k^2h^2/2\). Total variation satisfies \(\||\alpha|-|\beta|\|\le\|\alpha-\beta\|\) for finite scalar complex measures. This gives the second assertion, including a constant independent of the wall geometry.

## 2. A sphere attains the quadratic order

For \(K=\bar B_R(c)\) write \(s=d\cdot\nu\). The partial-wave Wronskian gives

\[
 I_c^{-1}\frac{dq}{d\mu}=-\frac{i}{\delta}\sum_{l\ge0}\frac{(2l+1)i^l}{h_l^{(1)}(\delta)}P_l(s)
 =1+i\delta(3s-1)+\delta^2[-1/2-(5/3)P_2(s)]+O(\delta^3).
\]

One can justify the displayed Taylor expansion without summing a tail estimate: on a unit sphere the physical conormal is analytic in \(\delta\) near zero with values in continuous wall data (expand the kernel of the single layer about its invertible static operator on Sobolev traces of order above the embedding threshold). The kernels commute with rotations there. The incident Taylor coefficients at orders zero, one and two have degree at most two, so the conormal Taylor coefficients up to that order are obtained from just the first three scalar modes. Equivalently the finite spherical Hankel polynomial gives \(|h_l^{(1)}(\delta)|\ge(2l-1)!!\,\delta^{-l-1}\) for real \(\delta>0\) by its squared-modulus expansion with positive coefficients.

Taking the modulus and averaging over the sphere gives

\[
 \|q\|/C=1+\tfrac32\delta^2+O(\delta^3).
\]

Indeed \(\langle P_2\rangle=0\), \(\langle s^2\rangle=1/3\) and \(\langle s\rangle=0\). Every true conductor has \(C\le\|q\|\), by testing the modulus majorant at its wall against \(\mu\) as in the companion note.

**What worked.** Sweeping the linear incident trace from an enclosing sphere controls its real signed density relative to \(\mu\), uniformly in the enclosed geometry. The complete first-order physical perturbation is imaginary after rotating by the central incident phase, which gives a second-order modulus bound. **Where it stops.** This calculation uses \(kR\) small. The constants are uniform over the solid but do not transfer to arbitrary electrical diameter.
