# A one-wave measured enclosing ball beyond its first dipole eigenvalue

In three dimensions let \(R>0\) and center \(c\) be proposed from the measured single soft column. Assume the standard absolute sum of outgoing harmonic blocks on the sphere is strictly less than one. In scale \(R=1,c=0\), write \(w_\ell\) for the orthogonal degree-\(\ell\) component of the scattered trace, using probability measure \(d\sigma=dS/(4\pi)\). The test is
\[
             {\cal A}=\sum_{\ell\ge0}\sqrt{2\ell+1}\,\|w_\ell\|_{L^2(d\sigma)}<1.
\]
The coefficients are obtained from the outgoing far field, including the translation of its center, as in the [measured enclosing-ball formula](soft-fiber-binary-bound.md). Each individual degree bounds its sup norm by its summand, and the modulus of each outgoing radial Hankel factor decreases with distance. Continuing from infinity thus confines every candidate strictly inside the sphere: a farthest contact with the sphere or its exterior would require the total field to vanish there. A common ball known only by geometric prior need not pass this data test.

**Theorem.** Under this measured bound, \(kR\le4.530\) suffices for a unique soft obstacle among all admissible bounded soft rivals. The traveling-wave incidence is prescribed and both shapes can have any finite number of components. The elementary estimates below by themselves give \(4.500\). The sharper bounds use separately checked angular integrals, the observed flux budget, and the radial calculation below. [Exact arithmetic](soft_ball_dipole_certificate.py) · [Independent endpoint audit](dipole-pairing-audit.md) · [Angular integral certificate](ball_endpoint_pairing.py)

## Experiment 1. Measure the energy available outside a hypothetical discrepancy

Rescale so that \(R=1\), \(k\) denotes \(kR\), \(B\) is the unit ball and \(I(x)=e^{ikd\cdot x}\). Remove the incident phase at the ball center. If two distinct soft candidates agree, their one shared total field on the unbounded joint exterior \(G\) vanishes on its whole boundary. Write \(Q=G\cap B,\ m=|Q|\), and let \(U\) denote the field on \(Q\) extended by zero into the rest of \(B\). It belongs to \(H^1(B)\). Indeed on the joint exterior it has finite energy up to the walls, by restriction of either physical field, and is continuous with zero trace at every point of the joint wall. Truncating a real or imaginary part at magnitude \(\epsilon\) before zero extension and then passing in \(H^1\) justifies the extension and energy identities at nonsmooth contacts. The same argument allows weak tests vanishing at both the walls and the sphere. A free collar of the sphere exists for any proposed pair. A connected discrepancy \(A\subset B\setminus Q\) carries two independent real Dirichlet eigenfunctions at \(k^2\) and has a simple strictly lower ground state. [Discrepancy and rough traces](phase.md)

Write \(\alpha=4.493409\ldots,\ \beta=5.763459\ldots\) for the first positive zeros of spherical \(j_1,j_2\), respectively. For \(k<\alpha\) the ball has only one Dirichlet mode below the dipole threshold, so it cannot contain \(A\). Suppose \(\alpha\le k<\beta\). The three-dimensional low subspace from \(A\) contains two independent directions orthogonal to the ball ground state. Its projection onto the degree-one ball eigenspace is injective there since every higher mode has energy at least \(\beta^2\). Choose two orthonormal projected dipoles \(g_i\), with real orthonormal axes \(e_i\) and preimages \(g_i+h_i\) from the discrepancy. The tails contain only higher modes. Therefore, with \(\eta=(k^2-\alpha^2)/(\beta^2-k^2)\),
\[
 \|h_i\|_2^2\le\eta,\qquad
 \|\nabla h_i\|_2^2\le\beta^2\eta.
\]
Both preimages vanish on \(Q\). These estimates hold also for any linear combination with a unit coefficient vector, by applying the same spectral comparison to its preimage. In particular \(g_i,\nabla g_i\) are small in \(L^2(Q)\). [Independent concentration argument](soft-ball-threshold-explicit.md)

The normalized ball dipoles have form \(g_i=y(r)e_i\cdot\omega,\ y(r)=c\,j_1(\alpha r)\), with \(c=\sqrt{3(1+\alpha^2)/(2\pi)}\), using the radial Bessel integral and \(j_2(\alpha)=-j_0(\alpha)\). Their common normal-derivative amplitude at the sphere has modulus \(A_0=\alpha\sqrt{3/(2\pi)}\). For \(q=e_1\times e_2,\ t=|q\cdot\omega|\), the sum of their squared gradients is exactly
\[
  H=y'(r)^2(1-t^2)+(y(r)/r)^2(1+t^2).
\]
For any \(\sigma>0\) the concentration inequality implies
\[
 m\le\int_B(1-H/\sigma)_+ +2\beta^2\eta/\sigma .
\]
The numerical certificate integrates an upper step function with rational endpoints over radial/angular cells. It uses the cosine representations \(j_1(z)/z=\frac14\int_{-1}^1(1-t^2)\cos(zt)\,dt\) and \(j'_1(z)=\frac12\int_{-1}^1t^2\cos(zt)\,dt\), giving derivative bounds \(1/8,1/4\). Spherical symmetry makes the answer independent of the two unknown axes.

Since \(|U|\le2\) on the measuring sphere, \(v=(|U|-2)_+\) has zero Dirichlet trace on \(Q\). Kato's modulus inequality for the Helmholtz equation gives \(\|\nabla v\|^2\le k^2\int_Q(v+2)v\). The ball Faber–Krahn bound then gives
\[
 L=\|U\|_{2,Q}\le \frac{2\sqrt m}{1-k^2(3m/(4\pi))^{2/3}/\pi^2}
\]
whenever the denominator is positive. For \(E=\int_Q|\nabla U|^2\), the physical energy identity is \(E=k^2L^2+\operatorname{Re}\int_S\bar U\,\partial_r U\). Put \(b=\partial_r I-\Lambda_{\mathrm{out}}I\). The real part of the unit-sphere outgoing Dirichlet-to-Neumann form is at most minus the boundary squared \(L^2\)-norm, by the positive inverse powers in \(|r h_\ell^{(1)}(kr)|^2\). Completing the square bounds the measured flux by \(\|b\|_{L^2(dS)}^2/4\). By the radial Wronskian and addition theorem,
\[
  \|b\|^2_{L^2(dS)}=4\pi\sum_{\ell\ge0}(2\ell+1)/|k h_\ell^{(1)}(k)|^2.
\]
The checker uses the exact polynomial for the squared modulus and bounds the remaining series by its decreasing double-factorial tail.

**What worked.** The disagreement consumes three low modes. Its absence from the accessible region forces two dipoles and their gradients to be small there, even when that region has many narrow openings. **Limit.** The concentration estimate degrades as the frequency approaches the next spherical eigenvalue.

## Experiment 2. Use those same dipoles to test the actual incident direction

Take \(a_i(x)=(e_i\cdot x)e^{-i\alpha d\cdot x}\) and form the smooth complex vector field
\[
 X=\sum_{i=1}^2(a_i\nabla g_i-g_i\nabla a_i).
\]
The two terms cancel the cross derivatives in its divergence. Up to a fixed sign on the sphere,
\[
 X\cdot\nu=A_0[1-(q\cdot\omega)^2]e^{-i\alpha d\cdot\omega},\qquad
 \mathrm{div}\,X=2i\alpha e^{-i\alpha d\cdot x}\sum_i(e_i\cdot d)g_i .
\]
The choice of frequency \(\alpha\) in this test is an integration weight applied to the measured field at \(k\). It requires only the original physical illumination. Since \(\sum |a_i|^2\le1,\ \sum|\nabla a_i|^2\le2+\alpha^2\), the previous estimates yield
\[
 \|X\|_{2,Q}\le\sqrt{2\eta}\,(\beta+\sqrt{2+\alpha^2}),
 \qquad \|\mathrm{div}\,X\|_{2,Q}\le2\alpha\sqrt{\eta}.
\]
Use the divergence theorem for \(UX\) on the ball after zero extension. Cauchy–Schwarz bounds the measured angular pairing by
\[
 \left|\int_S U[1-(q\cdot\omega)^2]e^{-i\alpha d\cdot\omega}\,dS\right|
 \le \frac{\sqrt{\eta}}{A_0}
 \left[\sqrt2(\beta+\sqrt{2+\alpha^2})\sqrt E+2\alpha L\right].       \tag{1}
\]
The integral on the left uses the physical trace from the one column.

The incident contribution to its real part is at least \(4\pi[2/3-(k-\alpha)^2/3]\), by \(\cos z\ge1-z^2/2\). For \(f=[1-(q\cdot\omega)^2]e^{i\alpha d\cdot\omega}\), the scattered contribution has modulus at most \(4\pi {\cal A}\sup_\ell\|\Pi_\ell f\|_{L^2(d\sigma)}/\sqrt{2\ell+1}\). Here \(\Pi_\ell\) is the degree projection. Degrees \(\ell\ge2\) cost at most \(\sqrt{8/75}\) because \(\|f\|_{L^2(d\sigma)}^2=8/15\). The degree-zero coefficient is \(\frac23(j_0(\alpha)+j_2(\alpha)P_2(q\cdot d))\), whose absolute value is at most \(4/(3\sqrt{1+\alpha^2})<0.290\). For degree one the cost is the length of the normalized first moment \(\int\omega f\,d\sigma\). Differentiate the degree-zero formula in the wave vector, using \(j_0'(\alpha)=0,\ j_2'(\alpha)=-3j_2(\alpha)/\alpha\); it is bounded by \((2|j_2(\alpha)|/\alpha)\sqrt{1+1/4}<0.109\). These estimates give the coarse cost \(\sqrt{8/75}\). For all degrees together the [independent angular certificate](ball_endpoint_pairing.py) gives the smaller bound \(0.218\), uniformly over \(q\). Its proof resolves the low-degree angular dependence in \(q\cdot d\); every degree above five is bounded by the same \(L^2\) argument.

At \(k=4.500\) the inequalities give an upper bound \(3.581\) for (1) and a lower bound \(4.273\) even with the coarse angular estimate. At \(4.505\), they give upper bound \(5.350\) and lower bound \(5.637\). All upper estimates increase with \(k\) between \(\alpha\) and the chosen endpoint, and the lower estimate decreases, giving the claimed interval. Both inequalities contradict a collision. The proof allows \(C^2\) walls, disconnected candidates, and arbitrary joint-exterior contacts. The new numerical threshold depends on the measured absolute harmonic condition; it does not change the classical common-ball theorem for a purely geometric enclosure.

**What worked.** A surface moment chosen from two possible missing dipoles tests incident energy in every orientation of their unknown plane. The total energy can be bounded on the same accessible region using only the measured wall-free sphere. **What remains.** We have neither excluded all possible data on the sphere nor exhausted the measured comparisons when the test at \(4.505\) fails.


## Experiment 3. Keep the radial cancellation and the measured boundary flux

The sharpened bound is **\(kR\le4.520\)** under the same data test. There are three improvements.

First, with \(s=1-(q\cdot\omega)^2\), direct radial differentiation gives
\[
 X=s e^{-i\alpha d\cdot x}\big[(r y'-y)\omega+i\alpha r y\,d\big].
\]
Its real and imaginary terms add in the squared modulus. In fact
\[
 |X|^2\le H+\alpha^2\sum_i g_i^2,\qquad
 \|X\|_{2,Q}\le\sqrt{2(\beta^2+\alpha^2)\eta}.
\]
For the pointwise inequality divide by \(s^2\) when \(s>0\), using \(H/s^2\ge (y')^2+(y/r)^2\) and \(\sum g_i^2/s^2\ge y^2\). Write \(u=y'/y\); \(y>0\) on \(0<r<1\). The sufficient scalar inequality is
\[
 (r^2-1)u^2-2ru+1-r^{-2}\le\alpha^2(1-r^2).
\]
At \(r\le17/20\), completion of the square bounds its left side by \(r^2/(1-r^2)\), which is smaller than the right side there. At larger \(r\), take \(v=1-r^2\) and \(L=\partial_r^2+(2/r)\partial_r+\alpha^2-2/r^2\). Here \(Lv=-6+(\alpha^2-2/r^2)(1-r^2)<0\), \(Ly=0\), and \(W=r^2(y'v-yv')\) has \(W'=-r^2yLv>0,\ W(1)=0\). Thus \(u\le-2r/(1-r^2)\); already \((r^2-1)u^2-2ru\le0\). Endpoint cases follow by continuity.

Second, the measured harmonic majorant limits the physical surface flux to \(13\) throughout \(4.493\le k\le4.52\). In the energy identity the incoming plane term contributes zero integrated real flux. The outgoing and cross terms split by harmonic degree into a negative quadratic and a linear expression in the modal norm of the scattered trace. A scalar Lagrange multiplier bounds their sum under the budget \({\cal A}\le1\). [Derivation and constants](ball-endpoint-pairing.md) · [Rational modal bound](ball_endpoint_pairing.py)

Third, a ball comparison sharpens \(L\). For \(M=\sup_S|U|\le2\), \(h=(|U|-M)_+\) is a subsolution of \(-\Delta h\le k^2(h+M)\) on \(Q\), with homogeneous Dirichlet trace. Rearrange onto the ball of radius \(b=(3m/(4\pi))^{1/3}\). The Poisson rearrangement inequality gives \(h^*\le k^2(-\Delta_{\mathrm{ball}})^{-1}(h^*+M)\). This comparison only uses positive-level Dirichlet truncations, so applies on a rough open \(Q\) by the weak formulation or smooth exhaustion of its Poisson solution. If \(kb<\pi\), the last positive operator has \(L^2\) norm less than one including its factor \(k^2\). Iteration and the radial ball solution give
\[
 L^2\le M^2 m\int_0^1 3t^2
           \left[\frac{\operatorname{sinc}(kbt)}{\operatorname{sinc}(kb)}\right]^2dt.
\]
Here the quotient increases with \(kb\) because \(x\cot x\) decreases on \((0,\pi)\). The checker integrates upper step functions in \(t\) and bounds each sinc by rational Taylor inequalities. [Talenti's Poisson comparison](https://numdam.org/item/ASNSP_1976_4_3_4_697_0/)

The updated comparison first reaches \(4.509\) using just the measured flux, then \(4.515\) with the radial cancellation, then \(4.518\) with all three bounds. At \(4.518\), the accessible volume is below \(0.467\); (1) is below \(5.600\) and the measured lower bound exceeds \(5.635\). At \(4.520\) the preceding analytic radial bound no longer suffices. The independent radial interval test gives \(|X|^2\le1.10(H+8\sum_i g_i^2)\), reducing the coefficient of \(\sqrt{\eta}\) in \(\|X\|_{2,Q}\) to \(\sqrt{2.2(\beta^2+8)}\). The ratio is largest at \(s=1\). There the checker bounds it by dividing \(r^2(j_1^\prime(z)-v)^2+\alpha^2r^4v^2\) by \(j_1^\prime(z)^2+(1+8r^2)v^2\), where \(z=\alpha r\) and \(v=j_1(z)/z\). With the sharper bound, 650 radial cells, 450 angular cells and \(\sigma=9/2\) in the fluid-volume estimate, the two sides are respectively below \(5.611\) and above \(5.635\) at \(4.520\). **What worked.** The divergence pairing preserves a radial cancellation inherent in the first dipoles. A quantitative upper bound on the remaining fluid then controls its physical field. **Limit.** The constants in this argument apply to a measuring ball in three dimensions.

## Experiment 4. A test for the actual data in the interval between two ball eigenvalues

Suppose the two candidates can be confined strictly within the ball by any valid argument, and the Cauchy traces \(U,\partial_\nu U\) on its sphere are available by outgoing continuation. No assumption on \({\cal A}\) is needed for this conditional version. In \(\alpha<k<\beta\) compute \(M=\sup_S|U|\), the actual flux \(B_U=\operatorname{Re}\int_S\bar U\,\partial_\nu U\), and the complex symmetric matrix
\[
 P=\int_S U(\omega)e^{-i\alpha d\cdot\omega}
            (\mathrm{Id}-\omega\omega^{\mathsf T})\,dS.
\]
Use the above upper volume certificate for this \(k\) and any \(\sigma>0\); if the resulting \(kb<\pi\), insert the observed \(M\) into the rearrangement bound to obtain \(L_*\). A collision then requires
\[
 \min_{q\in S^2}|q^{\mathsf T}Pq|
 \ \le\frac{\sqrt{\eta}}{A_0}
 \left[\sqrt{2(\beta^2+\alpha^2)}\sqrt{k^2L_*^2+B_U}
       +2\alpha L_*\right].
\]
A negative radicand itself excludes the proposed collision. Any rotated real part of \(P\) with positive smallest eigenvalue supplies a simple certified lower bound on the left. **What worked.** The directional moment and the boundary energy are determined by the observed data. Replacing them by universal worst cases is optional. **Limit.** A certificate for the enclosing ball and sufficient control of the error in the continued traces are necessary to use this as a numerical measurement test.



## Experiment 5. Bound accessible volume and current with a single inequality

The accessible volume and the squared test current cannot attain their separate worst cases on the same subset. Write \(G_0=g_1^2+g_2^2\). The preceding spectral inequalities give
\[
 6m+\int_Q|X|^2\le 1.71\,2(\beta^2+4)\eta+
    \int_B \big(6+|X|^2-1.71(H+4G_0)\big)_+.
\]
All three functions in the ball integral are explicit in radius and the absolute cosine with the unknown dipole axis. Rotational invariance removes that axis from the integral. At \(kR=4.530\) an upper sum on 1024 radial and 1024 angular cells bounds the right side by \(4.337077\). In each interval of possible fluid volumes use its upper endpoint for the Talenti bound and its lower endpoint for the bound on the current norm. This gives an upper bound of \(5.452\) for the boundary pairing, whose observed lower bound exceeds \(5.632\). The same bounds apply monotonically on the interval from the first dipole eigenfrequency through \(4.530\). [Joint interval certificate](ball_joint_current.py) · [Angular and flux calculation](ball_endpoint_pairing.py)

**What worked.** Regions near the two missing dipoles' polar points can account for fluid volume but contribute little to the boundary measurement. The joint bound retains that information. **Limit.** A measured column can fail the absolute harmonic test even when its possible generators are known to fit inside the same ball.
