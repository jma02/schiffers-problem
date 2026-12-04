# How much can a translation or a one-sided wall change hide an angular collision?

Fix two distinct planar sound-soft candidates \(D,K\) at \(k>0\) whose full complex columns agree at \(d=e(0)\). Here \(e(t)\) is the unit direction obtained by rotating \(d\) through angle \(t\), and \(Jd\) its positive unit tangent. Normalize the angular kernel \(a\) by \(S=I+A\), with a consistent angular measure in the integral operator. Put \(f=a_D(\cdot,d)=a_K(\cdot,d)\) and
\[
       \Delta(t)=a_D(\cdot,e(t))-a_K(\cdot,e(t))
                   =t^\ell A+O(t^{\ell+1}),\qquad A\ne0 .
\]
The order \(\ell\) is finite for a fixed distinct pair, and at most half the relevant Dirichlet multiplicity, rounded down, on any bounded discrepancy chamber. The estimates below concern nearby incident directions; they do not distinguish the two baseline candidates at \(t=0\). [Incidence-jet theorem](../scratchpad/soft-incidence-jet-separation.md)

## Two fixed receiver readings of every incident derivative

For a continuous complex receiver profile \(g\), set
\[
           E(g)=g(-d),\qquad L(g)=g(d)+\int\overline f\,g .
\]
Reciprocity gives \(a_K(-d,e)=f(-e)\), and unitarity gives
\(L(a_K(\cdot,e))=-\overline{f(e)}\), for every incident direction \(e\). The same identities hold for \(D\). Thus \(E(\Delta(t))=L(\Delta(t))=0\) identically, including every incident derivative. The *values of the two readings* for new incidences are available from the baseline. Each new full incidence derivative is a function of the receiver, and these identities supply just the indicated linear functionals of that function. [Reciprocal derivative and rigid-motion identities](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/finite-list-reciprocity-derivative-review.md)

There is also a joint order identity. In reciprocal local coordinates \(K(s,t)=\Delta a(-e(s),e(t))\) the kernel is symmetric in \((s,t)\). By definition of \(\ell\), \(K(s,t)\) is analytic and divisible by \(t^\ell\) for every receiver near the backscatter point. Symmetry gives divisibility by \(s^\ell\). Its convergent Taylor series is therefore divisible by \(s^\ell t^\ell\). The moving backscatter difference \(K(t,t)\) has order at least \(2\ell\) unless identically zero. The mixed coefficient after division can vanish. In particular the measured zero receiver row provides no upper bound on this order and no full second incident column. [Analytic reciprocal high-order countertest, §6](../scratchpad/soft-angular-slopes-reciprocity.md)

## Translation at an unrestricted unknown displacement

The measurable vector
\[
                        P=\int_{S^1}(d-\omega)|f(\omega)|^2\,d\omega
\]
has \(P\cdot d>0\). Suppose \(P\cdot Jd\ne0\), and let \(b\) be the finite order of \(f(-e(t))\) at zero, counting \(b=0\) for a nonzero backscatter. For every positive-measure receiver aperture \(V\subset S^1\) there are constants \(c,\eta>0\) such that
\[
 \inf_{z\in\mathbb R^2}\|a_D(\cdot,e(t))-
       a_{K+z}(\cdot,e(t))\|_{L^2(V)}\ \ge c|t|^{\ell+b},
 \qquad 0<|t|<\eta .
 \tag{1}
\]
When \(b=0\), the exponent \(\ell\) is sharp by taking \(z=0\), and locally the lower bound improves to \(c(|t|^\ell+|z|)\). This checks an unknown *independent* translation of the competing body. Translating both candidate geometries together simply multiplies their difference by the known phase.

Indeed the translation multiplier is \(M_{e,z}(\omega)=\exp(ik(e-\omega)\cdot z)\). Its tangent at \((d,0)\) is \(T_z=ik(d-\omega)\cdot z\,f(\omega)\), giving
\[
       E(T_z)=2ik(d\cdot z)f(-d),\qquad L(T_z)=ikP\cdot z .
\]
If \(b=0\), these functionals distinguish every translation tangent from the joint kernel containing \(A\). The finite-dimensional map \((u,z)\mapsto u A-T_z\) is injective over the reals, also after restriction to \(V\) by angular analyticity. Taylor expansion yields the local lower bound.

For general \(b\) put \(R(t,z)=\Delta(t)-(M_{e(t),z}-1)a_K(\cdot,e(t))\). At the reciprocal receiver its modulus is \(|f(-e(t))|\,|M_{e(t),z}(-d)-1|\). The real two-vector
\[
 \left(\operatorname{Im}L((M_{e,z}-1)a_K(\cdot,e)),\
             \operatorname{Im}(M_{e,z}(-d)-1)\right)
\]
vanishes at \(z=0\) and its \(z\)-derivative there at \(e=d\) has independent rows \(kP,2kd\). Uniformly locally its norm is at least \(c|z|\), by comparison with that fixed invertible linear map. Since \(|f(-e(t))|\ge c|t|^b\) and both functionals kill \(\Delta(t)\), this gives \(\|R(t,z)\|_\infty\ge c|t|^b|z|\). The unshifted difference has size comparable to \(|t|^\ell\) and the translation increment is \(O(|z|)\), so the bound \(\|R\|_\infty\ge c|t|^{\ell+b}\) follows even for \(|z|\ll|t|^\ell\).

For the aperture norm, if \(|z|\ge C|t|^\ell\) and is small, its increment dominates the fixed mismatch, since \(z\mapsto T_z|_V\) is injective and the nonlinear relative error tends to zero. Otherwise truncate the joint analytic Taylor expansion of \(R(t,z)\) through total order \(\ell+b\). Its coefficient functions span a fixed finite-dimensional space of analytic angular profiles, where supremum norm is bounded by a constant times \(L^2(V)\). With \(|z|=O(|t|^\ell)\), the remainder is \(O(|t|^{\ell+b+1})\) in both norms. This transfers the lower bound to the aperture without an invalid point-evaluation bound on arbitrary \(L^2\) functions.

On any compact annulus of nonzero \(z\) the baseline discrepancy stays bounded below: equality in \(L^2(V)\) would imply \(M_{d,z}f=f\) identically, forcing \(z=0\). As \(|z|\to\infty\) the interference cross term in \(\|R(t,z)\|_{L^2(V)}^2\) tends uniformly to zero for \(t\) near zero. For each \(L^1\) angular density this follows by approximation by smooth densities and the Fourier decay of smooth measures on the circle of nonzero curvature, uniformly in the direction of \(z\). The compact family of angular densities here is continuous in \(L^1(V)\). This completes (1).

The measured tests occur on physical columns. Place two equal sound-soft disks of radius \(\rho\) with centers \(0,l\); take \(k|l|=1\) and the angle between \(l\) and \(d\) to be \(\pi/3\). For \(\rho\to0\) at fixed centers, the column divided by the nonzero individual monopole coefficient converges uniformly to \(1+\exp(ik(d-\omega)\cdot l)\). The two-dimensional circular-obstacle expansion gives a monopole of order \(1/|\log\rho|\), smaller higher angular modes and mutual corrections of order \(1/|\log\rho|^2\). The leading backscatter \(1+e^{i}\) is nonzero. With normalized angular mean the limiting transverse \(P\), after division by the squared monopole magnitude, is \(-2\sin(1/2)J_1(1)(\widehat l\cdot Jd)\ne0\). Thus both measured conditions hold for sufficiently small actual disks. This verifies the tests, not the existence of a colliding pair. [Cassier and Hazard, rigorous small-disk multiple scattering](https://www.fresnel.fr/perso/cassier/papers/Foldy-Lax.pdf)

## Arbitrary one-sided nearby deformations

Here take \(K\) smooth, and write \(K_h\) for its normal graph with real \(h\) sufficiently small in \(C^{2,\alpha}\), \(0<\alpha<1\). The original exterior normal is used. Write \(q=\partial_\nu U_{K,d}\), \(m(h)=\int_{\partial K}|h|\,ds\). Consider all graphs with either sign \(h\ge0\) or \(h\le0\), even when the profile depends arbitrarily on \(t\). Suppose that for a fixed \(\gamma>0\),
\[
                     \int_{\partial K}|h|\,|q|^2\,ds\ \ge\ \gamma m(h).
 \tag{2}
\]
This includes the entire one-sided cone if the complex native pressure has no zeros. Uniformly on sufficiently small such graphs, every positive-measure aperture satisfies
\[
       \|a_D(\cdot,e(t))-a_{K_h}(\cdot,e(t))\|_{L^2(V)}
                   \ge c\big(|t|^\ell+m(h)\big).
 \tag{3}
\]
In particular, no family of one-sided competitors near \(K\) can absorb the angular distinction in their deformations under (2). A given one-parameter normal speed of one sign automatically satisfies (2) after reducing \(\gamma\), provided the nonzero movement occurs on an open patch: \(q\) cannot vanish on an open wall patch by Cauchy uniqueness.

The fixed normalized far shape derivative at incidence \(e\) in a real normal speed \(h\) has the form \(G_h(\omega,e)=C_k\int h\,q_e q_{-\omega}\,ds\), with \(C_k\ne0\). This follows from the derivative's Dirichlet load \(-h q_e\), Green's identity and mixed reciprocity. The physical total for incoming distribution \(\delta_{-d}+\overline{f(-\,\cdot\,)}\) is the conjugate of the total for \(\delta_d\), by time reversal in the same \(S=I+A\) normalization. Hence at baseline,
\[
     E(G_h(\cdot,d))=C_k\int h\,q^2,\qquad
     L(G_h(\cdot,d))=C_k\int h\,|q|^2 .
\]
The second expression is purely imaginary by differentiation of the optical identity, so \(C_k\) is purely imaginary (use a strictly positive speed). A different far-field normalization must rescale the entire identity, including the optical functional. [Hadamard far-field formula](../scratchpad/soft-arbitrary-forward-jet-nested-graphs.md) [Time-reversed incident distribution](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/finite-list-reciprocity-derivative-review.md)

To integrate away from baseline, use the path \(K_{s h}\), \(0\le s\le1\). Pull the moving wall back to \(\partial K\). Its normal speed times surface Jacobian equals \(h\) times a positive factor uniformly close to one. In \(L(G)\) the integrand, divided by \(C_k\) and that signed speed, is the product of two pressures: that of the plane at \(e(t)\) and that for the **fixed** time-reversed incident distribution above. They are taken on \(K_{s h}\), and are uniformly \(O(\delta)\)-close in supremum norm to \(q,\bar q\), respectively, for \(\delta=|t|+\|h\|_{C^{2,\alpha}}\). A fixed-domain normal pullback gives this estimate by exterior invertibility and local Dirichlet regularity near the smooth wall. Its constants for the ordinary plane may be taken uniform over a fixed compact complex receiver strip when estimating the unspecialized shape derivatives. Positivity of \(\operatorname{Re}(L/C_k)\), with the sign of \(h\) selected, now bounds the total shape increment from below by \(c\,m(h)\) under (2). The full receiver sup norm of the increment is at most \(C\,m(h)\), by the same integral formula.

For the aperture version, normalize each nonzero shape increment by \(m(h)\). This family is bounded holomorphically on a fixed receiver strip. The shape integral proves this directly since the only receiver-dependent factor is the conormal for the incoming plane from \(-\omega\), with uniformly bounded complex incident data there. All normalized profiles are consequently precompact on the real circle and have analytic subsequential limits. On these limits \(|L|\) is bounded away from zero by (2), whereas \(L(A)=0\). If (3) failed, normalize the residual by \(|t|^\ell+m(h)\) and pass to subsequences of the two coefficients and normalized profiles. The limit would vanish on \(V\), hence identically by analyticity. Applying \(L\) first forces the shape coefficient to be zero; the surviving incident profile is then a nonzero multiple of \(A\). This contradiction proves (3) for some neighborhood and uniform constant; cases with one deformation parameter identically zero follow from the same argument.

There is still a restriction if \(q\) has zeros and (2) is omitted. For an exactly returning one-sided graph with \(m(h)>0\), \(L\) applied to the shape increment must be zero. The real part of the pressure product above is at least \(|q|^2/2-C\delta^2\) by Young's inequality, keeping the positive Jacobian factor bounded above and below. Hence
\[
   \frac{\int |h|\, |q|^2\,ds}{m(h)}
                 \le C\bigl(|t|+\|h\|_{C^{2,\alpha}}\bigr)^2 .
\]
Every weak limit of the normalized displacement measures \(|h|\,ds/m(h)\) for such a returning sequence is supported on the zero set of the original native pressure. This is a necessary concentration mechanism for an antichain of one-sided rivals accumulating at a fixed collision.

## Three independent restrictions on a signed moving wall

For a smooth \(K\), the three real functionals on speeds
\[
  h\mapsto\left(\int h\,\operatorname{Re}(q^2),\
                \int h\,\operatorname{Im}(q^2),\
                \int h\,|q|^2\right)
\]
are linearly independent even on smooth speeds supported in any given open wall arc. Indeed an annihilating covector would give a real homogeneous quadratic form vanishing pointwise on \((\operatorname{Re}q,\operatorname{Im}q)\) throughout that arc. The conormal is nonzero on some subarc. The zero set of a nonzero such quadratic is at most two real lines through the origin. On some shorter subarc the continuous nonzero conormal would therefore have values in a single line, making a nonzero real projection of the physical field have both traces zero there. Boundary Cauchy uniqueness and the incident plane at infinity rule this out.

Consequently there are three smooth speeds supported in that arc for which these functionals form an invertible matrix. In a full \(C^{2,\alpha}\) chart define the map of a displacement \(h\) and angle \(t\) by taking the real and imaginary parts of \(E/C_k\) and the real part of \(L/C_k\) of the difference between the deformed column and the true column. At the baseline its derivative in \(h\) is onto \(\mathbb R^3\), by the formulas above. Its value at \((0,t)\) is exactly zero for all \(t\). The implicit function theorem therefore puts every local exact collision on a smooth codimension-three manifold. More precisely, decompose \(h\) into a vector in the kernel of these three moments plus the three selected speeds. For every sufficiently small kernel part and \(t\) there is a unique choice of the three coefficients making the three *scalar constraints* hold; it need not give full equality. For zero kernel part those coefficients are zero at every sufficiently nearby \(t\). The same conclusions hold in any finite-dimensional regular deformation chart whose first derivatives span the displayed moments. Thus the three chosen shape parameters alone cannot conceal an angular mismatch near this prescribed collision, even when they act with changing signs. Two receiver functionals are being used, one complex and one with a single nontrivial real shape derivative.

**What worked.** Reciprocity and unitarity force every fixed-pair incident jet into two known receiver kernels. The translation tangents, three localized deformation parameters, or an entire cone of sign-definite shape increments can be separated from those kernels under the indicated hypotheses. The separation gives a true aperture norm estimate even with the rival adjusted independently for every angle.

**Where it stops.** The conditional estimates concern a neighborhood of a specified collision of distinct candidates; they leave the center of that collision undecided. Motion with changing sign, or motion concentrating at native pressure zeros, need not be detected by the one-sided estimate. The two fixed receiver readings do not expose an arbitrary mixed receiver/incident jet.
