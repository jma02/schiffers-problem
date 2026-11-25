# Perturbing a two-wall angular wave by a traveling plane wave

This planar sound-soft experiment tests whether a directional atom in the illumination necessarily obstructs two closed walls at some finite perturbation order. Work with \(k=1\). Fix \(n\ge1\), and let \(a<b\) be any two positive zeros of \(J_n\). Put
\[
 I_\epsilon(r,\theta)=J_n(r)e^{in\theta}+\epsilon e^{ir\cos\theta}.
\]
At \(\epsilon=0\) the incident field itself vanishes on both circles, and its scattered part is zero. On both walls the radial derivatives \(q_a e^{in\theta},q_b e^{in\theta}\) have \(q_a=J_n'(a),q_b=J_n'(b)\) real and nonzero.

**Result.** For every finite \(L\ge1\) there are two polynomial-in-\(\epsilon\), real-analytic radial deformations of the walls that remain disjoint, nested and strictly convex for sufficiently small real \(\epsilon\), for which the two physical far fields for \(I_\epsilon\) differ by \(O_L(|\epsilon|^{L+1})\) in the uniform observation norm. The formal coefficients can be chosen consistently as \(L\) increases. This gives neither an exactly equal pair at nonzero \(\epsilon\) nor a pair for purely traveling illumination.

## Experiment 1. Solve the nonconstant Fourier blocks

Write \(H_l=H_l^{(1)}\) and \(Z_j=H_{|j|}(b)/H_{|j|}(a)\) for signed \(j\). If a first-order outgoing correction has trace coefficient \(v_j\) at the inner circle, its coefficient at the outer circle is \(Z_jv_j\). Write \(g,h\) for real first-order radial displacements of the inner and outer circles and \(g_m,h_m\) for their Fourier coefficients. The plane wave has coefficient \(p_j(r)=i^{|j|}J_{|j|}(r)\). The inner condition fixes \(v_j=-p_j(a)-q_a g_{j-n}\). On the outer wall the remaining equations are
\[
 -q_a Z_{n+m}g_m+q_b h_m=-P_{n+m},
 \qquad P_j=p_j(b)-Z_jp_j(a).
\]
For \(m>0\), conjugating the equation at \(-m\) gives a second equation with \(Z_{n+m}\) replaced by \(\overline{Z_{n-m}}\), and right side \(-\overline{P_{n-m}}\). This uses the reality of both wall heights, even though the physical field is complex. In particular
\[
g_m=\frac{P_{n+m}-\overline{P_{n-m}}}
 {q_a(Z_{n+m}-\overline{Z_{n-m}})},\qquad
h_m=(q_aZ_{n+m}g_m-P_{n+m})/q_b.
\]

The denominator is nonzero for *every* \(m>0\). In fact \(|Z_j|\) strictly decreases as \(|j|\) increases. To see this, Nicholson's integral gives \(|H_l(t)|^2\) as a positive constant times \(\int_0^\infty K_0(2t\sinh s)\cosh(2ls)\,ds\). The function \(tK_0'(t)/K_0(t)\) strictly decreases: its derivative is \((t^2-(tK_0'/K_0)^2)/t<0\), using the modified Bessel equation and \(K_1(t)>K_0(t)>0,\ K_0'=-K_1\). Consequently \(K_0(2b\sinh s)/K_0(2a\sinh s)\) strictly decreases with \(s\). Its weighted average under the weight \(K_0(2a\sinh s)\cosh(2ls)\) therefore decreases strictly when \(l\) increases, since the ratio of the new to old angular weights strictly increases. This last implication follows by integrating the product of the two oppositely signed differences over two copies of the weighted measure. Finally \(|n+m|>|n-m|\) for \(n,m>0\). [Nicholson's integral](https://dlmf.nist.gov/10.9.E30) · [Integral for modified Bessel functions](https://dlmf.nist.gov/10.32.E9)

At \(m=0\), \(Z_n=Y_n(b)/Y_n(a)\) is real and \(P_n=0\). One can take \(g_0=h_0=0\). The fixed-argument large-order Hankel formulas give \(Z_l=(a/b)^{|l|}(1+O(1/|l|))\). Thus, with \(\rho=a/b\), \(|Z_{n+m}-\overline{Z_{n-m}}|\sim (\rho^{-n}-\rho^n)\rho^m\). The inverse can cost an exponential factor in \(m\), but the plane-wave coefficients on either circle decay faster than every fixed exponential. All the resulting heights are real on the real angle and holomorphic in every finite complex angular strip. [Large-order formulas](https://dlmf.nist.gov/10.19)

**What worked.** The opposite angular sidebands of the chiral background have *different* inward-to-outward propagation magnitudes. This supplies the second real wall degree of freedom even when a sideband is itself resonant. **What failed.** For \(n=0\) the modulus separation disappears; the calculation above needs a nonzero angular winding.

## Experiment 2. The missing real equation at mean angular order

Suppose all wall equations have been satisfied through order \(s-1\). Insert the corresponding deformed walls and the finite sum of field corrections, which solves Helmholtz exactly on the annulus containing both walls. At order \(s\), call the two traces before new corrections \(B_a(\theta),B_b(\theta)\). The next inner displacement changes its coefficient \(j\) by \(q_a g_{j-n}\), and the outer displacement by \(q_b h_{j-n}\). The new outgoing field with inner trace \(-B_a-q_a e^{in\theta}g\) leaves the same linear outer equation as above with \(P_j=(B_b)_j-Z_j(B_a)_j\). In this argument \(\epsilon\) is real. At orders beyond one the incident field is already fixed.

Take \(g_0=0\), choose \(h_0\) to cancel the real part of \(P_n\), and solve all \(m\ne0\) as in Experiment 1. The approximate field then has inner trace \(O(\epsilon^{s+1})\) and outer trace \(i\gamma\epsilon^s e^{in\theta}+O(\epsilon^{s+1})\) with \(\gamma\) real. Its current \(J=\Im(\bar u\nabla u)\) is exactly divergence-free in the moving annulus. Integrate \(J\) through the two walls. At order \(s\) the inner flux vanishes and the outer flux is
\[
 \Im\int_0^{2\pi}\overline{i\gamma e^{in\theta}}\,q_b e^{in\theta}\,b\,d\theta
 =-2\pi b q_b\gamma .
\]
It must be zero. This proves \(\gamma=0\), including at every nonlinear order. The field and its outward normal derivative at zero order are sufficient in this flux calculation because the previous trace coefficients vanish.

**What worked.** The apparent missing scalar equation is exactly the compatibility condition carried by conservation of current. **What failed.** The angular mean by itself gives a rank-one linear equation for the mean wall heights; treating it as two independent real equations would give a spurious obstruction.

## Experiment 3. What the formal solutions say about physical scattering

At each fixed order the traces used in the recursion decay faster than every exponential in the angular index. This property is preserved under products, angle derivatives and multiplication by a fixed exponential in \(|j|\). The outgoing lift of such an inner trace is its Fourier series with radial factors \(H_{|j|}(r)/H_{|j|}(a)\). On any compact interval \(0<r_1\le r\le r_2<\infty\), the factors and each fixed number of their derivatives cost at most \(C(1+|j|)^p C_1^{|j|}\), by the large-order formulas and the Bessel recurrences. The lift therefore converges there with all fixed real derivatives and all fixed angular strip widths. It is outgoing: outside the inner circle it equals the unique outgoing disk Dirichlet solution with the same trace, by the separated-variable expansion. Taylor expanding the field on the two moving walls uses only finitely many radial derivatives and products at any fixed order. These observations establish the induction without interchanging an infinite order-in-\(\epsilon\) expansion with the PDE.

For each fixed truncation \(L\), take the two real radial graphs resulting from the recursion and the truncated field. Both boundary residuals are \(O_L(|\epsilon|^{L+1})\) in every fixed finite differentiability norm by ordinary Taylor estimates. The graphs tend smoothly to the two distinct circles and hence are nested and strictly convex for sufficiently small \(|\epsilon|\). For each graph the exact correction to the truncated field is the outgoing exterior Dirichlet solution with negative boundary residual. Its far-field norm is bounded by a uniform constant times the residual norm for perturbations in a sufficiently small smooth neighborhood of the circle. One can see the uniformity by pulling the truncated problem on a fixed outer circle back to the base annulus through a diffeomorphism equal to the identity at the outer circle, using the exact exterior Dirichlet-to-Neumann condition. A uniformly bounded lifting gives zero inner trace; the variational operators then converge in norm to the invertible exterior disk operator. Interior estimates on a fixed outer collar and Green's formula bound the uniform far-field norm. Thus both physical patterns differ from the far field of the *same* truncated outgoing correction by \(O_L(|\epsilon|^{L+1})\).

One can also realize a *single* smooth-in-\(\epsilon\) family of wall graphs having this entire formal jet. Fix, for example, a complex angular strip of width one, and take the coefficient norms to be the uniform norms on that strip. For the coefficient pair \(G_s=(g_s,h_s)\) choose real positive \(\delta_s\downarrow0\) and a real smooth cutoff \(\chi\) that equals one near zero and vanishes outside \([-1,1]\). In the sum \(\sum_{s\ge1}\epsilon^s\chi(\epsilon/\delta_s)G_s\), choose \(\delta_s\) so the uniform norms of all parameter derivatives through order \(s-1\) of the \(s\)-th summand are at most \(2^{-s}\). This is possible since each such bound costs only a fixed multiple of \(\delta_s^{s-p}\|G_s\|\) in derivative order \(p<s\). The resulting series is smooth into the fixed-strip space and has the required derivatives at zero. At every nonzero \(\epsilon\) only finitely many terms contribute. For any fixed \(L\) the new walls differ from the order-\(L\) polynomial walls by \(O_L(|\epsilon|^{L+1})\) in each finite real-angle differentiability norm, by strip estimates. The same truncated field and exterior estimate then show that the far-field difference along this single family is smaller than every power at zero. The construction is smooth in the real parameter, and the graphs are analytic in the angle.

**What worked.** Small addition of an actual traveling plane wave to the smooth angular illumination can be compensated by real analytic wall deformations at every finite perturbation order. An argument based only on a putative first nonzero finite coefficient of the shell compatibility at this chiral starting point would fail.

**Where it stops.** The inverse sideband factors grow like \((b/a)^m\). The argument above controls each individual perturbation order; it has no uniform majorant in \(L\) and gives no convergence of the infinite formal series. Even a convergent family for small \(\epsilon\) would still carry a nonzero smooth angular incident component along with its plane-wave atom. The original input has only the prescribed atom.

## Deterministic numerical check

The companion `bifurcation_check.py` evaluates the analytically prescribed first derivatives on the first two positive zero circles of \(J_1\). It evaluates the truncated field on 192 angles of each perturbed wall, retaining 26 wall Fourier modes on each side. As \(\epsilon\) decreases from \(1.25\times 10^{-4}\) to \(6.25\times 10^{-5}\) and \(3.125\times 10^{-5}\), the sampled maximum inner residual divided by \(\epsilon^2\) is 13,995.31, 14,169.82 and 14,258.18. The corresponding outer values are 10.65586, 10.65562 and 10.65550. This independently checks both sideband signs and the predicted cancellation to first order. The very large inner coefficient illustrates the cost of propagating the outer mismatch back to the inner wall. Sampling these residuals provides no convergence test for the infinite-order construction.
