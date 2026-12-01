# The sharp cost of two opposite incident atoms near concentric walls

Fix planar disks of radii \(0<a<b\), centered at the origin, and \(k>0\). Use probability measure \(d\sigma=d\theta/(2\pi)\). Perturb the radii by real radial graphs of \(C^2\) norm at most \(\eta\), with lengths measured in fixed units. Write
\[
 L_\eta=\log(1/\eta),\qquad Q_\eta=L_\eta/\log L_\eta .
\]
If the two perturbed sound-soft obstacles have identical full far fields for an incident measure
\[
 g=\alpha\delta_d+\beta\delta_{-d}+h\,d\sigma,\qquad h\in L^2(S^1),
\]
then, uniformly in the direction, coefficients, tail and graphs,
\[
 \boxed{\quad\|h\|_2^2\ \ge\ (2-o(1))Q_\eta
                      (|\alpha|^2+|\beta|^2),\qquad \eta\downarrow0.\quad} \tag{1}
\]
The coefficient 2 is attained on actual strictly convex analytic walls at an exact shell doublet, with the smaller disk fixed and a nonzero common scattered field. The examples attain it for one real mode carrying two opposed atoms.

In particular, suppose two real global fields on the same two walls have atomic phases spanning an axis. On their complex span the map taking the two atomic coefficients to the smooth incoming density has smallest singular value at least \((2-o(1))^{1/2}\sqrt{Q_\eta}\), using the Euclidean norm on the atomic coefficients. This includes the combination that annihilates the atom at \(-d\). The estimate needs no upper bound on the dimension of the shell eigenspace.

## A circle measurement retaining both wall conditions

Fix \(R>b\). For each scatterer let \(T\) send the incident measure to the scattered pressure on the reporting circle \(r=R\). An exact match has the same pressure there by Rellich uniqueness. For a radial \(C^2\) graph at distance at most \(\eta\) from its reference disk,
\[
 \|(T_{\rm graph}-T_{\rm disk})g\|_{L^2(S^1)}
                          \le C\eta\|g\|_{\rm TV}.
 \tag{2}
\]
To see this, truncate on a larger circle, impose the exact outgoing Dirichlet-to-Neumann condition there, and pull the problem back by a radial collar diffeomorphism equal to the identity near \(R\). The transformed variational operator differs in norm from the disk operator by \(O(\eta)\), and the latter is invertible by outgoing exterior uniqueness and Fredholm theory. The pulled-back incident Dirichlet traces differ in \(H^{1/2}\) by \(O(\eta\|g\|_{\rm TV})\), since each fixed-order derivative of a Herglotz wave is bounded by \(C\|g\|_{\rm TV}\) on real space. A bounded trace lifting, the resolvent identity and the trace bound on \(r=R\) give (2). This uses the exterior problem at any \(k\), including interior eigenfrequencies. [Truncated exterior estimate on moving walls](../../Schiffer_Ansh/scratchpad/bifurcation.md)

Write \(H_m=H_m^{(1)}\) and \(\widehat g_m=\int e^{-im\theta}\,dg(\theta)\). For the two reference disks, separation of variables gives the \(m\)-th coefficient of their pressure difference, up to a unit factor, as \(z_{|m|}\widehat g_m\), where
\[
 z_l=H_l(kR)\left[\frac{J_l(kb)}{H_l(kb)}
                         -\frac{J_l(ka)}{H_l(ka)}\right].
\]
For sufficiently large \(l\) all these multipliers are nonzero and
\[
 |z_l|=(1+o(1))\frac{(kb^2/(2R))^l}{l!}.
 \tag{3}
\]
Indeed \(J_l(t)\sim(t/2)^l/l!\) and \(H_l(t)\sim-i(l-1)!(2/t)^l/\pi\) at fixed positive \(t\). The inner-radius term is smaller by a factor asymptotic to \((a/b)^{2l}\). Measuring on a finite circle retains the Hankel factor \(H_l(kR)\) in (3). [Large-order formulas](https://dlmf.nist.gov/10.19)

Normalize \(|\alpha|^2+|\beta|^2=1\) and write \(c_m=e^{-im\arg d}(\alpha+(-1)^m\beta)\). It suffices to consider \(\|h\|_2\le 2\sqrt{Q_\eta}\). By equality at the two perturbed walls and (2),
\[
 |z_{|m|}|\,|c_m+\widehat h_m|
                        \le C\eta(1+\sqrt{Q_\eta}).
\]
For any fixed \(0<\gamma<1\), fix \(m_0\) beyond the possible zero multipliers and take \(m_0\le |m|\le M=\lfloor(1-\gamma)Q_\eta\rfloor\). Stirling's formula in (3) gives \(|z_{|m|}|\ge\exp[-(1-\gamma/2)L_\eta]\) there for all sufficiently small \(\eta\). Thus \(\widehat h_m=-c_m+o(1)\) uniformly on the entire block. The two atomic phases can cancel on one parity, but
\[
 \sum_{m_0\le |m|\le M}|c_m|^2=2M+O(1)
\]
uniformly, since the even and odd cross terms have opposite signs. Parseval gives the lower bound with \(2(1-\gamma)\) in place of 2. Letting \(\gamma\downarrow0\) proves (1).

## A true doublet attaining the coefficient with nonzero scattering

Scale to \(k=1\) and take \(a,b\) to be the first two positive zeros of \(J_1\). The annulus \(a<r<b\) has precisely the two order-one Dirichlet states at eigenvalue one. In particular a nontrivial real radial order-three solution \(R_3\) satisfying \(R_3(a)=0\) has \(R_3(b)\ne0\). [Annular spectral calculation](../../Schiffer_Ansh/scratchpad/asymmetric-nodal-shell-exact-doublet.md)

Let \(p=(\delta_{e_1}-\delta_{-e_1})/(2i)\), with incident wave \(\sin x_1\). Its Fourier coefficients \(c_m\) equal \(-i\) on odd indices and zero on even ones. The incident expansion has terms \(i^{|m|}c_mJ_{|m|}(r)e^{im\theta}\). For large \(N\), discard all \(|m|\le N\) and in the remaining terms replace each radial function by
\[
 R_l(r)=J_l(r)-t_lY_l(r),\qquad t_l=J_l(a)/Y_l(a).
\]
Denote the sum by \(V_N\). Each pair \(m,-m\) gives a real multiple of \(R_l(r)\cos(l\theta)\) with odd \(l\), and \(V_N(a,\theta)=0\). The formula
\[
 R_l=(1-it_l)J_l+it_l H_l
\]
specifies its incoming measure and outgoing field. In particular its incoming Fourier coefficients are \(c_m(1-it_{|m|})\) for \(|m|>N\). The coefficients \(t_l\) decay as \(\exp[-2l\log l+O(l)]\), and are nonzero for large \(l\). The outgoing expansion converges on every compact radial interval away from the origin and agrees outside \(a\) with the outgoing disk solution for its trace there, by angular separation. It has nonzero far field.

On a fixed collar of \(b\), the analytic function \(V_N/\cos\theta\) and each fixed number of its real derivatives have norm \(\le\exp[-N\log N+O(N)]\). Indeed \(J_l(r)=O(C^l/l!)\) and \(t_lY_l(r)=O(C^l/l!)\) uniformly on a compact positive radial interval, with at most polynomial additional factors for fixed derivatives by the Bessel recurrences. The trigonometric polynomial \(\cos(l\theta)/\cos\theta\) for odd \(l\) has \(O(l)\) terms of bounded coefficients. Its fixed derivatives cost polynomial factors as well. The same estimates on any fixed complex angular strip establish angular analyticity.

For real \(s\) near zero use the real field
\[
 u_{N,s}(r,\theta)=J_1(r)\cos\theta+V_N(r,\theta)
                                      +sR_3(r)\cos3\theta .
\]
It vanishes on the fixed inner circle. Dividing by \(\cos\theta\) supplies a unique real analytic outer zero graph near \(b\) by the implicit function theorem, since \(J_1'(b)\ne0\). The radius differs from \(b\) in \(C^2\) by at most \(C(|s|+\exp[-N\log N+O(N)])\). This graph is strictly convex for small parameters.

One can keep the second shell eigenvalue at one. One state stays pinned by the field itself. The trace of the isolated two-eigenvalue cluster depends differentiably on the radial graph and its derivative varies continuously near the circle, by pullback of Dirichlet forms and a contour spectral projection. At \(s=0,V_N=0\), the outer velocity is
\[
 -\frac{R_3(b)}{J_1'(b)}(2\cos2\theta-1).
\]
The derivative of the trace is a nonzero constant times the integral of this velocity: the two equally normalized base conormals have squared sum constant on the outer circle. Its integral is nonzero and the inner wall is fixed. The trace at \(s=0\) differs from 2 by \(O(\exp[-N\log N+O(N)])\), by the form comparison. The uniform nonzero derivative yields a root \(s_N\) of the same order for trace minus 2. The spectral gap ensures multiplicity precisely two there.

For these two walls the specified field is the native real total field on both exteriors, since it is their common incident wave plus an outgoing wave and vanishes on both boundaries. Its scattered pattern contains the nonzero high modes from \(V_N\). Its incoming measure is \(p+h_Nd\sigma\). In the density \(h_N\), the discarded odd indices contribute \(+i\) on \(|m|\le N\), the base wave and control change only finitely many coefficients by \(O(1)\), and the tail on \(|m|>N\) is factorially small. Consequently
\[
 \|h_N\|_2^2=N+O(1),\qquad |\alpha|^2+|\beta|^2=1/2 .
\]
The actual graph distance \(\eta_N\) is positive: for the circular pair the nonzero large-order multipliers in (3) exclude \(p+h_Nd\sigma\). It satisfies \(\eta_N\le\exp[-N\log N+O(N)]\), hence \(Q_{\eta_N}\ge(1-o(1))N\). Applying (1) gives the reverse asymptotic bound. Thus the coefficient in (1) is sharp even with an exact double eigenspace and nonzero radiation.

## The qualitative bound near a noncircular pair

More generally, suppose a fixed reference pair has no returning input of the form \(\alpha\delta_d+\beta\delta_{-d}+h\,d\sigma\) with \(h\in L^2\) and \(|\alpha|^2+|\beta|^2=1\). Then the minimum tail norm of any such exact return tends to infinity as two physical walls approach this pair in \(C^2\), uniformly over directions and phases. Indeed, from a bounded sequence of tails one could extract a weakly convergent \(L^2\) subsequence, with convergent directions and atom coefficients. The incident fields converge in \(C^2\) on the fixed measurement ball: pointwise convergence of every derivative follows from weak convergence, with equicontinuity supplied by the uniform measure bound. The corresponding circle-pressure maps converge by the pullback argument of (2), now using collars of the reference walls. The limiting incident wave would give a return on the reference pair, contradicting the hypothesis. In particular the noncircular confocal doublet, whose full common space has smooth incoming data, also requires diverging compensation on approaching pairs. [Confocal common-space calculation](17-confocal-doublet.md)

The sharpness construction supplies one global mode with opposite incident atoms. Global finite-measure continuation of its second shell state remains open. For arbitrary pairs the preceding reference-pair hypothesis also remains unproved. [One-state optical test](03-incoming.md) · [All-orders formal deformations at a smooth incident background](../../Schiffer_Ansh/scratchpad/bifurcation.md)
