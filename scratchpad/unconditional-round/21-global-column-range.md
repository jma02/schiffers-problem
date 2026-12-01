# The critical operator range for a single incoming plane

Fix a wavenumber \(k>0\) and a nonempty bounded sound-soft obstacle \(D\) with \(C^2\) wall and connected exterior in dimension \(n\ge2\). In the unitary normalization write \(S_D=I+F_D\) and \(T_D=(F_D^*F_D)^{1/2}\) on angular \(L^2\). These operators depend on the proposed geometry. The observed column for incidence \(d\) is \(f=F_D\delta_d\). Then
\[
       f\in\bigcap_{0<s<1}\operatorname{Ran} T_D^s,\qquad
       f\notin\operatorname{Ran}T_D .
\]
The endpoint matters even for two genuine obstacles, as the examples below show. If a competitor's full range contains the measured column, or if its fractional range at even one \(s<1\) excludes that column, the competitor cannot be the true obstacle. This is a necessary condition for both nested and crossing pairs and uses only the supplied column as measured input. Testing it involves the model of the proposed competitor.

## Why the precise threshold is one

The unitarity of \(S_D\) makes \(F_D\) normal. Write \(F_D\phi_j=\lambda_j\phi_j\) in an orthonormal basis on the complement of its kernel; these nonzero eigenvectors are smooth. The coefficients of \(f\) in this basis are \(\lambda_j\overline{\phi_j(d)}\). It is orthogonal to the kernel since \(F_D^*\) annihilates that space. For every \(\epsilon>0\),
\[
 \|\phi_j\|_\infty\le C_\epsilon|\lambda_j|^{-\epsilon}.
\]
In fact the smooth kernel gives \(\|\phi_j\|_{H^m}\le C_m/|\lambda_j|\) for all \(m\). Interpolating with the unit \(L^2\) norm and using Sobolev embedding at a fixed order above \((n-1)/2\) proves the bound by choosing \(m\) large. The singular values \(|\lambda_j|\) decrease faster than any power of \(j\), by factoring through \(H^m\) and the spherical harmonic expansion of its embedding. For \(s<1\), choose \(\epsilon<1-s\); then \(\sum_j |\lambda_j|^{2(1-s)}|\phi_j(d)|^2<\infty\). The same argument with a higher embedding order covers any finite-order incident angular distribution in place of \(\delta_d\).

At the endpoint, \(\operatorname{Ran}T_D=\operatorname{Ran}F_D\) by normality. A preimage of \(f\) in \(L^2\) would give an entire incident field consisting of a single plane plus an \(L^2\) angular density with zero scattered field. It would vanish on the whole Dirichlet wall. The entire single-atom zero-set theorem excludes a wall patch for such a field. This uses the real obstacle boundary, beyond the smooth-operator proof of the fractional statement. [Single-atom range theorem and proof](../traveling-atom-range.md)

## Exact comparison for an interior disk

Take \(D=B_b(0)\) in the plane with \(kb<j_{0,1}\) to avoid missing angular orders, and \(K=B_a(c)\), \(|c|+a<b\). Illuminate \(K\) by the prescribed plane and test its actual column \(f_K\) against \(T_D\). For \(c=0\), \(f_K\in\operatorname{Ran}T_D\). For \(c\ne0\),
\[
       f_K\in\operatorname{Ran}T_D^{1/2},\qquad
       f_K\notin\operatorname{Ran}T_D^s\quad (s>1/2).
\]
Thus strict nesting alone does not put the smaller obstacle's plane column in the full range for the larger one. A translation, however small, changes which part of the range test excludes equality.

Indeed the positive multipliers of \(T_D\) at orders \(\pm m\) are \(t_m=2|J_m(kb)/H_m^{(1)}(kb)|\). At large \(m\) they are comparable above and below to \((kb/2)^{2m}/[m!(m-1)!]\). In the concentric case the physical coefficients have the same form at \(a\) times a unit-modulus input phase and a harmless common normalization. Dividing by \(t_m\) leaves a square-summable, geometrically decaying sequence. [Large-order Bessel formulas](https://dlmf.nist.gov/10.19.i)

In the shifted case the outgoing wave continues throughout \(\mathbb R^2\setminus\{c\}\) by the disk expansion. Its singularity at \(c\) is nonremovable, as an entire outgoing field is zero and the incident plane never vanishes. The infimum of the excluded radii of its outgoing expansion about zero is therefore \(|c|\). A smaller excluded disk would give regular continuation through \(c\), agreeing with the existing field off the disk and point by connectedness. If \(f_m\) are the angular Fourier coefficients of \(f_K\), the fixed-radius Hankel expansion gives
\[
 \limsup_{m\to\infty}\left((m-1)!\max(|f_m|,|f_{-m}|)\right)^{1/m}
 = k|c|/2 .
\]
For any \(|c|<b'<b\), division by \(t_m^{1/2}\) hence leaves coefficients \(O(\sqrt m\,(b'/b)^m)\). For \(s>1/2\), on a subsequence at least one coefficient is bounded below by \(C^m/(m-1)!\) with \(C>0\). The extra factorial power in division by \(t_m^s\) precludes square summability. This proves the two claims including the half-power endpoint. [Expansion radius recovered from far coefficients](../../Schiffer_Ansh/scratchpad/complex-support.md)

**A consequence for arbitrary outgoing data in every dimension.** The ranges \(\operatorname{Ran}T_{B_1}^{s_1}\) and \(\operatorname{Ran}T_{B_2}^{s_2}\) for two balls with distinct centers have zero intersection whenever both \(s_i>1/2\). The radii are arbitrary, and finite missing angular orders are harmless. To see this, a column in one such range has degree-\(\ell\) angular coefficients bounded in block \(L^2\) norm by a constant times \(|J_\nu(kb)/H_\nu^{(1)}(kb)|^s\), with \(\nu=\ell+(n-2)/2\) about that center. Changing the center multiplies the far field by the corresponding receiving phase. The outgoing radial factor at any fixed positive radius is proportional to \(r^{-(n-2)/2}H_\nu^{(1)}(kr)\), times a phase and a fixed normalization. For \(s>1/2\) their product decays faster than geometrically in \(\ell\), uniformly on compact radial intervals; the sphere multiplicities and fixed derivatives add only polynomial factors there. Consequently the outgoing germ extends on the whole punctured space. The two continuations from infinity agree on the connected complement of both centers and together give an entire outgoing solution. Its far field is zero.

For arbitrary obstacles, a measured collision would place the same nonzero column strictly at the endpoint for both candidates. The two-ball proof relies on unusually strong extension of the outgoing field in the ball's fractional ranges. An argument for a general wall would need to control the corresponding joint ranges or show geometric incompatibility of the two endpoint preimages. The reciprocal model in the companion note preserves all subcritical range spaces of a genuine outer obstacle while matching an inner plane column. [Model and scope](19-tail-range.md)
