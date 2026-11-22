# Excluding a second coordinate radius near a disk at any frequency

**Theorem.** Fix \(k>0\), one incident direction, either boundary condition, a disk radius \(A>0\), and a degree bound \(P<\infty\). There is a positive \(\delta=\delta(k,d,A,P,B)\) with the following property. Normalize the exterior map at infinity and write
\[
 f(t)=a_0+a t+\sum_{j=1}^{p}b_j t^{-j},\qquad a>0,\quad
 |a-A|+\sum_j |b_j|<\delta,\qquad p\le P .
\]
Suppose the map is one-to-one and regular on \(|t|\ge1\), and has simple finite critical points with distinct critical values, as in the [continuation proof](algebraic.md). This obstacle is distinguished by its single complex far field from **every** obstacle in that Laurent-polynomial class. The competitor has no initial bound on its coefficient sizes, degree, diameter, or distortion. There is no upper bound on \(kA\). The neighborhood width is qualitative.

## Experiment. Can either endpoint of the radius search hide a competitor?

Remove \(a_0\) by translation and remove the common incident phase. The continuation proof makes the competitor a circle of radius \(R\ne1\) in the parameter plane of the *same* \(f\). In particular it has the same degree. Assume for contradiction a sequence of near-disks violates the conclusion, with \(a_i\to A\), all \(b_{ij}\to0\), \(p_i\le P\), and radii \(R_i\ne 1\). Append zero coefficients up to \(P\) when taking limits.

### The large and ordinary radius limits

On every fixed circle well outside the limiting disk the physical fields of the true obstacles converge in their Cauchy traces to the disk field. One justification uses boundary diffeomorphisms that tend smoothly to the identity and equal the identity near the outer circle. The truncated exterior Helmholtz form with exact outgoing Dirichlet-to-Neumann map, pulled back to the fixed annulus, converges in operator norm between \(H^1\) and its dual, with zero inner trace imposed in the soft case. Bounded invertibility of the reference scattering problem gives convergence of solutions in \(H^1\). Near a larger circle interior elliptic estimates give convergence of their derivatives. The same argument gives continuous first derivatives in any smooth finite-dimensional family of perturbations near a disk: the coefficient matrices, volume density, incident forcing and bounded inverse are continuously differentiable there. These statements apply to either homogeneous inner boundary condition.

Green representation on a fixed enclosing circle therefore gives uniform outgoing \(O(|x|^{-1/2})\) decay of the scattered fields and their first gradients, with one constant for the sequence. If \(R_i\to\infty\), the entire rival boundary leaves that circle, as \(f_i(R_i e^{i\theta})=a_i R_i e^{i\theta}+o(1)\) uniformly. For soft obstacles a farthest rival boundary point contradicts the unit incident modulus. For hard obstacles take a support maximum in direction \(d\), which also escapes to infinity, and use the incident normal derivative of modulus \(k\). In each case the outward ray places the point on the boundary of the unbounded common exterior. Thus the radii are bounded above.

If a subsequence \(R_i\to R_*>0\), the two physical boundaries converge smoothly to the concentric circles of radii \(A\) and \(AR_*\). Their far fields agree in the limit by the same norm-continuity argument. Different concentric disks have different one-wave data at every \(k\): in an intervening circular annulus with the same homogeneous conditions on both walls the radial energy excludes all angular degrees \(|n|>k\max(A,AR_*)\), while a plane wave has nonzero regular Bessel terms in every degree and an outgoing Hankel term cannot cancel a regular term throughout an interval. Therefore \(R_*=1\).

### The collapsing radius limit

Suppose \(R_i\to0\) and let \(\epsilon=a_iR_i\to0\). The rival's physical exterior, on scaling lengths by \(\epsilon\), has normalized conformal map
\[
g(\xi)=\epsilon^{-1} f_i(R_i\xi)
=\xi+\sum_{j=1}^{P}c_j \xi^{-j},\qquad |\xi|>1 .
\]
The coefficients are uniformly bounded even if a rival approaches loss of boundary regularity. In fact the positively oriented area \( (2i)^{-1}\int_{\partial K}\overline z\,dz\) of the normalized obstacle \(K\) is \(\pi(1-\sum j|c_j|^2)>0\), by Fourier orthogonality. Consequently \(|g-\xi|\) and \(|g'|\) have degree-dependent uniform upper bounds on \(|\xi|\ge1\). At large radii \(g-\xi=O_P(1/|\xi|)\), \(g'-1=O_P(|\xi|^{-2})\), uniformly in these coefficients.

Pick one sufficiently large fixed \(L=L(P)\). For \(\Omega=B_L\setminus\overline K\) put \(M=\|v\|^2_{L^2(\Omega)}\), \(E=\|\nabla v\|^2_{L^2(\Omega)}\), and \(S=\|v\|^2_{L^2(\partial B_L)}\). The uniform bound
\[
M\ \le\ C_{P,L}(E+S) \tag{1}
\]
holds for every \(v\in H^1(\Omega)\). Indeed \(g^{-1}(\Omega)\) lies between \(|\xi|=1\) and a graph \(r=h(\theta)\), with bounded \(h,h'\) and \(L/2<h<2L\). To see this, \(|g|<L\) for \(1\le r\le L/2\), and \(\partial_r|g|>1/2\) thereafter for large \(L\), by the large-radius estimates. The implicit formula bounds \(h'\). The arclength density of the physical outer circle with respect to \(\theta\) is bounded above and below since \(|g'|\) is close to one there. Planar Dirichlet energy is conformally invariant, and the volume Jacobian \(|g'|^2\) is bounded above. In parameter coordinates the fundamental theorem on each radial segment gives
\[
\int_1^{h(\theta)} |v\circ g|^2r\,dr \le C_L\left(|v(g(h(\theta)e^{i\theta}))|^2+
\int_1^{h(\theta)}|\partial_r(v\circ g)|^2r\,dr\right).
\]
This proves (1) by integration and density. Individual maps are regular on the closed annulus, though no uniform lower bound on \(|g'|\) at the inner circle was used.

The scaled wavenumber is \(s=k\epsilon\). For \(s\) sufficiently small the exterior outgoing Dirichlet-to-Neumann map \(T_s\) on \(\partial B_L\) satisfies
\[
-\Re\langle T_s f,f\rangle\ge \frac{c_L}{1+|\log s|}\|f\|_{L^2(\partial B_L)}^2.
\]
For \(n\ge1\) its multiplier satisfies \(LsH_n'(Ls)/H_n(Ls)=-n+Ls H_{n-1}(Ls)/H_n(Ls)\), with \(H_n=H_n^{(1)}\). Nicholson's integral gives \(|H_{n-1}(x)|\le |H_n(x)|\) for \(x>0\); thus the real part of the left side is at most \(-1/2\) for \(Ls\le1/2\). The absolute index handles negative modes. For \(n=0\), the usual small-argument expansions give \(\Re(xH_0'(x)/H_0(x))\sim1/\log x<0\). This proves the bound. [Nicholson integral](https://dlmf.nist.gov/10.9.E30) · [Bessel limiting forms](https://dlmf.nist.gov/10.7) · [Bessel recurrence](https://dlmf.nist.gov/10.6)

Choose \(\eta\) a fixed smooth radial cutoff that vanishes near all normalized \(K\) and equals one near \(\partial B_L\). This is possible by the uniform bound on \(g-\xi\). The comparison field \(b=\eta e^{isx\cdot d}\) satisfies both homogeneous inner boundary conditions. For the actual total field \(u\), \(v=u-b\) has homogeneous outgoing outer boundary data and Helmholtz source \(-(\Delta+s^2)v=(\Delta+s^2)b\) uniformly bounded in \(L^2\). Its real variational form satisfies
\[
E-s^2M-\Re\langle T_s v,v\rangle
\ \ge\ \frac{c_{P,L}}{1+|\log s|}(E+S)
\]
for all sufficiently small \(s\), by (1). Testing with \(v\), (1) bounds the absolute right-hand side by \(C_{P,L}(E+S)^{1/2}\). Thus the *scattered* field on \(\partial B_L\), where \(b\) is the incident wave, has \(L^2\) norm \(O_{P,L}(1+|\log s|)\).

In unscaled physical coordinates let \(\alpha_n\) multiply \(H_{|n|}(k r)e^{in\theta}\) in the outgoing expansion about zero. For each fixed \(n\ne0\) this trace estimate at \(r=\epsilon L\) gives
\[
|\alpha_n|\le C\,\frac{1+|\log(k\epsilon)|}{|H_{|n|}(k\epsilon L)|}\ \longrightarrow\ 0 .
\]
The corresponding far-field Fourier coefficient is a fixed nonzero multiple of \(\alpha_n\), independent of the radius or obstacle. A disk of radius \(A>0\) has a nonzero coefficient in every sufficiently high fixed degree, since its multiplier is \(-J_n/H_n\) or \(-J_n'/H_n'\) evaluated at \(kA\), and both numerators are nonzero for all sufficiently large \(n\) at fixed argument (by their power series). Equality of the rival's pattern to the true near-disk pattern contradicts the latter's convergence to the disk field. This excludes \(R_i\to0\) for both boundary conditions, including degenerating rival shapes.

### Eliminate two radii coalescing at one

The preceding limits imply \(R_i\to1\). Let \(F_n(f,R)\) be one fixed complex angular Fourier coefficient of the far field for the physical boundary \(f(R e^{i\theta})\), using the same incident wave throughout. Near \(f(t)=At,\ R=1\) it is a \(C^1\) function of the coefficients and the radius, by the smooth domain pullback above. Choose an integer \(n>kA\). On a disk, this coefficient is a nonzero factor independent of \(R\) times \(J_n(kAR)/H_n(kAR)\) or \(J_n'(kAR)/H_n'(kAR)\). Its \(R\)-derivative at the reference point is nonzero. For Dirichlet data this follows from the Bessel Wronskian. For Neumann the derivative with respect to argument is \((n^2/x^2-1)(J_nH_n'-J_n'H_n)/(H_n')^2\) by the Bessel equation, also nonzero at \(x=kA\).

Choose a fixed real linear functional on \(\mathbb C\) making this derivative strictly positive. By continuity its derivative in \(R\) remains positive throughout a neighborhood of the disk and radius one. Applying this functional and integrating in \(R\) between \(1\) and \(R_i\) contradicts \(F_n(f_i,1)=F_n(f_i,R_i)\) for all sufficiently large \(i\). This proves the theorem.

**What worked.** The branch covering reduces distant rivals to a single real scale. Collapse is the singular case: small normalized derivative on the rival boundary could invalidate ordinary uniform smooth-domain estimates. In two dimensions the conformal energy identity, an upper bound on the Jacobian, and a logarithmic loss in the outer trace estimate still exclude collapse. A nonzero disk derivative excludes the final nearby pair even when both true obstacles and radii vary.

**Where it stops.** The argument uses finite Laurent degree and the distinct-branch-value classification. It does not bound the neighborhood width or exclude two isolated radii for a Laurent oval far from a circle. For an unrestricted \(C^2\) competitor there is no reduction to the same conformal map.
