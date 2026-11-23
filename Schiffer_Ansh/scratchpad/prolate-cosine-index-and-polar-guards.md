# Irregular prolate zeros count the negative directions of the free cosine kernel

In three dimensions let \(A(x,y)=\cos(k|x-y|)/(4\pi |x-y|)\), \(k>0\), acting on real \(H^{-1}\) sources supported in a closed confocal prolate spheroid. Take focal half-distance \(f>0\), \(c=kf\), center \(b_0\), and fixed principal axis. In these coordinates the spheroid \(E_t\) has semiaxes \(a=ft,\ b=f\sqrt{t^2-1},\ b\), \(t>1\). With \(m=0,\ldots,n\), let \(J_{nm},Y_{nm}\) be the usual first and second kind radial spheroidal functions. The exact source-form index is
\[
 n_-(A|_{\overline E_t})=
 \sum_{n\ge0}\sum_{m=0}^n(2-\mathbf 1_{m=0})
          \#\{s\in(1,t):Y_{nm}(s)=0\}.
\]
The radical dimension is the sum of the same azimuthal multiplicities over \(Y_{nm}(t)=0\). The count at every exceptional radius uses the open upper endpoint. The focal segment adds no roots. The bound in Section 3 makes the number of angular orders to test finite using only \(ka\).

## 1. Radial separation and the focal segment

Write \(p(s)=s^2-1\) and use a real \(L^2(S^2,d\omega)\)-orthonormal angular basis \(\Phi_j\) of \(-\Delta_{S^2}+c^2\omega_3^2\) that also diagonalizes the azimuthal second derivative. The label \(j\) includes the sine and cosine when \(m>0\). The angular eigenvalue \(\lambda_j\) and radial normalization satisfy
\[
  (p R')'=\left(\lambda_j + m^2/p-c^2s^2\right)R,\qquad
  J_jY_j'-J_j'Y_j=1/(cp).
\]
The normalization has \(J_j+iY_j\sim(-i)^{n+1}e^{ics}/(cs)\). In the DLMF angular convention our \(\lambda_j\) includes the added \(c^2\). [Separated wave equation](https://dlmf.nist.gov/30.13) · [NIST radial normalization and Wronskian](https://dlmf.nist.gov/30.11)

At \(u=s-1\downarrow0\) the real regular solution has \(J_j=a_j u^{m/2}(1+O(u))\) with \(a_j\ne0\), including \(m=0\). The indicial equation is \(4\alpha^2=m^2\), and its larger-root power series has a nonzero constant factor. The regular field extends across both focal endpoints. It is the spherical plane-wave projection in Section 2. An irregular solution has infinite interior Dirichlet energy because the radial gradient term contains \(p|\partial_sR|^2\). On a small initial interval the Wronskian gives \((Y_j/J_j)'=1/(cpJ_j^2)\). Therefore
\[
 \frac{Y_j}{J_j}=
 \begin{cases}
 (2c a_j^2)^{-1}\log u+O(1),&m=0,\\
 -(2cm a_j^2)^{-1}u^{-m}(1+o(1)),&m>0 .
 \end{cases}
\]
In particular all ratios start at \(-\infty\), independent of the phase convention for the sign of \(J_j\). The separated real layer coefficient \(-kJ_jY_j\) tends to \(1/(2fm)\) for \(m>0\) and grows as \(|\log u|/(2f)\) when \(m=0\). Although each nonaxial angular density carried by \(d\omega\) collapses weakly to zero as a distribution on physical space, its self-energy need not tend to zero.

Each regular zero is simple in \(s>1\). At a regular zero \(s_*\), \(Y_j/J_j\) has leading part \(-[c p(s_*) J_j'(s_*)^2(s-s_*)]^{-1}\). Between successive poles this ratio is strictly increasing. The regular and irregular roots strictly alternate with an irregular root before the first regular one. For every fixed \(j\) there are infinitely many crossings at large radius by the trigonometric far asymptotic.

The segment itself supports no nonzero \(H^{-1}(\mathbb R^3)\) source. Its Newton capacity is zero. For example choose a longitudinal cutoff equal to one on an open neighborhood of the segment's axial projection and a cylindrical transverse cutoff equal to one for \(\rho<\epsilon^2\), decreasing linearly in \(\log\rho\) to zero at \(\rho=\epsilon\). Their product has energy \(O(1/|\log\epsilon|+\epsilon^2)\). Multiplying any smooth test by this product has vanishing \(H^1\) norm and preserves its values on a neighborhood of the segment. This also explains why the preceding nonaxial limit does not describe a new source supported on the segment.

## 2. Proof of the count and finite pressure correction

The interior Dirichlet count at fixed \(k\) is exactly the same sum with \(J_j\) in place of \(Y_j\). Indeed \(\lambda_1(E_t)\to\infty\) as \(t\downarrow1\) by a transverse one-dimensional Dirichlet interval inequality. All Dirichlet eigenvalues vary continuously and strictly decrease as the spheroid grows. Strict decrease follows by zero extension, min–max and interior unique continuation. A crossing of \(k^2\) occurs precisely when some \(J_j(t)\) vanishes. The number of independent fields there is the number of such real harmonics by angular separation, focal energy regularity and completeness. This proof counts simultaneous zeros in different angular channels with their full multiplicities and never differentiates a separation eigenvalue in \(k\).

At an interior nonresonant radius every supported real source splits as \(f_0=(-\Delta-k^2)\widetilde\phi+\eta\) with \(\phi\in H^1_0(E_t)\) and \(\eta\) on \(\partial E_t\). Its cosine energy is the sum of the shifted Dirichlet energy of \(\phi\) and the boundary cosine energy of \(\eta\). For the density \(\Phi_j\,d\omega\), pulled onto the physical wall, the outgoing radial extension equals \(ik J_j(s_<)(J_j+iY_j)(s_>)\Phi_j\). Indeed the normal derivative jump is \(-f p(t)[\partial_t w]=\Phi_j\) and the Wronskian gives this normalization. The real boundary coefficient is \(-kJ_j(t)Y_j(t)\). In smooth coordinates the finite angular sums are dense in the boundary energy space, so these signs count its entire negative inertia. Adding the interior count and applying the interlacing gives the displayed index. [General source splitting](cosine-source-polar-index.md) · [Prolate mode jumps and Herglotz normalization](prolate-one-column-support-budget.md)

At any exceptional radius the negative index equals its left limit. A finite strictly negative span persists after shrinking its distributions into a compact subset of \(E_t\) by a homothety about the center, followed by mollification if needed. The shrunk support fits a slightly smaller confocal guard and convergence holds in global \(H^{-1}\). Conversely index is monotone under inclusion. A radical source has cosine potential zero throughout the interior because it annihilates all interior test sources. Its Helmholtz equation then shows that the source is a surface charge. Inside, its \(j\) harmonic is proportional to \(J_j(s)Y_j(t)\), so exactly the modes with \(Y_j(t)=0\) can occur. A root of \(J_j(t)\) alone does not create a radical direction.

For a nested pair of sound-soft solids \(K\subsetneq D\), write \(\delta=\sigma_D-\sigma_K\), \(\Delta=F_D-F_K\), with the \(e^{ikr}/r\) far-field normalization. The measured Gram \(G_{il}=\langle\delta_i,A\delta_l\rangle\), with \(\delta_1=\Re\delta,\delta_2=\Im\delta\), uses the forward, backward and two angular pairings of that single column, as in the linked ball proof. Define
\[
 c_j=-i^n\int_{S^2} e^{ik b_0\cdot\omega}\Delta(\omega)\Phi_j(\omega)\,d\omega,
 \qquad v_j=(\Re c_j,\Im c_j)^T .
\]
Rotate \(\Phi_j\) to the chosen axes. Then \(c_j=\langle\delta,J_j(s)\Phi_j\rangle\). This follows from the angular projection of the plane wave, \(4\pi i^n J_j\Phi_j\), or from the far limit of the outgoing layer above. The equivalent boundary density per \(d\omega\) has coefficient \(c_j/J_j(t)\). At a nonresonant guard the exact boundary Gram and its finite truncation are
\[
 C=-k\sum_j \frac{Y_j(t)}{J_j(t)}v_jv_j^T,\qquad
 C_L=-k\sum_{j\in L}\frac{Y_j(t)}{J_j(t)}v_jv_j^T .
\]
Take \(L\) containing all negative weights. Then
\[
                 n_-(G-C_L)\le N_<(E_t;k^2).
\]
When the true and rival walls both lie strictly inside the guard, zeros on the left also count. More generally one exposed source-wall patch strictly inside suffices. Every real dependence of the two compact potentials would force a conormal quadrature to vanish on an exposed wall patch. That phase already has zero wall values. Cauchy uniqueness would give a constant-phase total exterior field, contradicting the incident plane plus outgoing decay. Thus projecting a nonpositive compact-potential subspace to the negative Dirichlet space is injective. At an interior-resonant guard, restrict the tested real quadratures to the common orthogonal complement of the \(v_j\) for which \(J_j(t)=0\), and omit those angular orders. The source on that subspace annihilates each resonant Dirichlet eigenfunction. Its Dirichlet inverse on the spectral complement still supplies an equivalent boundary source, unique modulo modes of vanishing boundary energy.

Each fixed finite calibration is Lipschitz stable away from its included regular zeros. With \(\|\Delta-\widetilde\Delta\|_{L^2}\le e\), the perturbation in \(C_L\) has operator norm at most \(k\max_{j\in L}|Y_j/J_j|\,(2\|\Delta\|_2+e)e\) by Bessel's inequality in the orthonormal angular basis. The two point readings in \(G\) also need their ordinary pointwise error bounds. Close to a regular pole the displayed condition number can be large. The finite receiver test avoids inversion of an infinite high-order series.

## 3. A constructive angular cutoff and a long guard

Here is an explicit sufficient cutoff independent of the focal aspect ratio. First consider any test ellipsoid with longest and shortest semiaxes \(A,B\) in the same confocal family. For the unit angular density \(\Phi_j\,d\omega\) on that wall its Newton energy is at least
\[
           \frac{1}{A\sqrt{1+4\lambda_j}} .
\]
Indeed pull the full-space Newton Fourier integral back through \(T=\mathrm{diag}(B,B,A)\). Its multiplier divided by \(\det T\) is at least \(1/A\) times the round one since \(|T^{-T}\xi|\le|\xi|/B\). On the round sphere the Newton-layer eigenvalues per \(d\omega\) are \(1/(2\ell+1)\). Jensen's inequality for \(u\mapsto(1+4u)^{-1/2}\) and \(\langle\Phi_j,-\Delta_{S^2}\Phi_j\rangle\le\lambda_j\) prove the bound.

With \(r=|T(\omega-\omega')|\), the radial kernel \(K=(\cos(kr)-1)/(4\pi r)=-(4\pi)^{-1}\int_0^k\sin(sr)\,ds\) has bounds \(4\pi(|K|,|K'|,|K''|)\le(k,k^2/2,k^3/3)\). Away from the diagonal, \(|\nabla_S r|\le A\) and \(|\Delta_S r|\le 2A+2A^2/r\) by the ordinary Hessian of distance and \(\Delta_S T\omega=-2T\omega\). These are distributional bounds as well since the first derivative is bounded and the diagonal point has vanishing boundary flux. Also \(r\ge B|\omega-\omega'|\) and \(\int |\omega-\omega'|^{-1}\,d\omega'=4\pi\). The kernel \((-\Delta_\omega+c^2\omega_3^2)K\) thus has both Schur integrals at most
\[
 H(A,B)=A^2k^3/3+Ak^2+c^2k+A^2k^2/B .
\]
Integrate by parts in one angular argument to bound the absolute correction to the \(j\)-th Newton diagonal by \(H/\lambda_j\). The cosine surface energy in this channel is strictly positive whenever \(\lambda_j\ge1\) and \(\lambda_j>5(AH)^2\).

Apply this estimate on the **larger** confocal ellipsoid of major semiaxis \(A=2a\), whose minor semiaxis is \(B=\sqrt{4a^2-f^2}\ge\sqrt3\,a\). If \(\lambda_j>(2ka)^2\), the radial ODE forbids a regular zero all the way to that larger wall. In fact multiply \(J_j\) by its sign near the segment. Then \(pJ_j'\) starts at zero, and is increasing as long as \(J_j>0\), so \(J_j\) cannot cross zero there. At the larger wall the preceding Schur estimate gives \(Y_j/J_j<0\). The Wronskian makes this ratio strictly increasing on the whole interval; hence this angular channel contributes neither a regular nor an irregular zero at any smaller confocal size. The angular min–max bound \(n(n+1)\le\lambda_{nm}\) therefore allows one to skip every degree with
\[
      n(n+1)>\max\{1,(2ka)^2,5[A H(A,B)]^2\}.
\]
Since \(c\le ka\) and \(A/B\le 2/\sqrt3\), the cutoff can depend on \(ka\) alone, even if the original minor axis is arbitrarily small. This is a conservative sufficient stopping rule. It also proves that the channelwise focal signs are simultaneous for all modes on a sufficiently thin member of each fixed focal family.

For a concrete comparison put \(kb=2\) and take arbitrary \(kf>0\). The enclosed coaxial round ball \(B_b\) has a negative cosine direction since \(kb>\pi/2\). Yet \(N_<(E_t;k^2)=0\) for every major semiaxis in this class. Each transverse coordinate gives its one-dimensional Dirichlet interval bound and both together give \(\lambda_1(E_t)\ge\pi^2/(2b^2)>k^2\). The finite prolate correction thus gives a positive definite matrix for every strictly nested physical pair strictly inside, at arbitrarily large electrical length. The circumscribed round ball can have arbitrarily many negative Dirichlet modes and its two-quadrature index restriction alone becomes vacuous.

## 4. Round comparison brackets and a one-mode nonspherical calibration

List all positive spherical irregular roots \(x_q\) in increasing order, repeating their angular multiplicities. For fixed \(c>0\), denote by \(a_q\) the confocal prolate semimajor axis at its \(q\)-th irregular crossing, in the same multiplicity convention. The inclusion of the round ball of radius \(b\), and containment in the round ball of radius \(a\), imply
\[
           \max(c,x_q)\ \le\ k a_q\ \le\ \sqrt{x_q^2+c^2}.
\]
Indeed cosine-form negative index is monotone under support inclusion and the two exact formulas count strictly earlier crossings. This also holds with all irregular roots replaced by regular roots by ordinary Dirichlet domain monotonicity. For the irregular formula alone there is no use of an ordering of zeros between different prolate angular eigenfunctions. The brackets hold separately in each symmetry subspace selected by azimuth and equatorial parity since both round comparison regions share these symmetries. For large \(x_q\), the width of the displayed bracket is at most \(c^2/(2x_q)\).

If \([kb,ka]\) avoids both kinds of spherical roots, the finite negative-weight angular list for this prolate guard is precisely the list for the round ball of radius \(b\), with each round degree \(\ell\) split into \(n=\ell\) and its \(m\) channels. To see this, continuously increase focal half-distance from zero to \(f\), keeping \(b\) fixed. All the intermediate guards are between these same two balls. Their strictly lower source indices are constant under the sandwich, also after a small confocal enlargement or reduction at each positive focal parameter by the endpoint margins. Thus a zero \(Y_{nm}\) at an intermediate guard is impossible, since it would force a jump on enlargement. The same sandwich argument with the Dirichlet count rules out a regular zero. The real boundary layer diagonal for each angular mode varies continuously. This is immediate by its integral energy on the affine image of the sphere, with the kernels bounded in absolute value by \(1/(4\pi b|\omega-\omega'|)\), and from continuity of the normalized angular eigenfunction in the fixed azimuth and parity. At zero focal length these angular eigenfunctions are the real spherical harmonics. No radial normalization through the singular \(c=0\) coordinate chart is needed.

For example, take \(k=1,\ f=1,\ b=2,\ a=\sqrt5\). The only spherical negative layer order in this bracket is the monopole. The first irregular spherical root is \(\pi/2\), the next is the first root of \(y_1\) and is greater than \(3\pi/4>\sqrt5\), and the first regular spherical root is \(\pi\). For the middle inequality use \(-x^2 y_1(x)=\cos x+x\sin x>0\) through \(3\pi/4\), plus the monotonicity in order of the first \(Y_\nu\) zero. Hence the **single prolate monopole** \(j=(0,0)\) is the entire negative list of the nonspherical guard. Measuring this one native mode in addition to the two original optical pairings suffices to obtain the positive definite corrected matrix. [Distribution and monotonicity of Bessel zeros](https://dlmf.nist.gov/10.21)

The native coefficient on this example is certified to satisfy
\[
                  -.552 < -kY_{00}(t)/J_{00}(t) < -.550 .
\]
Here is an independent integral route that avoids evaluating a special function at nearly cancelling inputs. Let \(h\) be the positive even principal angular eigenfunction normalized to mean one on \([0,1]\). In the one-dimensional equation \(L h=\lambda h\), \(L=-\partial_z[(1-z^2)\partial_z]+z^2\), choose the degree-14 even Legendre polynomial \(p\) and rational \(\lambda_0\) in the checker. Exact rational coefficient arithmetic proves \(\|(L-\lambda_0)p\|_\infty<10^{-14}=\epsilon\), \(.89<p<1.11\), and \(\int_0^1p=1\). Since \(h>0\), integration against \(h\) gives \(|\lambda-\lambda_0|\le\epsilon/.89\). For a zero-mean even \(e\) solving \(-[(1-z^2)e']'=g\), integration from both endpoints gives \(\|e\|_\infty\le\|g\|_\infty\int_0^1\min(z,1-z)/(1-z^2)\,dz<.432\|g\|_\infty\). Use \(e=h-p\), \(0\le\lambda\le 1/3\) by the constant trial, to obtain \(\|h-p\|_\infty<3\epsilon\).

The axial plane projection and the cosine layer trace at its north pole give
\[
 J=\frac{\int_0^1\cos(\sqrt5\,z)h(z)\,dz}{h(1)},\qquad
 -kJY=\frac{1}{h(1)}\int_0^{\sqrt2}
 \frac{\cos(u\sqrt{8+u^2})}{\sqrt{8+u^2}}h(1-u^2)\,du .
\]
The substitution \(u=\sqrt{1-z}\) removes the apparent layer singularity exactly. Interval quadrature on \(16{,}384\) closed subintervals includes the above uniform angular error and yields the bracket for \((-kJY)/J^2\). The conservative necessary inequality \(G+.552\,v_{00}v_{00}^T\succ0\) needs neither a fitted radial weight nor any other angular harmonics. [Rational angular residual and 144-bit interval verifier](prolate_monopole_guard_certificate.py)

**What worked.** The focal Wronskian fixes the initial sign in every azimuthal sector, the surface jump measures each boundary correction, and angular differentiation of the cosine remainder gives an a priori finite search. **What failed.** Counting regular roots alone misses the wall contribution between consecutive regular crossings. Truncating a measured series without certifying the signs of the omitted weights can reverse the required inequality. The explicit cutoff ensures those signs but can be much larger than the actual list of affected modes.
