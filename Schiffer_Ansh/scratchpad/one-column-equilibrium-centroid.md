# A measured centroid from one small-body far column

In three dimensions let \(F_J(\omega,d)\) be the physical sound-soft far column, normalized by \(e^{ikr}/r\), for a single specified incident direction \(d\). No symmetry, connectivity of the material, or lower capacity bound is required. Suppose \(J\subset\overline B_R(o)\) and \(t=kR\) is below an absolute constant. Then \(F_J\) is nowhere zero and its continuous phase on the receiver sphere defines
\[
 b_{\rm obs}(F_J)=-{3\over4\pi k}\int_{S^2}\omega\arg F_J(\omega,d)\,d\omega .
\]
Any continuous lift of phase can be used; its constant integer ambiguity integrates to zero. The vector changes by **exactly** the translation of the obstacle, at any displacement. If \(\mu_J\) is the Newton equilibrium measure, then
\[
 \left|b_{\rm obs}(F_J)-\frac{\int x\,d\mu_J}{\operatorname{cap}(J)}\right|
       \le C k^2R^3 .                                                  \tag{1}
\]
In particular the data give a point within this distance of the convex hull of the actual material. A relative uniform complex error \(|\widetilde F-F|\le\eta |F|\), \(0\le\eta<1\), in continuous angular data incurs at most \(3\arcsin(\eta)/(2k)\) additional Euclidean error. Indeed the continuously matched phase errors are bounded by \(\arcsin\eta\), and \(\int|e\cdot\omega|d\omega=2\pi\) for each unit vector \(e\).

The same result holds for a properly nested pair \(K\subset D\subset\overline B_R(o)\) with \(F=F_K-F_D\), static mass \(\delta={\rm cap}(D)-{\rm cap}(K)\), and static signed centroid
\[
 b_0=\frac{\int x\,d(\mu_D-\mu_K)}{\delta},
\]
whenever at least one member is star-shaped. For unrestricted pairs, \(|b_{\rm obs}-o|\le (3+Ct^2)R\), the static centroid belongs to \(\overline B_{3R}(o)\), and
\[
 |b_{\rm obs}-b_0|\le C R\,\min\{1,\ t^2[1+\log(4\pi R/\delta)]^{1/3}\}.
                                                                         \tag{2}
\]
The static radius \(3R\) here is sharp even for smooth connected nested bodies. For each fixed pair (2) gives convergence of the measured center to the static one. The enclosure for an individual obstacle in (1) is stronger because its equilibrium measure is positive.

## An auxiliary real transmission problem on a sphere

Recenter at \(o=0\), use a guard radius \(R<s\le2R\), and rescale \(y=x/s,\ z=ks\). Use normalized area \(d\varsigma=dS/(4\pi)\) on the unit sphere for angular averaging and bilinear products below. For an obstacle \(J\) use the auxiliary Helmholtz equation at \(z\) inside the sphere and the decaying Laplace equation outside, continuous across the sphere with inside-minus-outside derivative jump \(\sigma\). Let \(P_J(z)\sigma\) be its trace. On the real axis \(P_J\) is real and symmetric. At zero its kernel is the exterior static Green function \(G_J^0\) restricted to the sphere, integrating against actual surface area. For \(z\ne0\) iterate the positive volume operator \(z^2G_J^0(1_{B_1\setminus J}\cdot)\). Its \(L^\infty\) norm before the factor \(z^2\) is at most \(1/2\), by the unit ball's Newton potential. The initial static trace operator has \(L^\infty\) norm at most one by the empty-body shell potential. The analytic even series for \(P_J(z)\) thus converges in a fixed complex disk with uniform bounds. [Spherical transmission problem](ordered-capacity-spherical-guard.md)

For nested \(K,D\) set \(M_z=P_K(z)-P_D(z)\). For real small \(z\), both \(M_z\) and \(M_z-M_0\) preserve nonnegativity. Indeed the static exterior Green functions are ordered when extended by zero through each solid, by Dirichlet comparison; every positive iterated kernel is then ordered term by term. Symmetry and positivity make
\[
 m_z=\langle1,M_z1\rangle,\qquad
 \beta_z=\frac{\langle\theta,M_z1\rangle}{m_z}
\]
real with \(m_z\ge m_0=\delta/(4\pi s)>0\), \(|\beta_z|\le1\). In these identities \(P_J(0)1=1-p_J\) on the unit guard. For complex bounded functions \(u,v\), \(|\langle u,M_z v\rangle|\le m_z\|u\|_\infty\|v\|_\infty\), with the bracket bilinear. This bounds the relative error independently of how small \(m_z\) is.

Let \(\mathcal D(z)=\Lambda_z-\Lambda_0\) be the exterior outgoing boundary correction, and \(g_e=(\partial_r-\Lambda_z)e^{iz e\cdot y}\). The actual guard source is \(\sigma_J^e=(I-\mathcal D P_J)^{-1}g_e\). Uniformly in \(J,e\) and in real \(\theta\),
\[
 \Re\sigma_J^e=1+O(z^2),\qquad
 \Im\sigma_J^e=z[3e\cdot\theta-a_J/s]+O(z^3),\qquad
 a_J={\rm cap}(J)/(4\pi).                                            \tag{3}
\]
Here is a uniform analytic justification, including when the guard approaches material. The constant-mode multiplier of \(\mathcal D\) is \(iz\); for higher degrees \(d_l=z^2/(2l-1-d_{l-1})\). For \(|z|<1/4\), \(d_1=z^2/(1-iz)\); by induction \(|d_l|\le 2|z|^2/(2l-1)\) for \(l\ge1\). Subtract the leading \(z^2/(2l-1)\) at each \(l\ge1\). The \(l=1\) remainder is \(O(|z|^3)\); the remaining ones are \(O(|z|^4/l^3)\). Their zonal operator series converges in \(L^\infty\) since the degree-\(l\) projection has norm at most \(2l+1\). The leading operator is bounded in \(L^\infty\): subtract the sphere's Newton operator with eigenvalue \(1/(2l+1)\). The resulting nonconstant-mode kernel is square-integrable by \(\sum_{l\ge1}(2l+1)[(2l-1)^{-1}-(2l+1)^{-1}]^2<\infty\). Thus \(\mathcal D=iz\Pi+O(z^2)\) analytically in this norm, and the inverse is uniformly analytic in a smaller disk. The incident plane has uniformly analytic smooth angular norms there, so \(\Lambda_0\) can be applied to its smooth power series. Expanding gives \(g_e=1+iz(3e\cdot\theta-1)+O(z^2)\); the contribution from \(\mathcal D P_J\) is \(iz\langle P_J(0)1\rangle=iz(1-a_J/s)\). All functions respect conjugation under \(z\mapsto-\bar z\). Uniform Cauchy estimates give (3), in particular the cubic imaginary remainder.

## The symmetric first moment in the far-field phase

The outgoing difference outside the guard has receiver integral \(s\int_{S^2}g_{-\omega}(U_K-U_D)\,dS\) after dividing by the free coefficient \(1/(4\pi)\). In terms of the normalized pairing the exact result is
\[
 F_K(\omega,d)-F_D(\omega,d)
          =s\,\langle \sigma_D^{-\omega},M_z\sigma_K^d\rangle .       \tag{4}
\]
Indeed the physical trace for \(J\) is \(P_J(I-\mathcal D P_J)^{-1}g_d\). The difference of these two maps factors as \((I-P_D\mathcal D)^{-1}M_z(I-\mathcal D P_K)^{-1}\). The transpose in the bilinear far integral moves its first inverse onto \(g_{-\omega}\), using the symmetric exterior operators. At zero frequency (4) gives \(s m_0=\delta/(4\pi)\), fixing its normalization.

Divide (4) by \(s m_z\). The real part equals \(1+O(z^2)\). In its imaginary part the two dipoles contract against the same first moment \(\beta_z\) by symmetry, giving
\[
 \arg(F_K-F_D)(\omega,d)
   = z[3(d-\omega)\cdot\beta_z-(a_K+a_D)/s]+O(z^3)                  \tag{5}
\]
on the continuous branch centered near zero. Formula (3), positivity with mass \(m_z\), and the Taylor expansion of \(\arctan\) justify the error uniformly. Consequently \(b_{\rm obs}=3s\beta_z+O(k^2s^3)\). Taking \(s\downarrow R\) proves the unconditional enclosure. The translation phase is \(k(d-\omega)\cdot o\), whose first angular moment adds exactly \(o\) irrespective of the choice of continuous branch. Changing \(F_\varnothing-F_J\) to \(F_J\) changes the phase by a constant, with no effect.

The multipole expansion on the guard and \(\int\theta_i\theta_j d\varsigma=\delta_{ij}/3\) give \(3s\beta_0=b_0\) exactly. Positivity of \(M_z-M_0\) yields \(|\beta_z-\beta_0|\le2(1-m_0/m_z)\). If either member is star-shaped, the [single-star modulus estimate](capacity-gap-one-star.md) and (4) give \(1\le m_z/m_0\le1+C t^2\) with \(s\le2R\). The single-obstacle case \(K=\varnothing\) follows from its explicit empty-inner trial as in the [phaseless estimate](one-phaseless-capacity-gap-and-forward-phase.md). The [stretched-log modulus estimate](nested-capacity-stretched-log-upper.md) gives \(m_z/m_0\le\exp[Ct^2(1+\log(4\pi R/\delta))^{1/3}]\) in general. Combining these facts proves (1)–(2).

## A single prescribed receiver through second angular order

Fix any \(\omega_0\in S^2\). The same enclosure and centroid accuracy hold for the entirely local estimator
\[
 b_{\rm jet}=-\frac{\nabla_{S^2}\arg F(\omega_0)}k+
       \frac{\Delta_{S^2}\arg F(\omega_0)}{2k}\,\omega_0 .
\]
It uses the complex value, two first tangential derivatives and the spherical Laplacian at one receiver. No phase unwrapping or prior location is required: use \(\nabla\arg F=\Im(\nabla F/F)\) and \(\Delta\arg F=\Im[\Delta F/F-(\nabla F\cdot\nabla F)/F^2]\), with the last dot bilinear. To verify the same bounds, differentiate (3) with respect to \(e\) in fixed local angular charts. The incoming plane and \(g_e\) have the same uniform analytic estimates after any fixed finite number of these derivatives, and the inverse operator is independent of \(e\). Equation (4) is linear in the receiver-side source, so the error in (5) is \(O(z^3)\) also in \(C^2(S^2)\), by smooth composition with the near-positive logarithm. Finally \(\nabla_S(\omega\cdot v)\) is the tangential projection of \(v\), and \(\Delta_S(\omega\cdot v)=-2\omega\cdot v\). These identities recover \(3s\beta_z\) from (5) up to \(O(k^2s^3)\), and grant exact translation covariance of \(b_{\rm jet}\).

For a multiplicative local error \(\widetilde F=s_1F\) with \(|s_1-1|,|\nabla_S s_1|,|\Delta_Ss_1|\le\eta<1\) at the receiver, the displayed differential formula bounds the additional jet error by
\[
  {1\over k}\left({3\eta\over2(1-\eta)}
                          +{\eta^2\over2(1-\eta)^2}\right).
\]
Second angular order is necessary for globally unambiguous translation recovery at a single fixed receiver, even if the shape is a known sphere. Translating parallel to \(\omega_0\) leaves the phase's tangential derivative unchanged. At \(\omega_0=d\) it leaves the value unchanged for every such translation; otherwise integer multiples of \(2\pi/[k(1-d\cdot\omega_0)]\) leave it unchanged. The full first jets coincide for these distinct translations.

## Sharp signed static centroid

Let \(K\) be the ball of radius \(a\) centered at zero, and add a small ball of radius \(\rho\) at \(x=r e\), \(a<r<R\). The static monopole and first moment increments are proportional, to first order as \(\rho\to0\), to those of the exterior Green function of the radius-\(a\) ball with pole at \(x\). This follows by the same static small-ball layer expansion used in the [capacity insertion proof](capacity-gap-folded-passages.md). Its image pole is at \(a^2 e/r\) with relative charge \(-a/r\). Therefore
\[
       b_0\longrightarrow
       {r-a^3/r^2\over 1-a/r}\,e=(r+a+a^2/r)e .
\]
First take \(\rho\downarrow0\), then \(a,r\uparrow R\) with \(a<r\). The limit is \(3Re\). Tethering and outward smoothing after the insertion, with sufficiently small errors in capacity and the first multipoles, gives connected strictly nested smooth examples as well.

**What worked.** Positivity of the difference of two real transmission kernels controls the error after normalization by an arbitrarily small signal. Symmetry forces the receiver and incident angular dipoles to have the same center; translating the phase recovers its position without an origin search.

**What failed.** The differential capacitary center of nested obstacles need not belong to either convex hull. A vanishingly small addition near a ball's outer pole can move the normalized differential moment almost three enclosing radii from the center.
