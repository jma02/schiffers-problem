# A physical three-dimensional obstruction to the two-path planar test

The two real characteristic points associated with a complex point of a plane suffice for the planar Dirichlet continuation argument. In three dimensions the corresponding set is a circle. The failure of the two-point version already occurs for the actual sound-soft ball and a single traveling plane wave, even when the *entire* observation plane has a fixed positive distance from the ball.

## 1. The traveling-wave ball field is singular on its complex null cone

Let the ball have real center \(y\), positive radius \(a\) and incident wave \(e^{ikd\cdot x}\) at real \(k>0\). Put \(r^2=(z-y)\cdot(z-y)\), \(p=d\cdot(z-y)\) using the complex bilinear scalar product. Up to an overall nonzero constant the total has the representation

\[
 F(r,p)=e^{ikp}-\sum_{\ell=0}^{\infty}(2\ell+1)i^\ell
 \frac{j_\ell(ka)}{h_\ell^{(1)}(ka)}h_\ell^{(1)}(kr)P_\ell(p/r).
\]

It is jointly holomorphic on \(\mathbb C^*\times\mathbb C\). Indeed the large-order fixed-argument bounds give \(|j_\ell(ka)/h_\ell^{(1)}(ka)|\le C^{\ell+1}/[(2\ell+1)!!(2\ell-1)!!]\); on each compact annulus of complex \(r\), \(|h_\ell^{(1)}(kr)|\le C_1^{\ell+1}(2\ell-1)!!\), directly also from the finite exponential/Bessel-polynomial formula. On compact \((r,p)\) sets \(|P_\ell(p/r)|\le C_2^{\ell+1}\) by the Legendre recurrence. The resulting normally convergent series establishes the assertion. For real \(x\ne y\), the evaluation at positive \(r\) is therefore a Helmholtz continuation of the physical exterior total field throughout the punctured space.

At any complex \(z_0\ne y\) on the null cone, the gradients of \(r^2,p\) are independent. A nonzero null vector cannot be a complex multiple of the unit real vector \(d\). Choose a local holomorphic section \(z=Z(q,p)\) for \((r^2,p)\) through \(z_0\). Equivalently choose full coordinates \((q,p,t)\); the analytically continued formula is independent of \(t\). If any local holomorphic germ of this total field extended through \(z_0\) from a square-root branch, restricting it to a section would give a holomorphic \(H(q,p)\) with \(F(r,p)=H(r^2,p)\) on one sector for all nearby \(p\). The Laurent coefficients of \(F\) in \(r\) at zero depend holomorphically on \(p\) on the whole complex plane, as follows from their integrals on a fixed circle. The sector identity forces each negative coefficient to vanish on an open disk in \(p\), hence identically. Standard normal convergence of the Laurent series on compact product sets then extends \(F\) to a holomorphic function at \((0,0)\). In particular the real continued field is bounded near \(y\). A bounded Helmholtz solution in a punctured real three-ball has a removable isolated singularity (equivalently expand into spherical harmonics and exclude all singular radial coefficients). The scattered wave would thus be an entire outgoing Helmholtz solution, hence zero by outgoing uniqueness. The incident plane wave alone never vanishes on the real ball surface. This contradiction proves nonextendibility at every smooth nonzero point of the complex null cone. The same argument works on any complex two-plane on which the restrictions of \(d(r^2),dp\) have rank two at the cone point.

## 2. An explicit free slice

Take \(y=e_3\), \(0<a<1/2\), \(d=e_1\), and complexify the real plane \(x_3=0\). At complex observation points \(z(s)=is e_2\), \(0\le s<1\), one has \(r^2=1-s^2>0\) and \(p=0\), so the physical real-center branch continues along this path until the endpoint. The two real characteristic paths of this planar slice are \(\pm s e_1\). Their distance from \(y\) is at least one. In fact the entire slice is physically free. At \(z(1)=ie_2\) the null-cone equation holds. In the two complex slice coordinates \((z_1,z_2)\), one has \(r^2=z_1^2+z_2^2+1\), \(p=z_1\), with independent differentials at \((0,i)\). Section 1 rules out holomorphic continuation of the *slice field itself* through this endpoint.

For a general complex observation point \(x+i v\), the real centers \(y\) on its null cone satisfy \((y-x)\cdot v=0\), \(|y-x|=|v|\). They form an \((n-2)\)-sphere when \(v\ne0\). At \(ie_2\) this sphere is the equatorial circle in the \((e_1,e_3)\)-plane and contains the actual ball center \(e_3\) in addition to the two planar test points \(\pm e_1\).

There is actual blowup along this one test path. At \(p=0\) the odd modes vanish and each \(i^{2m}P_{2m}(0)>0\). For real \(r>0\), abbreviate \(j_a=j_\ell(ka),y_a=y_\ell(ka),j_r=j_\ell(kr),y_r=y_\ell(kr)\). Direct multiplication gives

\[
  \operatorname{Re}\left[\frac{j_a}{j_a+i y_a}(j_r+i y_r)\right]
  =\frac{j_a^2 j_r+j_a y_a y_r}{j_a^2+y_a^2}.
\]

For all sufficiently large orders and all \(0<r\le a\), \(j_a,j_r>0\), \(y_a,y_r<0\) by the fixed bounded-argument large-order expansions (uniform down to zero after extracting the leading power). Hence every sufficiently high even term of the *subtracted* series has positive real part. Any fixed even order \(\ell\) in this tail contributes a strictly positive multiple of \(r^{-\ell-1}\) to leading order as \(r\downarrow0\). The finitely many earlier terms of undetermined sign have a fixed polynomial growth bound there. Retain just one sufficiently high even positive term and drop the remaining positive terms. Taking its order as large as desired shows \(r^m\operatorname{Re}F(r,0)\to-\infty\) for every fixed \(m\ge0\). Thus even pointwise bounded continuation fails along \(z(s)\) itself as \(s\uparrow1\), while the distances along the two free physical paths stay uniformly positive.

**What worked.** The measured pure traveling-wave field itself realizes the missing-ring obstruction. A theorem extending the planar characteristic method to three dimensions would need control of an entire characteristic ring, or another mechanism ensuring removability of all possible singularities there.

**What failed.** Positive clearance for two projected paths or even for the full physical slice cannot imply the needed complex germ in three dimensions. This rules out that direct transfer of the analytic planar neighborhood proof. It does not produce two equal-data obstacles.
