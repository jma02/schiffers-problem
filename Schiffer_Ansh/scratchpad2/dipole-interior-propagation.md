# An explicit continuation rate inside one perforated dipole cell

Let \(B\) be the unit disk, \(t=j_{1,2}\), \(\mu=t^2\), \(a=j_{1,1}/t\). The radius-\(a\) circle and a diameter divide the open disk into four canonical dipole cells. Write \(C\) for one of them. Let \(\phi\) be the real \(L^2(B)\)-unit dipole generating those cells, and take any open chamber \(\Omega\subset B\). The following estimates concern zero extensions from \(\Omega\), using the energy-dual \(H^{-1}(\Omega)\) norm. Suppose
\[
 \|v\|_\infty\le4,\quad \|\nabla v\|_2\le8,\quad
 \|(-\Delta_\Omega-\mu)v\|_{H^{-1}(\Omega)}\le147\sqrt\delta,\quad
 \|\Phi-\phi\|_{H^1(B)}\le4\sqrt\delta
\]
for \(v,\Phi\in H^1_0(\Omega)\), \(0<\delta\le1\). The [chamber quasimode construction](dipole-quasimode-transmission.md) gives these hypotheses in its endpoint regime and provides a ball of actual zeros with radius \(0.001\) in one cell.

More generally let \(B_\rho(p)\subset C\) be a seed on which \(\|v\|_{L^2(B_\rho(p))}\le s\). Given \(0<d\le0.001\), define
\[
 D=\min(d,\rho,\operatorname{dist}(p,\partial C)),\quad
 r=D/16,\quad H=10^{-6}(D/2)^3,\quad N=\lceil5/r\rceil .
\]
Choose \(0<\epsilon\le r\) and set
\[
 e=300000\,r^2\sqrt\delta\,H^{-2}\epsilon^{-3},\qquad b=2s/r+e .
\]
If \(b\le1\), then
\[
 \|v\|_{L^2(C)}
 \le 20\sqrt d+8\epsilon
       +\sqrt\pi\,\bigl(169\,b^{\,2^{-N}}+2e\bigr).                 \tag{1}
\]
The \(20\sqrt d\) term can be dropped for the portion of \(C\) at distance at least \(d\) from its boundary.

An inverse form avoids any optimization. For a desired \(0<\tau\le1\), take \(d=\min(0.001,(\tau/100)^2)\), compute \(D,r,H,N\), and use
\[
 \epsilon=\min(r,\tau/64),\quad T=(\tau/3000)^{2^N},\quad
 s\le rT/4,\qquad
 \delta\le \min\left(1,\left[\frac{T H^2\epsilon^3}{600000r^2}\right]^2\right).
\]
These choices give \(\|v\|_{L^2(C)}<\tau\). They apply with \(s=0\) and also permit a new cell to start from a small \(L^2\) seed obtained separately.

## 1. Remove the unknown material from the differential estimate

Orient coordinates so \(\phi=cJ_1(tR)\cos\theta\), where \(R\) is polar radius. On \(C\) at depth \(h\le0.001\) one has
\[
                         |\phi|\ge10^{-6}h^3 .
\]
Indeed \(R|\cos\theta|,|R-a|,1-R\ge h\). For an outer half-annulus, if perpendicular projection onto the diameter lies inside the radius-\(a\) disk, its perpendicular distance is at least \(\sqrt{(a+h)^2-a^2}\ge h\); otherwise the usual distance-to-diameter formula applies. For an inner half-disk the same inequalities follow directly, using \(1-a>0.4\). The normalized Bessel factor has \(c\ge1/\sqrt\pi>1/2\), since \(|J_1|\le1\).

In the product for \(J_1(z)\), retain \(z/2\) and the first two zero factors. At \(z=tR\) the latter have absolute values at least \(h,h\), since \(|1-R^2/a^2|\ge |R-a|\) and \(1-R^2\ge1-R\). The remaining product is at least \(\exp(-t^2/4)>10^{-6}\). To see this, \(\sum_{n\ge1}j_{1,n}^{-2}=1/8\) follows by comparing the cubic terms of the Bessel product and series. Also \(j_{1,3}>j_{1,2}+\pi>10\), by the Dirichlet interval inequality between successive zeros of \(\sqrt z J_1(z)\), whose ODE has potential \(1-3/(4z^2)<1\). Therefore every omitted \(u=t^2R^2/j_{1,n}^2\) is less than \(1/2\), and \(\log(1-u)\ge-2u\). Combining the factors, including \(ct/2>1\), proves the floor. The uniform Lipschitz bound \(\|\nabla\phi\|_\infty<10\) follows from the normalized dipole formula in the [interface estimate](dipole-quasimode-transmission.md). [Bessel product](https://dlmf.nist.gov/10.21.E15)

Use the planar mollifier \(\eta(y)=3(1-|y|^2)_+^2/\pi\), \(\eta_\epsilon(y)=\epsilon^{-2}\eta(y/\epsilon)\) and \(v_\epsilon=v*\eta_\epsilon\). It has mass one, supremum below one before scaling, and gradient below four before scaling. It is \(C^1\) with bounded weak second derivatives. Convolution of the zero extension gives \(|v_\epsilon|\le4\) and \(\|v_\epsilon-v\|_2\le8\epsilon\).

Consider a center \(x\) for which \(B_\epsilon(x)\) lies in \(C\) at depth at least \(D/2\). Write \(\xi(y)=\eta_\epsilon(x-y)\), and let \(g=\xi/\phi\) extended by zero outside its support. Its supremum is at most \(\epsilon^{-2}/H\), and its gradient is bounded by \(4\epsilon^{-3}/H+10\epsilon^{-2}/H^2\). Thus \(\Phi g\) is an admissible chamber test and
\[
 \|\xi-\Phi g\|_{H^1(B)}
   \le80\sqrt\delta H^{-2}\epsilon^{-3},\qquad
 \|\nabla \xi\|_2\le8\epsilon^{-2}.
\]
On all disk tests, without imposing the chamber condition, the zero extension has energy residual norm at most \(400\), using \(8+\mu\,4\sqrt\pi<400\). Test first on \(\Phi g\) with the chamber bound, and estimate the difference from \(\xi\) with this crude global bound. Since \(\delta,H,\epsilon\le1\), this yields
\[
          |(-\Delta-\mu)v_\epsilon(x)|
                 \le 50000\sqrt\delta H^{-2}\epsilon^{-3}=:E .
\]
Indeed \(147(8+80)+400\cdot80<50000\). No derivatives of \(v\) beyond the Dirichlet energy, and no boundary norm of the unknown material, enter the estimate.

## 2. Propagate one ball with the harmonic lift

On each three-dimensional ball \(B^3_{4r}(x,0)\) whose planar center lies in the depth-\(D\) cell, set \(V(y,z)=v_\epsilon(y)\cosh(tz)\). The planar mollifier is supported at depth at least \(D-4r-\epsilon>D/2\). Hence \(|V|\le8\), \(|\Delta V|\le2E\). Let \(F\) be the harmonic function with boundary values \(V\) on this ball. The quadratic barrier \(((4r)^2-|Y-(x,0)|^2)/6\) gives \(\|V-F\|_\infty\le6r^2 E=e\).

Let \(A(x)\) be the root mean square of \(V\) on \(B^3_r(x,0)\). For harmonic \(F\), its root mean squares \(M(u)\) on concentric balls satisfy \(M(2r)\le\sqrt{M(r)M(4r)}\): expand into orthogonal homogeneous harmonic polynomials, so the squared means are a positive sum of powers \(u^{2j}\) and use Cauchy–Schwarz. When \(|x-y|\le r\), the next ball of radius \(r\) lies in the preceding concentric ball of radius \(2r\). The volume ratio is eight, giving
\[
 A(y)\le\sqrt8\{e+\sqrt{(A(x)+e)(8+e)}\},\qquad
 A(y)+e\le13\sqrt{A(x)+e}.
\]
The second inequality uses \(e\le1\) and \(e\le\sqrt{A(x)+e}\). At any such center the harmonic mean-value property also gives \(|v_\epsilon(x)|\le A(x)+2e\).

Jensen's inequality for the mollifier gives \(\|v_\epsilon\|_{L^2(B_r(p))}\le s\), because \(r+\epsilon<\rho\). Integrating the lift in \(z\) gives \(A(p)\le\sqrt{6/\pi}\,s/r<2s/r\). Every target of cell depth at least \(d\) can be joined to \(p\) along a path at depth at least \(D\) of length less than 5. Rotate each endpoint at constant radius toward the midray of its cell; the distance to the diameter can only increase. Then join the two radii on that ray. The two arc lengths sum to at most \(\pi\), the radial part to at most one, and all distances to the bounding circles remain at least \(D\). Splitting at steps of length at most \(r\) takes at most \(N\) steps. Iterating the displayed recurrence gives \(A(x)+e\le169 b^{2^{-N}}\) for \(b\le1\), including paths with fewer steps. Integrating the center estimates and adding the mollification error proves the trimmed estimate.

## 3. Return to the edge of that cell

In the disk, the width-\(d\) strip along the diameter has area at most \(4d\), while the width-\(d\) strips on both sides of the internal circle and inside the external circle have areas at most \(4\pi a d\) and \(2\pi d\), respectively. Their union has area below \(24d\). Intersecting this set with one cell can only decrease it. The \(L^\infty\) bound on \(v\) gives \(4\sqrt{24d}<20\sqrt d\) for its \(L^2\) norm there. This completes (1).

**What worked.** The protected dipole turns a mollifier divided by a local lower bound for \(\phi\) into an admissible test. Local three-ball propagation then uses the same constants irrespective of the number, shape, or capacity of the rival components. Every inverse tolerance is given explicitly.

**What remains.** The lower bound for \(\phi\) tends to zero on each interface. A small strip norm on one side cannot start the argument on the other side without a separate quantitative transmission or observability estimate.
