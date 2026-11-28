# Which functions of a single Helmholtz field give local boundary energy bounds?

The angular guard test uses a real trial $f(U)$ made from the complex total of a single traveling wave. One might try to improve its three-dimensional boundary test using nonlinear functions of field amplitude. There is an exact restriction on proofs by **local flux inequalities valid on arbitrary Helmholtz patches**. This statement concerns the proof method. An inequality using exterior radiation, a known continuation, or geometric information about a particular obstacle has different hypotheses.

Take $k>0$, a continuous $f:\mathbb C\to\mathbb R$ with $f(0)=0$, and require that each $f(U)$ be in $H^1$ on smooth test patches. Suppose a translation-invariant vector current built locally from $U$ and its derivatives gives
$$
       \int_D (|\nabla f(U)|^2-k^2 f(U)^2)
                         \le \int_{\partial D}J\cdot\nu                 \tag{1}
$$
for all smooth complex solutions of $(\Delta+k^2)U=0$. The current has zero normal flux on soft walls. It suffices that this holds with finite normal traces on the faces of rectangular boxes. An ordinary divergence identity on smooth patches supplies the box version by the divergence theorem or facewise approximation.

**Theorem.** Such a bound exists exactly for
$$
       f(re^{i\theta})=r g(\theta),\qquad g\in H^1(S^1;\mathbb R),
       \qquad \int_0^{2\pi} (|g'|^2-g^2)\,d\theta\le0 .              \tag{2}
$$
There is a current using just $U$ and its normal derivative on the measured wall. An exact flux identity exists exactly when the circle integral equals zero. In particular a linear trial space in which every real linear combination admits its own bound (1) has dimension at most three. This includes currents involving higher finite jets in the necessity direction.

**Necessity.** Use $U(x)=z\sin(kx_1)$ in a half-wavelength box, for any complex $z$. The end walls have zero field and opposite lateral faces have equal current, so the net flux is zero. The resulting one-dimensional function $v(s)=f(z\sin(ks))$ has zero end traces and shifted energy at most zero. The first Dirichlet eigenvalue of $(0,\pi/k)$ is $k^2$ and its eigenspace is spanned by $\sin(ks)$. Equality is forced. Evaluation at the midpoint and continuity give $f(\lambda z)=\lambda f(z)$ for $0\le\lambda\le1$, hence positive homogeneity on every ray. Next take the traveling wave $U=e^{ikx_1}$ in a full-period box. All opposing currents cancel and the left side of (1) is a positive factor times the circle integral in (2). The restriction to this field also gives $g\in H^1(S^1)$. If (1) is an equality, the circle integral vanishes. Continuity of $f$ fixes pointwise representatives on these test fields.

**Sufficiency.** Write $\sigma=(2\pi)^{-1}\int(g^2-|g'|^2)\ge0$ and take a periodic primitive $b'=g'^2-g^2+\sigma$. For the radial and angular unit vectors $e_r,e_\theta$ in the target plane put
$$
 X(re^{i\theta})=r\,[g(\theta)^2e_r+b(\theta)e_\theta],\qquad
 X(0)=0,\qquad J_j=X(U)\cdot\partial_j U .
$$
For smooth $g$, $X(U)\cdot U=f(U)^2$. In the radial-angular frame the difference $\operatorname{sym}DX-\nabla f\otimes\nabla f$ has sole nonzero entry $\sigma$ in the angular diagonal. The Helmholtz equation therefore gives the stronger exact identity
$$
   \int_{\partial D}X(U)\cdot\partial_\nu U
   =\int_D (|\nabla f(U)|^2-k^2 f(U)^2)
       +\sigma\int_{D\cap\{U\ne0\}} |U|^2|\nabla\arg U|^2.           \tag{3}
$$
The field maps are Lipschitz for smooth profiles. The Sobolev chain rule applies away from $U=0$ and $\nabla U=0$ almost everywhere on that zero set. Equivalently use $X(U)$ in the two real weak equations. It has zero trace on every soft wall. This proves the upper bound and the sufficiency of zero mean for equality.

For $g\in H^1(S^1)$ choose smooth periodic $g_j\to g$ in $H^1$, hence uniformly. Fix each primitive to have mean zero. Their derivatives converge in $L^1$, so the primitives converge uniformly, and $\sigma_j\to\sigma$. For any smooth profile $\gamma$, formula (3) without a sign restriction gives $\|\nabla f_\gamma(U)\|_2^2\le C_{D,U,k}\|\gamma\|_{H^1}^2$ on a fixed smooth patch. Indeed its boundary coefficients and $|\sigma_\gamma|$ are bounded by a constant times $\|\gamma\|_{H^1}^2$, and the phase-energy density is at most $|\nabla U|^2$. Apply this to differences $g_j-g_l$ to get strong $H^1$ convergence of the compositions and pass to (3). The argument also applies on a guard with a variational soft inclusion and known smooth outer Cauchy data, by first applying its weak formulation for smooth $\gamma$. [Angular weak identities](angular-boundary-tests-for-the-buried-list.md)

Finally projection onto $1,\cos,\sin$ is injective on any space on which the circle form is nonpositive: on the nonzero higher harmonics it is strictly positive. The dimension bound is sharp even if an exact identity is required for every combination, by taking the three profiles $\cos,\sin,1+\sqrt{2/3}\cos(2\theta)$. Thus a fourth amplitude-dependent function with a universal local upper flux for every combination cannot improve the boundary-only count. Splitting a real phase into *spatially distinct* nodal domains uses more information than its value at a point and already permits tests of higher rank. [Spatial nodal-domain tests](../Schiffer_Ansh/scratchpad/soft-nodal-port-index.md) · [Eliminating an unknown phase energy](limits-of-all-angular-guard-tests.md)
