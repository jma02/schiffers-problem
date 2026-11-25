# Exact centers and radii for arrays of disks at every frequency and gap

Let \(D\) be a finite union of pairwise disjoint closed sound-soft disks with positive radii and positive mutual gaps in \(\mathbb R^2\). An arbitrary single prescribed traveling plane wave of wavenumber \(k>0\) supplies its exact full far-field column.

1. The intrinsic least convex continuation carrier of this column equals the convex hull of the centers of its disks.
2. The column determines the radius at every extreme center.
3. If every center is a vertex of the center hull, the array is identified among **all finite arrays of disjoint disks**, with unknown component count, locations, and radii. In particular any two-disk array at any positive separation is so identified. The comparison class of general smooth obstacles is larger.

The carrier here is the smallest compact convex \(C\) outside which the scattered-field germ at infinity admits a single-valued real Helmholtz continuation. It is intrinsically determined by the measured germ: all such convex carriers have connected pairwise common exterior, so their exterior solutions agree and glue on the complement of the intersection. This [carrier construction](convex-fiber-from-data.md) requires no prior knowledge of the obstacle.

## 1. A radial integral that reflects a Helmholtz zero circle

In log-radius \(t=\log(r/a)\) and angle \(\theta\) about a zero circle \(r=a\), the PDE is
\[
 u_{tt}+u_{\theta\theta}+q(t)u=0,\qquad q(t)=k^2a^2e^{2t}.
\]
For \(t>0\) define \(Ty(t)=y(t)+\int_0^t K(t,s)y(s)\,ds\), with
\[
 K_{tt}-K_{ss}=[q(s)-q(-t)]K,\quad K(t,0)=0,\quad
 K(t,t)=g(t)=\tfrac12\int_0^t(q(b)-q(-b))\,db.
\]
For all finite \(t\) this kernel exists and is smooth. Write \(\alpha=(t+s)/2,\ \beta=(t-s)/2\). Its integral equation on \(0\le\beta\le\alpha\) has free term \(g(\alpha)-g(\beta)\) and integral
\[
 \int_\beta^\alpha\!\!\int_0^\beta
   [q(\xi-\eta)-q(-\xi-\eta)] K(\xi,\eta)\,d\eta\,d\xi,
\]
where \(K\) in the integral uses the characteristic coordinates. Picard iterations converge uniformly on each compact triangle, since the nested inner variables decrease from \(\beta\) and yield a factorial in the denominator. Differentiation of the integral equation gives smoothness and the stated PDE and boundary values.

Two integrations by parts give \((\partial_t^2+q(-t))Ty=T(\partial_t^2+q(t))y\) when \(y(0)=0\). The diagonal term is \(2\,dK(t,t)/dt=q(t)-q(-t)\); the unwanted initial derivative is multiplied by \(K(t,0)=0\). The transform commutes with angular differentiation. Thus
\[
 u(-t,\theta)=-u(t,\theta)-\int_0^t K(t,s)u(s,\theta)\,ds
\]
defines the physical analytic continuation across the circle wherever the entire exterior radial segment used on the right is available in an angular neighborhood. Its value and first radial derivative match at zero, so the joined function solves Helmholtz weakly across the seam and is analytic. This proof explains why the only unknowns obstructing reflection to \(x\) are on the exterior ray between the circle and its inverse point. The leading term by itself is insufficient for Helmholtz. [Earlier circle reflection and singularity analysis](https://my.nankai.edu.cn/_upload/article/files/b7/86/e529188948769fd00179fc2a96be/5662b29d-9cee-4215-8db2-9460a16dcb16.pdf)

## 2. Iterated real continuation into all the disks

Denote center and radius by \(c_i,a_i\) and the circle inversion by \(I_i(y)=c_i+a_i^2(y-c_i)/|y-c_i|^2\). Initially let \(K_i^0=\overline B(c_i,a_i)\). Given the current compact sets, let
\[
 K_i^{m+1}
  =\operatorname{conv}\left(\{c_i\}\cup\bigcup_{j\ne i} I_i(K_j^m)\right).
\]
All these sets are compact and convex. For \(m\ge1\) they lie strictly inside their individual disks by the positive gaps. Monotonicity shows \(K_i^{m+1}\subset K_i^m\). The continued field is single-valued off their union at every stage. Indeed, if \(x\in B(c_i,a_i)\setminus K_i^{m+1}\), the exterior radial segment required in Experiment 1 cannot meet any \(y\in K_j^m\): such a meeting would imply \(x\in[c_i,I_i(y)]\). The integral therefore defines one analytic continuation at \(x\), locally in angle, and agrees with the existing field in a collar of the circle. For \(m\ge1\) the whole overlap \(B(c_i,a_i)\setminus K_i^m\) is connected, since \(K_i^m\) is compact convex and strictly inside the disk. The two solutions coincide on this overlap by continuation from the collar. At the first stage the original exterior already has that circle as a Dirichlet wall. Different disks are treated in disjoint interiors. These local gluings produce a single-valued solution on the enlarged domain. Taking the increasing union continues it outside \(\bigcup_i K_i^\infty\), \(K_i^\infty=\bigcap_mK_i^m\).

Let \(H=\operatorname{conv}\{c_i\}\). For \(y\in K_j^m,\ j\ne i\), its inverse is \(c_i+\tau(y-c_i)\) with \(0<\tau\le \rho<1\), using the fixed maximum \(\rho=\max_{i\ne j} a_i^2/(|c_i-c_j|-a_j)^2\). Comparison with \(c_i+\tau(h-c_i)\in H\) for a closest point \(h\in H\) shows
\[
 \max_i\sup_{K_i^{m+1}}\operatorname{dist}(\cdot,H)
 \le \rho\,\max_j\sup_{K_j^m}\operatorname{dist}(\cdot,H).
\]
Convexification preserves the bound since distance to \(H\) is convex. Hence \(K_i^\infty\subset H\) and \(C\subset H\). A single disk gives \(K_1^1=\{c_1\}\) directly.

For two disks the residual sets lie in explicit disjoint segments from the respective centers toward one another. Writing \(L=|c_1-c_2|\), their inner endpoints have center distances
\[
 b_i=\frac{a_i^2}{L-b_j},\qquad 0<b_i<a_i.
\]
Indeed \(r_i^m=\max_{y\in K_i^m}|y-c_i|\) is attained at the point of \(K_i^m\) nearest the opposite center on the center line, by induction from the original closed balls and the inversion formula. Thus \(r_i^{m+1}=a_i^2/(L-r_j^m)\); its monotone limit is \(b_i\). The convexity, presence of the center and axial endpoint, and the transverse contraction give the stated entire limiting segments. These are continuation enclosures, and the field may extend through some of their points.

## 3. Each extreme center is forced by the measured continuation

If \(c\) is a vertex of \(H\) absent from the compact \(C\subset H\), translate \(c\) to zero and choose a unit vector \(n\) exposing it in \(H\). Then \(n\cdot y<0\) on \(H\setminus\{0\}\) and \(n\cdot y\le-\delta<0\) on \(C\). Choose a smooth bounded contour \(\Gamma\) enclosing \(C\) within that strict negative halfplane, with a uniform smaller margin. The continued outgoing field has the ordinary Green representation outside \(\Gamma\). The circle of radius \(a\) around \(c\) has an open outward-facing arc in \(\mathbb R^2\setminus H\). The field continued from infinity off \(C\) agrees there with the physical continuation of Experiment 2, hence the total field vanishes on this arc.

Choose an orthonormal pair \(n,e\). Complexify the outward arc by
\[
 X=a[\cos(t+is)n+\sin(t+is)e],\quad
 m_t=\cos t\,n+\sin t\,e,\quad \ell_t=-\sin t\,n+\cos t\,e .
\]
For all sufficiently small real \(|t|\), \(m_t\cdot y<-\delta/2\) uniformly on \(\Gamma\), after decreasing the margin. The complex squared distance (with bilinear dot product) along the integration contour has
\[
 (X-y)^2=a^2+|y|^2-2a\cosh(s)m_t\cdot y-2ia\sinh(s)\ell_t\cdot y .
\]
Its real part is bounded below by \(a^2+a\delta\cosh s\) for both signs of \(s\). The principal square root is the continuation of the real distance, has argument of magnitude less than \(\pi/4\), and has size \(O(e^{|s|/2})\). The outgoing Hankel kernel and its first source derivatives on this fixed contour consequently have a bound \(C\exp(C e^{|s|/2})\), by the ordinary large-argument sectorial asymptotics; factors from differentiating \(X-y\) are polynomial in \(e^{|s|}\). The Green integral is holomorphic on this vertical strip, with the same bound after increasing \(C\). The incident wave has modulus \(\exp[-ka\sinh(s)\ell_t\cdot d]\). Choose small real \(t\) with \(\ell_t\cdot d\ne0\), and choose the sign of \(s\) to make this grow as \(\exp(c'e^{|s|})\). The continued zero identity on the arc contradicts the Green bound. Hence \(c\in C\) for every vertex, which proves \(C=H\).

**What worked.** Ordinary circle inversion steps shrink the unknown neighborhood toward the center hull, despite the nonlocal reflection formula. The outgoing Green kernel across a strictly separating line has much smaller order than the traveling wave on the complex zero circle. Together they identify the literal center hull. **What would be wrong.** Reflecting just the scattered field with a pointwise Kelvin sign misses the volume integral, and claiming that every point of every residual segment is singular goes beyond this argument.

## 4. At most one zero radius on an exposed sector

Here is a sector lemma independent of obstacle geometry. Suppose a Helmholtz field is defined in an entire open sector \(0<r<\infty,\ \theta_-<\theta<\theta_+\), and at its real infinity is a traveling plane wave plus an \(o(1)\) field. There cannot be two distinct radii at which it vanishes on every angle in any common smaller open sector. Shrink the angles once so the two closed angular end traces at radii between the proposed radii are smooth and bounded.

Let \(t=\log r\), \(t_1<t_2\) the two log-radii. The real Dirichlet operator \(L=-\partial_t^2-k^2e^{2t}\) on \([t_1,t_2]\) has orthonormal eigenfunctions \(\phi_j\) and real eigenvalues \(\lambda_j\asymp j^2\) at high \(j\). The functions \(b_j(\theta)=\int_{t_1}^{t_2}U(t,\theta)\phi_j(t)\,dt\) satisfy \(b_j''=\lambda_j b_j\) by integration by parts, since both factors vanish at both radii. The bounds at the angular ends and the elementary two-end formula for this ODE give \(|b_j(\theta)|\le C e^{-\eta\sqrt{\lambda_j}}\) on each compactly smaller angle interval for all sufficiently large \(j\), and all angular derivatives cost only powers of \(\sqrt{\lambda_j}\).

Continue \(\phi_j\) to \(t\ge t_1\) by \(\phi_j''+V_j\phi_j=0\), \(V_j=\lambda_j+k^2e^{2t}\). For \(\lambda_j>0\),
\[
 \frac{d}{dt}\frac{|\phi_j'|^2+V_j|\phi_j|^2}{V_j}
   =-\frac{V_j'}{V_j^2}|\phi_j'|^2\le0 .
\]
At any fixed point in the initial interval, both \(\phi_j,\phi_j'\) grow at most polynomially in \(j\), by elementary finite-interval Sobolev estimates and their eigenvalue equation. Thus \(|\phi_j(t)|\le C(1+j)^M\) uniformly for all larger \(t\). Fixed-order Bessel asymptotics in \(r=e^t\) show \(\phi_j(t)\to0\) as \(t\to\infty\) for each fixed \(j\); the order can be real or imaginary. This also treats the finitely many nonpositive eigenvalues. On bounded \(t\)-intervals derivatives through order two retain polynomial \(j\)-bounds by the same energy and differential equation.

The continued series \(\sum b_j(\theta)\phi_j(t)\) therefore converges with two local derivatives throughout the smaller outer sector and agrees with \(U\) on the initial rectangle by completeness. By unique continuation it equals \(U\) along every larger radius in that sector. Dominated convergence now gives \(U(r,\theta)\to0\) on an interior ray, contradicting unit incident modulus.

At an extreme center take the sector in the direction of an exposing vector. This infinite sector misses \(H\) at all positive radii, and the continued field equals the physical field at its zero circular arc for every compatible disk array. Thus the actual radius is its uniquely possible zero radius. It is determined by the datum and the vertex alone.

**What worked.** The spectral decomposition takes place only in an angular window on which both circular traces are exposed. The real radial continuations of the interval eigenfunctions decay at infinity while their uniform polynomial bounds offset the exponential decrease of angular coefficients. **Limit.** Two concentric zero arcs separated by a hidden branch cut throughout the proposed sector would not meet the continuation hypothesis.

## 5. Unrestricted component count for the comparison among disk arrays

If all true centers are vertices, any disk-array rival has the same center hull, hence has a disk at every one of those vertices. Their radii were uniquely determined in Experiment 4. Thus the rival contains all true disks. Any extra rival disk is disjoint from the true closure. Its entire boundary lies in true fluid and the true total field vanishes there, by agreement in the exterior of the rival and continuity. An interior-regular Helmholtz field vanishing on a complete circle either vanishes inside or is a finite sum of regular Fourier–Bessel modes there. Indeed only angular orders \(m\) with \(J_{|m|}(ka)=0\) can occur, and there are finitely many by fixed-argument large-order asymptotics. This finite sum extends over the whole plane and decays on real rays at infinity. Agreement in the open disk would continue throughout the connected true exterior, contradicting the unit traveling wave. Hence no extra rival disk exists.

**What worked.** An unknown rival need not have every center extreme. Once all true disks have been found at the vertices, any additional rival disk would be a regular zero disk in the true exterior. This is impossible even at a Dirichlet eigenfrequency. **Remaining gap.** If a true center lies strictly inside the center hull, the hull and sector tests above do not locate its disk. A general smooth rival need not possess any zero circular arc. The theorem does not exclude such a competitor.

## 6. Strict center-hull inclusion for completely unrestricted rivals

For every bounded admissible sound-soft rival \(K\) producing this disk-array datum,
\[
                    H\subset\operatorname{int}(\operatorname{conv}\bar K).
\]
Thus every **convex** \(C^2\) rival has an entirely real-analytic wall. In particular every convex \(C^2\) solid with just one nonanalytic boundary point is excluded as a rival for any two separated true disks, regardless of frequency, radii or gap.

The ordinary inclusion \(H\subseteq\operatorname{conv}\bar K\) is immediate from the measured least convex carrier. If a vertex \(c\) of \(H\) lies on the boundary of the convex hull of a rival, take a supporting line there. Translate \(c\) to zero and use the outward normal and perpendicular tangent as real axes. In the complex notation \(y=y_1+iy_2\), all real sources on the rival wall have \(\Re y\le0\). At the true zero circle of radius \(a\), take
\[
 z=a e^{-s+it},\qquad w=a e^{s-it}
\]
as the complexifications of \(x_1+ix_2\) and \(x_1-ix_2\) on its real outward arc. The point \(s=0\), \(|t|\) small, is in the open outward halfplane, outside \(H\) and the rival. Its trace vanishes by agreement with the physical true wall from the global continuation outside \(H\). On the entire complexified path both \(z-y\) and \(w-\bar y\) have positive real part, and their product has absolute value at least \(a^2\cos^2 t\), even when \(y=0\). Choosing the product of the two principal square roots gives the Green distance branch continuously from real distance at \(s=0\), with magnitude at most \(Ce^{|s|/2}\) and argument of magnitude less than \(\pi/2\). The ordinary layer representation on the actual rival wall (smooth density for smooth Dirichlet scattering, or by the usual trace pairing) consequently grows at most polynomially in \(e^{|s|}\) times \(\exp(Ce^{|s|/2})\). The same estimate holds for first source derivatives, since the product is bounded away from zero. Taking small \(t\) with \((-\sin t,\cos t)\cdot d\ne0\) and choosing the sign of \(s\) makes the incident modulus \(\exp(c'e^{|s|})\), contradicting the zero trace. Every vertex is therefore strictly interior, and convexity proves the displayed inclusion.

When \(K\) is convex, its entire boundary is now a positive distance from \(H\). The globally continued real and imaginary fields are analytic across it and vanish there. A \(C^2\) planar wall is analytic even at a common critical point: choose a nontrivial real phase, its first nonzero homogeneous harmonic polynomial, and coordinates with the wall tangent horizontal. The tangent must be a simple nodal direction of that polynomial. The analytic equation for the slope ratio \(y/x\) after dividing by the vanishing order in \(x\) has nonzero derivative in this ratio, giving a unique analytic arc by the implicit-function theorem. [Planar nodal-arc derivation](complex-support.md)

**What worked.** Keeping the two complex characteristic factors separately in the right halfplane allows a source to touch the supporting line, including at the tested disk center. This proves strict inclusion even when the incident direction is exactly the supporting normal. **Limit.** A real-analytic convex rival with the center hull strictly inside still passes this necessary condition.
