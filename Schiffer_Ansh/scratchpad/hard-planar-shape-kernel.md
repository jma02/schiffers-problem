# The planar one-wave Neumann shape kernel and local identification

Let \(D\) be a smooth planar obstacle with connected exterior and finitely many boundary circles. At a fixed prescribed traveling wave write \(U(s)=u|_{\partial D}\) in oriented arclength. Regard complex numbers as two-dimensional real vectors, with \([a,b]=\operatorname{Im}(\bar a b)\). Put

\[
 W=[U,U'],\qquad E=[U',U'']-k^2[U,U'].
\]

The real linearized kernel has **exactly one dimension per boundary component on which \(W\) is nowhere zero and \(E\equiv0\)**. Every other component contributes zero. If this kernel vanishes, the full one-wave far-field map is locally injective among sufficiently small \(C^{3,\alpha}\) normal graphs over the smooth reference, for \(0<\alpha<1\). This includes references with boundary vortices or with nonzero phase winding. For a reference with several boundary components the competing graphs need not obey any prescribed ordering.

## 1. Invariant measures on an arclength circle

The [shape formula and thin-gap test](hard.md) give the same distributional equation for a smooth invisible normal displacement \(h\,ds\) or a normalized limit of positive gap areas:

\[
 (U'\lambda)'+k^2 U\lambda=0. \tag{1}
\]

Classify all finite real measures solving (1). Multiplication by \(\bar U\) and taking the imaginary part gives \((W\lambda)'=0\). On each circle, \(W\lambda=c\,ds\).

* If \(W\) is nowhere zero, \(\lambda=c\,ds/W\). To check (1), decompose \(U''=aU+bU'\) in the real basis \((U,U')\). Then \(W'=bW\) and \(E=-(a+k^2)W\). This proves necessity and sufficiency of \(E\equiv0\) for a nonzero solution.
* If \(W\) vanishes, \(c=0\). Indeed on a component interval of \(\{W\ne0\}\) ending at a zero, the Lipschitz bound on \(W\) makes \(1/|W|\) nonintegrable. Such an interval exists because \(W\) cannot vanish on any open arc. A phase there would be constant on a smaller arc of nonzero trace; one nontrivial real projection would have both zero Cauchy traces, contradicting continuation to the incident traveling wave. Thus \(\lambda\) is supported on the closed nowhere dense set \(\{W=0\}\). By (1), \(U'\lambda\) has distributional derivative a finite measure; it is a BV density in one dimension (integrate the derivative locally). This density vanishes on a dense open set and therefore at all its continuity points, hence almost everywhere. Now \(U'\lambda=0\) and \(U\lambda=0\). Conversely every finite measure supported on \(Z=\{U=U'=0\}\) solves (1).

A continuous displacement cannot be supported on \(Z\), proving the announced real kernel dimension by exterior uniqueness and the shape derivative formula. For a smooth physical wall the points of \(Z\) are isolated: any nonzero real projection vanishing there has a finite boundary vanishing order with a nonzero leading arclength coefficient by the planar Neumann reflection expansion in [the contact proof](hard.md). The compact circle has only finitely many such common zeros.

On an exceptional component both \(U\) and \(U'\) never vanish. Their arguments have the same nonzero integer winding: \((\arg U)'=W/|U|^2\) and \((\arg U')'=k^2W/|U'|^2\) have constant strict sign, while \(\arg U'-\arg U\) has a continuous choice in one open semicircle. In particular the trace image is everywhere strictly locally convex and every real linear projection has exactly \(2|\operatorname{wind}(U)|\) simple zeros and as many simple extrema per traversal.

## 2. A wall arc with nonzero defect identifies its component locally

The physical Jacobian \(J=\det(\nabla\Re u,\nabla\Im u)\) vanishes on a Neumann wall. Its derivative in the exterior normal equals \(E\) up to a fixed orientation sign: in the orthonormal tangent/normal frame \(u_n=0\) and \(u_{nn}=-U''-k^2U\), and differentiating the vanishing determinant leaves only \([U',u_{nn}]\). Thus an arc on which \(E\) stays away from zero admits a uniform short transverse exterior strip on which \(J\ne0\). This also holds for **every nearby candidate** in the same fixed transverse coordinates on a slightly smaller arc: the physical solutions pulled back by the normal-graph maps converge in \(C^2\) up to the wall for \(C^{3,\alpha}\)-small graph changes. For instance truncate on a fixed circle with the exact outgoing boundary operator; the usual pullback energy convergence, homogeneous conormal estimates in flattened inner charts, and interior/boundary Schauder compactness on a thinner collar give \(C^2\) convergence. The transverse derivative of \(J\) is consequently bounded away from zero with common sign and strip width there.

For two nearby equal-data graphs, the exterior above their maximum is the common unbounded exterior. If the graphs differ at a point of this smaller arc, the upper graph lies in the lower graph's zero-free Jacobian strip. Agreement of physical fields immediately above it gives zero Jacobian on the upper true Neumann wall, a contradiction. The graphs therefore coincide on the open arc. The planar same-side contact lemma propagates that coincidence around its whole component. This proof works irrespective of wall zeros elsewhere.

## 3. From trivial real kernel to nonlinear local injectivity

If a smooth trace has any zero at \(s_0\), the defect \(E\) is nonzero somewhere on that component. To verify this, choose a real basis of the two projected traces near \(s_0\) with distinct finite orders \(m<n\). Each projection has finite order by the physical Neumann boundary expansion; if two initial orders coincide take a real combination canceling the leading coefficient. In local arclength write the leading terms as \(a(s-s_0)^m,b(s-s_0)^n\), \(ab\ne0\); the reference is smooth, permitting the differentiated Taylor expansions. Then the orders of the two determinants are given by

\[
 [U,U']\sim ab(n-m)(s-s_0)^{m+n-1},\qquad
 [U',U'']\sim abmn(n-m)(s-s_0)^{m+n-3},
\]

up to the same nonzero basis factor. They cannot cancel in \(E\). Thus all components with \(E\not\equiv0\) are identified for nearby pairs by section 2, and any remaining component has no trace zero anywhere.

Suppose distinct equal-data graph pairs approach the reference. Remove the already identified components. Of finitely many remaining components, pass to one where a positive gap is nonempty infinitely often (exchanging labels if needed). Subtract Green's identities on the two full normal collars from the lower graph and from the graph maximum to a fixed outer face, exactly as in [the collar argument](hard.md). Use smooth tests equal to arbitrary \(f(s)\) in a neighborhood of the reference wall, with zero normal derivative there. The integral of \(\nabla u_j\cdot\nabla f-k^2u_j f\) over that positive gap is zero. Divide by its area and push its normalized area measure to the chosen circle. Uniform \(C^1\) convergence in the collars gives a limiting probability measure satisfying (1). A component with \(E\equiv0\), trivial real kernel and no trace zero has a zero of \(W\), and section 1 allows no nonzero measure there. This is the required contradiction.

**What worked.** The classification distinguishes locally integrable densities from concentration on simultaneous critical zeros. Independent finite vanishing orders at such a point force a detectable physical Jacobian arc, so they do not obstruct the nonlinear result. **Where it stops.** An exceptional trace is compatible with a local physical-space Helmholtz solution. For example choose a circle of circumference \(2\pi n/k\), prescribe \(U=e^{iks}\) and \(u_n=0\); analytic Cauchy existence gives a collar solution and constant displacements solve (1). These Cauchy data do not provide the actual one-plane-wave radiation behavior. Whether any actual traveling plane wave produces an exceptional full component is unresolved by these identities.
