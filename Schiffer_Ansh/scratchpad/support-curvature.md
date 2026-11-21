# What one measured wave determines about exposed curvature and the convex hull

Let \(K,D\) be any two equal-data \(C^2\) obstacles as in Problem 1. Use the outward sign convention in which a sphere has positive principal curvatures and write \(s_K(n)=\sup_{\overline K}x\cdot n\), \(n\) a unit vector. The conclusions below hold for sound-soft walls in every dimension and sound-hard walls in dimensions two and three. The only input specific to the boundary condition is that each relatively open exposed boundary patch in the other obstacle's exterior contains a smaller real-analytic hypersurface patch. For Dirichlet walls this follows by taking a least vanishing order of a real part of the field. For Neumann walls in dimensions two and three, the extra argument uses the two real gradients. [Exposed-patch proof](exposed-patches.md)

## Experiment 1. Impose strict curvature at an exposed analytic patch

**Theorem.** If \(s_K(n)>s_D(n)\), then every neighborhood of \(n\) contains an outward normal of a strictly positively curved analytic boundary patch of \(K\) exposed to the unbounded common exterior. All the normals on a sufficiently small such patch can be chosen in the prescribed neighborhood. Convexity is optional.

Place both obstacles in a centered ball of radius \(R\). Write \(g=s_K(n)-s_D(n)>0\). Take \(p\in\overline K\) maximizing \(|x+An|\) over that compact set, with \(A>R\). Comparing the squared distance with that of a maximizer of \(x\cdot n\) gives \(p\cdot n\ge s_K(n)-R^2/(2A)\). For \(A>R^2/(2g)\) the point is strictly ahead of all of \(D\). It is a boundary point, since a distance from a fixed point cannot have an interior maximum. Put \(L=|p+An|\), \(m=(p+An)/L\). The closed ball of radius \(L\) about \(-An\) contains \(K\), touches it at \(p\), and has normal \(m\) there. The open ray \(p+t m,\ t>0\), lies outside this ball. It stays ahead of \(D\) because \(m\cdot n>0\). Thus it reaches the common unbounded exterior. In a sufficiently small graph box about \(p\) the exterior side of the \(K\) wall is connected, disjoint from \(\overline D\), and in that same common exterior.

All the true principal curvatures at \(p\) are at least \(1/L\). In coordinates where \(p=0\) and \(m\) is the last coordinate vector, the upper graph of \(K\) lies below the upper graph of its enclosing sphere, with identical value and gradient at zero. Negating their Hessians gives this curvature comparison. By continuity there is an exposed patch where every principal curvature exceeds \(1/L-\eta\), for every fixed \(\eta>0\). The exposed-patch result then produces an analytic subpatch there. Taking \(A\) large puts \(m\) arbitrarily close to \(n\); shrinking the patch keeps its normals there too.

**Consequences.** If \(K\) has no real-analytic hypersurface patch with positive definite outward second fundamental form, then \(\operatorname{conv}\overline K\subseteq\operatorname{conv}\overline D\). In particular, at all frequencies a single plane wave identifies a convex obstacle among convex obstacles all satisfying this curvature-and-analyticity condition. The class permits analytic open flat faces and, in higher dimensions, analytic open cylinders. An arbitrary equal-data rival must contain the entire true convex body in its own convex hull.

For a convex true \(K\) satisfying the condition, the same uniqueness conclusion holds against arbitrary admissible rivals **of the same convex-hull volume** for soft walls in every dimension and hard walls in two dimensions. The inclusion and equal volume give equal convex hulls because both hulls have interior. The rival lies in the true convex body and meets its boundary: a support maximum for the rival is also on a supporting plane of \(K\). At this nested contact the exterior sides and normals agree. Contact propagates around the whole boundary of the convex body, and the rival's connected exterior excludes a missing interior region. [Soft contact in all dimensions](cusp.md) · [Hard contact in the plane](hard.md)

**What worked.** A sphere placed far behind the obstacle forces strictly positive curvature at a support contact in any direction with a strict support gap. This strengthens the exposed analytic-patch condition even when there is a flat face in the original direction.

**Where it stops.** A smooth strictly convex analytic oval can satisfy the necessary curvature condition in every direction. A mere hull inclusion allows a larger rival, including a strictly nested pair of different hulls.

## Experiment 2. Quantify how far shallow analytic patches can protrude

Let \(\alpha_K\) be the supremum, over all points on relatively open real-analytic boundary patches of \(K\), of the nonnegative part of the minimum outward principal curvature. Take it equal to zero when there are no such patches. With both shapes in \(B_R\), if \(g=s_K(n)-s_D(n)>0\), the preceding proof gives
\[
\alpha_K\ \ge\ \frac{1}{2R+R^2/(2g)}.
\]
Indeed choose \(A=R+R^2/(2g)\) and observe that \(L\le A+R\); let \(\eta\downarrow0\) in the subpatch estimate. Therefore if two convex candidates both satisfy \(\alpha_K,\alpha_D\le\alpha<1/(2R)\), their equal data force Hausdorff distance at most \(\alpha R^2/[2(1-2R\alpha)]\). In the soft case this proves equality whenever
\[
\frac{k\alpha R^2}{2(1-2R\alpha)}\le j_{0,1}.
\]
This uses the independently derived one-wave width theorem for convex candidates in both directions. [Layer estimate](range.md)

**What worked.** The two estimates constrain opposite sides of a possible disagreement: a support gap requires enough curvature on an analytic patch, and a nonempty convex disagreement requires enough width for a Dirichlet eigenfield. This gives a positive result even with some strictly curved analytic portions.

**Where it stops.** For analytic round balls in a tight common enclosure the curvature hypothesis in this quantitative estimate already fails. The condition tests a class with its higher-curvature parts outside analytic patches.

## Experiment 3. Construct a planar example with an analytic open side

Take an enumeration \(q_j\) without repetition of a countable dense subset of \([0,\pi)\). Define \(V(s)=\sum_{j\ge1}2^{-j}|\sin(s-q_j)|\), which is \(\pi\)-periodic and Lipschitz. At each \(q_j\) the jump in the one-sided derivatives of \(V\) is \(2^{1-j}\). The other summands have matching derivatives there, and dominated convergence applies to the difference quotients by their uniform Lipschitz bounds. Set \(g(s)=\max(0,\cos(2s))^2\). Choose \(c>0\) so that \(\kappa(s)=c g(s)(1+V(s))\) integrates to \(\pi\) on \([0,\pi]\). It is a continuous nonnegative curvature, positive on intervals where it is nondifferentiable on a dense set.

Put \(\theta(s)=\int_0^s\kappa(t)\,dt\) and \(\gamma(s)=\int_0^s(\cos\theta,\sin\theta)\,dt\). The tangent negates after an arclength \(\pi\), so the unit-speed \(C^2\) curve closes after \(2\pi\). It is a simple convex curve: if two points on a proper parameter subinterval coincided, choose the subinterval or its complement with total turning at most \(\pi\). The scalar projection of the tangent onto the midpoint of that angular interval is nonnegative throughout and positive on an interval (also when the turning is zero), contradicting the returned position. For convexity, project \(\gamma(s)-\gamma(s_0)\) on the inward normal at \(s_0\): its derivative has the sign of \(\sin(\theta(s)-\theta(s_0))\), first nonnegative and then nonpositive before the zero displacement after one period. Every tangent line is therefore a support line.

The boundary has straight open intervals where \(g=0\). Every analytic regular arc has analytic curvature in arclength. Hence no analytic open arc can include a point where \(g>0\), because every such interval contains a nondifferentiability of \(\kappa\). The example satisfies Experiment 1 and is excluded from a class requiring the absence of every analytic open boundary patch.

**What worked.** The fixed deterministic construction gives a large convex obstacle of any chosen scale with flat analytic sides and curvature on the rest of its boundary.

**Where it stops.** The construction does not produce equal-data competitors; it verifies that the geometric theorem includes shapes with genuine analytic pieces.
