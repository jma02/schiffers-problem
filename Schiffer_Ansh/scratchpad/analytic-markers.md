# Real-analytic convex ovals with a quantitative one-wave inclusion test

Fix a planar wave number \(k>0\). This experiment constructs obstacles that can be much wider than a wavelength. Only their physical boundary and a single complex far field enter the statement. The analytic structure used to distinguish them lies away from the real plane.

For an integer \(m\ge3\), choose \(a>0,\ 0<\sigma\le1/32,\ 0<\eta<a/10\). Use the radial boundary
\[
 r(\theta)=a-\eta\exp\!\left(-\frac{\sigma^2}{\sigma^2+\tan^2(m\theta/2)}\right).
\]
At poles of the tangent use the continuous value \(a-\eta\); this defines a real-analytic periodic function there by rewriting the fraction in sines and cosines. For every fixed \(a,m,\sigma\), all sufficiently small positive \(\eta\) give strictly convex ovals, by convergence in \(C^2\) to the circle and the polar curvature formula. Allow arbitrary translations and rotations. Let \(D\) denote such an oval and let \(R=a-\eta/e\), the largest radial coordinate. Define
\[
h=200(a\sigma/m+\eta),\qquad b=h+R(1-\cos(\pi/m)).
\]

**Result.** If a convex admissible rival \(K\) has the same far field as \(D\), for either boundary condition every point of \(D\) lies within distance \(b\) of \(\overline K\). For the sound-soft condition, if \(kb\le j_{0,1}\), then \(D\subseteq K\). In particular the data determine \(D\) among all convex rivals of at most its area, and give uniqueness within the whole class of these ovals satisfying the displayed bound. The parameters, location and orientation of two compared ovals need not be known or equal. For any fixed \(k,a\) one can first enlarge \(m\), then decrease \(\sigma\) and \(\eta\) to meet the hypotheses. There is no upper bound on \(ka\).

## Experiment 1. Put an obstruction to continuation at each vertex

The \(m\) equally spaced maximum-radius points are the vertices of a regular polygon of circumradius \(R\). Consider one such point \(p\), rotating and translating the coordinates so its local angle is zero and \(p=(R,0)\). Suppose \(\operatorname{dist}(p,\overline K)>h\). The rival field satisfies Helmholtz on the real disk \(B(p,h)\). The two exteriors have connected intersection: the exterior of two disjoint compact convex sets in the plane is connected, and if they intersect, their union is star-shaped about any intersection point. Thus equality of far fields identifies the total fields on the exterior side of a neighborhood of \(p\).

In the soft case let \(F\) be the rival's real total-field component \(\Re u_K\). In the hard case take \(F=\det(\nabla\Re u_K,\nabla\Im u_K)\). In both cases \(F\) vanishes on the true wall near \(p\). The soft component is nontrivial by the traveling incident wave. The determinant is nontrivial for a nonempty hard obstacle by the [far-field gradient calculation](exposed-patches.md). An empty rival is excluded by the nonzero far field of the true obstacle.

The scalar \(F\) has a holomorphic extension to the complex ball \(\lVert z-p\rVert_{\mathbb C^2}<h/10\). To see the **uniform radius**, use the interior Green representation for each real Helmholtz component over the real circle of radius \(h/2\) about \(p\). For an integration point \(y\) on that circle, the bilinear square \((z-y)\cdot(z-y)\) differs from \(h^2/4\) by at most \(h\lVert z-p\rVert+\lVert z-p\rVert^2\). Its real part stays positive, so the outgoing fundamental solution has a holomorphic branch there. The same argument applies to the derivatives under the integral. The field amplitude affects the bounds for the continuation, while the radius just used is uniform.

Write \(s=\tan(m\theta/2)\) and \(e(s)=(\cos(2\arctan(s)/m),\sin(2\arctan(s)/m))\). Both components are holomorphic for \(|s|<1/2\). For \(|s|\le2\sigma\), the arctangent power series gives \(|\arctan(s)|\le |s|/(1-|s|^2)\). The sine and cosine power series then give \(\|e(s)-e(0)\|\le 5|s|/m,\ \|e(s)\|<2\). For \(|s|<\sigma\) the function
\[
E(s)=\exp[-\sigma^2/(\sigma^2+s^2)]
\]
has modulus at most one since the real part of \(\sigma^2+s^2\) is positive. Hence the complex parametrized graph \((a-\eta E(s))e(s)\) stays within \(h/10\) of \(p\). By continuation of the zero wall trace,
\[
F((a-\eta E(s))e(s))=0\qquad (|s|<\sigma).
\]

Fix any real \(0<c<e^{-1/2}\). There are infinitely many distinct \(s_n\to i\sigma\) inside \(|s|<\sigma\) with \(E(s_n)=c\). Indeed choose the square root approaching \(i\sigma\) of
\[
s_n^2=\sigma^2\!\left[-1-\frac1{\log c+2\pi i n}\right].
\]
Taking absolute values shows that \(|s_n|<\sigma\) is equivalent to \(2\log c+1<0\). The function \(s\mapsto F((a-\eta c)e(s))\) is holomorphic on the **larger** disk \(|s|<2\sigma\), by the same bounds with \(c\) constant. Its zeros have an interior accumulation point there, so it vanishes throughout. Varying real \(c\) over the indicated interval and \(s\) over a small real interval now gives a real open sector on which \(F=0\), contradicting its nontriviality in the connected rival exterior. This proves \(\operatorname{dist}(p,\overline K)\le h\) at every vertex.

**What worked.** The singularities at \(s=\pm i\sigma\) supply infinitely many preimages of each of a continuum of radial values. Analytic continuation of a rival field from a sufficiently large real disk would then force its wall condition on an open set. The physical boundary is real analytic everywhere.

**Where it stops.** The complex field bound only holds in a neighborhood proportional to the real distance from the rival. This yields a nonzero localization width, even with exact data. For a nonconvex rival the common exterior near a chosen vertex might also be inaccessible from infinity.

## Experiment 2. Turn localization into exact inclusion

The convex set \(\overline K+\overline B_h\) contains all the vertices, hence their polygon. That polygon contains the disk of radius \(R\cos(\pi/m)\) about its center. Since \(D\subset B_R\) up to boundary, \(\overline D\subseteq\overline K+\overline B_b\). The [convex-layer eigenvalue estimate](range.md) shows that a sound-soft discrepancy sticking out beyond a convex \(K\) cannot be contained in a layer of width \(b\) when \(kb\le j_{0,1}\). Thus \(D\subseteq K\). Equal or lesser area of \(K\) forces equality by convexity and regular openness. If both candidates satisfy the marker and width conditions, exchanging their roles gives equality.

**What worked.** The eigenvalue bound promotes approximate one-sided support information to exact inclusion. Distinct high-frequency ovals in the class can have different numbers of marked directions.

**Where it stops.** A larger unrestricted rival can still contain the whole true body. This argument proves no one-sided area-free uniqueness against all convex competitors and provides no comparable Neumann layer-eigenvalue step.
