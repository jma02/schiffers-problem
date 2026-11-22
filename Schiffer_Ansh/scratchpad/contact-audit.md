# Independent check of boundary contact for sound-soft obstacles

Let two \(C^2\) hypersurfaces meet at 0 with equal tangent and equal exterior side. Suppose the open region locally above both belongs to the unbounded common exterior, where the radiating total fields agree. Write their graphs as \(z=f_i(x)\), \(x\in\mathbb R^{N-1}\). The argument below verifies equality on a neighborhood of 0 for any \(N\ge2\) and any positive fixed \(k\).

## 1. A patch of comparable gap heights

For \(\delta=f_2-f_1\), assume \(\delta(x_j)>0\) for points \(x_j\to0\). Fix \(M\ge1\) larger than the Hessian norm on a small convex chart. Let
\[
y_j=x_j+M^{-1}\nabla\delta(x_j),\qquad h_j=\delta(y_j).
\]
The gradient vanishes at 0, so \(y_j\to0\) and the full step lies in the chart. Taylor's inequality gives \(h_j\ge\delta(x_j)+|\nabla\delta(x_j)|^2/(2M)>0\). Also \(|\nabla\delta(y_j)|\le2|\nabla\delta(x_j)|\le2\sqrt{2Mh_j}\). A second Taylor inequality gives
\[
h_j/2\le\delta(x)\le2h_j\qquad (|x-y_j|\le b\sqrt{h_j})
\]
for a fixed small \(b>0\). This handles sign changes or arbitrarily high order tangency. Negative gaps exchange the two candidates.

**What worked.** The ascent step yields a width-to-height ratio diverging like \(h_j^{-1/2}\), even for an oscillatory gap. **Limitation.** The pointwise estimate on the gradient of the gap is only justified at the shifted center. It is not automatic at an arbitrary positive point of a sign-changing function.

## 2. Mass decay without assumptions about a discrepancy's boundary elsewhere

Fix one of these centers and abbreviate \(y=y_j\), \(h=h_j\). Write \(S_r=\{|x-y|<r,\ f_1(x)<z<f_2(x)\}\) for \(r\le b\sqrt h\), and let \(v=\Re u_1\). The trace vanishes on the lower physical wall and on the upper wall by exterior agreement. The field cannot vanish identically on any exterior open set because its real incident part stays of order one along a sequence at infinity and the scattered field decays.

Use a cutoff in \(x\) equal to one on the disk of radius \(r\), supported in the disk of radius \(r+\ell\), and with gradient bounded by \(2/\ell\). Testing \(-\Delta v=k^2v\) with \(\eta^2v\), which has zero trace on all faces, gives
\[
\int_{S_r}|\nabla v|^2\le (2k^2+16/\ell^2)\int_{S_{r+\ell}}v^2.
\]
The one-dimensional Dirichlet Poincaré inequality along each vertical segment yields
\[
\int_{S_r}v^2\le (2h/\pi)^2(2k^2+16/\ell^2)\int_{S_{r+\ell}}v^2.
\]
For \(\ell=10h\) the factor is below \(1/2\) at small \(h\). Starting with \(r=\gamma h\), any fixed \(0<\gamma<1\), one can take at least \(b/(20\sqrt h)\) such steps for small \(h\). All resulting outer integrals are bounded by the local \(L^2\) mass of the fixed field. Thus \(\int_{S_{\gamma h}}v^2\le C\exp(-c/\sqrt h)\).

## 3. Uniform boundary doubling at the moving centers

Set \(Y=(y,f_1(y))\), \(E_1=\mathbb R^N\setminus\overline D_1\). If \(L\) bounds the Lipschitz constant of \(f_1\), choose \(0<\gamma<1/[2(1+L)]\). Then \(B_{\gamma h}(Y)\cap E_1\subset S_{\gamma h}\) because any point of this physical ball above the lower face has height above it less than \((1+L)\gamma h\).

Apply boundary doubling to the harmonic function \(V(X,\tau)=e^{k\tau}v(X)\) in \(E_1\times\mathbb R\) near \((0,0)\), with zero Dirichlet trace. Its boundary is \(C^2\), hence \(C^1\)-Dini. At a sufficiently small fixed coarse radius its modified frequency at the original point is finite. This follows from positivity of the spherical trace mass at some small radius, since the function is nonzero. Kenig and Zhao's Corollary 6.11 gives the following bound for a fixed \(R_0>0\), some \(K<\infty\), boundary centers \(Z\) near the original point, and \(0<r<R_0\):
\[
\int_{B_{R_0}(Z)\cap(E_1\times\mathbb R)}V^2
\le (R_0/r)^K\int_{B_r(Z)\cap(E_1\times\mathbb R)}V^2.
\]
One direct passage from the stated corollary uses interior centers tending to \(Z\). Its distance restriction holds for centers sufficiently near the boundary after choosing any strictly positive Dini modulus dominating the boundary modulus. Domain integrals over fixed-radius moving balls are continuous by dominated convergence. The constants are uniform for nearby centers. The coarse ball contains a fixed smaller ball of positive mass, so the fine mass is bounded below by \(c_0 r^K\). [Kenig and Zhao, Corollary 6.11, equation (6.12)](https://arxiv.org/pdf/2102.07281#page=32)

Use \(Z=(Y,0)\), \(r=\gamma h\). By slicing the lifted ball in \(\tau\), its mass is at most \(2r e^{2kr}\int_{S_r}v^2\). This contradicts the polynomial lower bound as \(h\downarrow0\). Thus neither sign of gap can occur arbitrarily close to contact, proving local equality.

**What worked.** The doubling constant applies to the fixed field on its fixed physical exterior, uniformly at the moving centers. The strip's corners never enter the doubling hypothesis. **Limitation.** Boundary unique continuation at a single fixed center, by itself, would not justify the needed uniform bound. The two Dirichlet walls are essential to the transverse Poincaré step.

## 4. Exposure during propagation

On a connected boundary component of the first obstacle, consider points of local equality with the same interior side whose exterior chart lies in the unbounded common exterior \(G\). This set is open. At a limit point the normals agree by continuity and the boundaries admit same-sided local graph representations. In a small graph cylinder the region above their maximum is connected, since it connects to a constant horizontal slice above both. It meets \(G\) through a nearby point of the original set, hence lies in \(G\). The proved contact lemma applies there. Thus the set is closed and, if nonempty, equals that whole component. That component is both closed and open on the matching connected component of the second boundary, giving equality of the components.

**What worked.** Exposure propagates with the component using the connected max-graph exterior in every local chart. **Limitation.** A shared component gives no direct information about distinct obstacle components, and nested disjoint boundaries provide no starting contact.

## 5. Audit of its use in the finite-candidate argument

I also checked the alternative blowup proof and the count in the finite-candidate worktree. Rescaling by the positive gap height \(h_j\) about the lower wall makes the two graphs converge in \(C^1_{\rm loc}\) to parallel planes at heights 0 and 1. Both slopes tend to zero near the original point. Boundary doubling controls the normalized lifted fields on every fixed ball uniformly and bounds their limiting growth by one polynomial. Dirichlet Caccioppoli and compact local \(H^1\)-to-\(L^2\) embedding retain unit mass in the limit. Its trace on the upper plane is zero by interior convergence across that plane. Reflection across the lower plane gives an entire harmonic polynomial. Reflection across the second plane then forces a translational period in the normal variable. The polynomial is constant in that variable and the zero trace makes it zero. This independently reaches the same contradiction.

For the finite count the colors of edges are actual unbounded joint exteriors. Local degree in colors is bounded because each omitted component of the complex field's nonzero set costs a fixed volume. In a clique of three or more vertices with constant color \(H\), each component of a minimal finite cover of \(\partial H\) appears in all but at most one member. The patch used to prove this is exposed next to \(H\): choose a point in the component outside the other covering components, then a small chart there. The chart's exterior side contains points of \(H\) and none of \(\partial H\), so the whole side is in \(H\). For any two alleged exceptions to component membership their closed boundary intersections cover the exposed patch. One of those intersections has relative interior. Component propagation identifies that component in the alleged exception.

Every pair of distinct selected components occurs in at least one common clique member and is consequently disjoint. Each connected compact smooth boundary hypersurface separates space by the generalized Jordan–Brouwer theorem (or Alexander duality for an orientable boundary). Since \(H\) approaches all surfaces from infinity, their bounded insides are pairwise disjoint. An omitted surface has some point in the omitting candidate's open exterior; near it there is an open discrepancy in its bounded inside. The relevant discrepancy component is trapped in that same inside. Assigning one such inside to each non-full candidate gives disjoint solids of the minimum required volume. This confirms the uniform monochromatic-clique bound. The finite forward-color subsequence recursion then uses only that all forward colors are seen by its last vertex, where the number of colors is bounded.

**What worked.** The argument handles disconnected obstacles without any uniform bound on their number of components. **Where it stops.** The finite-fiber bound does not exclude a pair of nested disjoint obstacles, even when both are connected.
