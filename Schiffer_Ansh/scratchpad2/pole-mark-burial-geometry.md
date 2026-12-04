# Boundary marks that exclude buried star-shaped or convex-piece rivals

Let \(D\) be a filled planar regular analytic Jordan domain. Choose a finite set of wall marks \(p_i\). Section 5 of [the pole-mark theorem](pole-marks-support.md) gives analytic perturbations \(D_h\) tending to \(D\) in each finite smooth norm. For every sufficiently small positive \(h\), every soft rival \(K\) strictly buried in \(D_h\) and matching one traveling plane at any positive frequency satisfies

\[
                     \operatorname{dist}(p_i,K)\le C h.
\]

The constants can depend on all selected marks. Each assertion below concerns one frequency and incidence at a time and allows the rival to vary with both. A proper contained rival with a contact is excluded by the separate contact theorem for connected true walls.

## Three marks for a nonstar reference

For a \(C^2\) Jordan body with outward normal \(n\), the set of all star centers equals the intersection of all halfplanes \((c-p)\cdot n(p)\le0\), over \(p\in\partial D\). Necessity follows by examining the initial segment from \(p\) to \(c\). For sufficiency consider the flow \(x'=c-x\). In the exterior tubular collar its unsigned distance \(s\) to \(D\) has derivative \(n(p)\cdot(c-p)-s\le-s\), where \(p\) is the nearest wall point. Consequently the flow preserves \(D\). Its trajectories sweep out the full segment to \(c\), and their limit \(c\) belongs to the compact \(D\).

If there is no star center, the four halfplanes at the extreme points in the coordinate directions trap any possible center in a compact box. The finite intersection property and the planar Helly theorem then give at most three wall halfplanes with empty intersection. On a fixed compact box containing \(D_h\), the maximum of \((c-p_i)\cdot n(p_i)\) is bounded below by a common positive constant γ. The signed-distance Taylor expansion gives, for a fixed small \(t>0\) and the offending \(i\),

\[
                    \operatorname{dist}((1-t)p_i+tc,D)\ge t\gamma/2.
\]

If \(K\) had star center \(c\), choose \(p'_i\in K\) within \(Ch\) of \(p_i\). The segment \([p'_i,c]\) lies in \(K\subset D_h\). For all small \(h\) it has a point outside \(D_h\) by the displayed strict distance. Thus these three marks exclude every buried star-shaped rival at every frequency.

## Any prescribed finite number of convex pieces

If the regular \(C^2\) Jordan domain is nonconvex, its signed curvature takes the sign opposite to that of a convex boundary at some point. Indeed a simple regular closed curve with everywhere nonnegative oriented curvature bounds a convex body. In a chart with material below its graph there is therefore an open strictly convex graph arc. For a given finite \(N\), mark any \(N+1\) distinct points on a sufficiently short subarc. All pairwise midpoints lie strictly outside \(D\), and the smallest of their distances to \(D\) is positive. Choosing \(h\) after these marks retains this property for arbitrary \(p'_i\in K\) within \(Ch\) of \(p_i\) and with \(D_h\) in place of \(D\). Some two of these points belong to a common piece whenever \(K\) is a union of at most \(N\) compact convex sets. Their midpoint contradicts burial. Each fixed \(N\) admits one family valid at every positive frequency. This argument also explains why a nonconvex \(C^2\) Jordan body cannot itself be a finite union of compact convex pieces.

## Explicit mesh bounds for a general reference

Choose a Euclidean δ-net of ∂D. Suppose \(K\) is star shaped or the union of at most two compact convex sets. Set ε=δ+Ch. Then the full boundary of \(D\) lies in the closed offset \(K+\overline B_\epsilon\). This offset has connected complement. For a star set the offset remains star about the same center. For two convex sets, thicken each separately and choose from every exterior point a direction having nonpositive inner product with both strict separating normals pointing toward the pieces. The resulting ray escapes both pieces. The Jordan separation theorem gives \(D\subset K+\overline B_\epsilon\). Thus every point of \(D_h\) lies within

\[
             e=\delta+Ch+\sup_{x\in D_h}\operatorname{dist}(x,D)
\]

of \(K\). The following deterministic cutoffs hold for every such candidate.

* For connected \(K\) with diameter at least \(6e\), partition the plane into squares of side \(e\). In each square meeting the open shell pick one shell point and a \(q\in K\) within \(e\) of it. The square is contained in \(B_{3e}(q)\). Every circle of radius at most \(3e\) about \(q\) meets the connected set \(K\). The zero extension of any compactly supported smooth shell test function therefore has a zero on each such circle. The one-dimensional Dirichlet Poincaré inequality on an interval of length \(2\pi\), integrated with the polar Jacobian, gives \(\int_{B_{3e}(q)}u^2\le36e^2\int_{B_{3e}(q)}|\nabla u|^2\). The square centers associated with any balls through the same point lie within \(5e\) of it. There are at most 121 such lattice centers. Thus \(\lambda_1(D_h^\circ\setminus K)\ge(66e)^{-2}\). Two far-apart wall marks enforce the diameter condition when \(e\) is small. A single physical shell eigenfunction now excludes \(e<1/(66k)\).
* For two convex pieces, let \(T=\operatorname{diam}D_h\). Steiner's planar parallel-volume formula and the convex perimeter bound \(P\le\pi T\) give \( |D_h\setminus K|\le2\pi T e+2\pi e^2\). The estimate also holds for segments and single points by outer approximation. Faber–Krahn excludes \(2Te+2e^2<j_{0,1}^2/k^2\).

The mesh is chosen for the prescribed frequency ceiling, then \(h\) after the mesh. Varying meshes need not give a common analytic extension radius. For a general reference neither argument by itself gives one fixed finite mesh for an unbounded set of frequencies.

## Limit check and precedents

For buried competitors with at most \(N\) material components, extracting a Hausdorff limit \(L\) along vanishing mesh gives \(\partial D\subset L\subset D\). In a fixed containing disk the shell complements have at most \(N+1\) components. Planar Dirichlet Mosco convergence therefore applies to \(D^\circ\setminus L\). Normalize the two independent physical quadratures in the connected original shell. Compact embedding and Mosco give two orthonormal limiting eigenfunctions at the limiting squared frequency. The original connected shell's ground eigenfunction was strictly below this doublet, so the limiting third Dirichlet eigenvalue is at most that squared frequency. These assertions concern the direct sum of all sealed chambers. Distinct chambers can carry the two modes. An inference of a doublet in any one chamber would require more information.

The qualitative existence of dense analytic generators with unrestricted one-wave uniqueness was already obtained by natural-boundary constructions, including John's `a-natural-core-excludes-unrestricted-zero-arcs.md` and `physical-natural-boundary-determines-the-analytic-wall.md` at `9d89b8e`. The experiment here gives a finite set of certificates for the prescribed meromorphic mark family and explicit geometric mesh cutoffs. The earlier nonanalytic finite convex-piece coloring argument occurs in `scratchpad2/escaping-convex-pieces.md`. Neither the local secant argument nor the three-halfplane argument transfers the analytic pole-mark conclusion to rivals extending outside the true body.
