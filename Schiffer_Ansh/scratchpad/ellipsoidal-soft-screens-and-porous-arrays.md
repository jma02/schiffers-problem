# Ellipsoidal soft screens, including porous approximations

Let \(S=\{x_1=0,\ \sum_{i=2}^n x_i^2/a_i\le1\}\), \(a_i>0\), be a filled ellipsoidal screen in \(\mathbb R^n\), \(n\ge2\). The positive confocal coordinate \(\xi\) parametrizes its complement. The limiting screen has zero Dirichlet trace on both lips. The following checks address a complex-zero exclusion and a family of actual smooth positive-volume obstacles to which it applies.

## Experiment 1. Finite energy and separated unit data at the screen

In the coordinates \(x_1=\xi\omega_1,\ x_i=\sqrt{\xi^2+a_i}\,\omega_i\) for \(i>1\), put \(h_*=\prod_{i>1}\sqrt{\xi^2+a_i}\), \(a_1=0\). The volume density is
\[
 h_*\left(\omega_1^2+\sum_{i>1}\frac{\xi^2\omega_i^2}{\xi^2+a_i}\right).
\]
The physical radial Dirichlet coefficient is \(h_*\), positive through zero. The angular energy coefficients for the rotation generators \(L_{ij}\) are
\[
 \frac{h_*\xi^2}{(\xi^2+a_i)(\xi^2+a_j)}.
\]
Each is bounded for \(0\le\xi\le L\), and every coefficient with \(i=1<j\) is bounded below positively. These formulas follow from the orthogonal metric, or directly from the confocal identity. Thus \(\chi(\xi)\Phi_j(\omega)\) is an admissible finite-energy auxiliary lift of the unit angular mode's two lip data, even when its two values differ. Here \(\chi\) equals one near zero and has fixed compact radial support. Its physical energy is \(O((1+n_j)^2)\) for angular degree label \(n_j\). The equator corresponds to the rim and has zero spherical measure.

On a fixed ball the Sobolev embedding from the two-lip screen energy space into \(L^2\) is compact by restricting to the two half-balls. Zero traces on both lips give the ordinary global \(H^1\) zero-screen subspace: half-ball Sobolev gluing applies across the hyperplane, where the traces match a.e., and the rim is polar by a logarithmic tube cutoff. The truncated problem has the usual Fredholm Gårding estimate with the outer outgoing Dirichlet-to-Neumann map. Its homogeneous kernel vanishes by flux, Rellich and continuation in the connected screen exterior. Correcting the lift by the zero-trace resolvent therefore costs only a polynomial in \(1+n_j\).

Conversely, for a finite-energy solution \(u\) the radial energy gives unweighted \(\partial_\xi u\in L^2(d\xi\,d\omega)\). The unweighted angular \(L^2\) norm on a regular outer strip, combined with this derivative bound, gives \(u\in H^1((0,L);L^2(S^{n-1}))\). Its trace at zero agrees on each open hemisphere with the local physical lip trace by nonsingularity there. This justifies projection onto any angular mode and its endpoint trace. The projected product \(R_j(\xi)\Phi_j(\omega)\) has finite energy at the rim by radial \(H^1\) and the bounded angular coefficients. Its outgoing condition follows by angular projection at infinity, since the confocal parametrization differs from \(\xi\omega\) by \(O(1/\xi)\) with the same differentiable expansion. Uniqueness gives the unit-mode separated solution. The radial equation is regular through zero, with the potential coefficient \(O((1+n_j)^2)\). Its \(L^2\) right side bounds \(\|R_j''\|_{L^2}\) polynomially, hence \(|R_j'(0)|\) polynomially. Use a smooth outer positive-radius confocal ellipsoid and its two physical Cauchy data for the compact-source far-sector bound. A slightly larger free collar gives their polynomial bounds by local elliptic estimates, without invoking bounds for screen edge densities.

**What worked.** The radial trace survives angular degeneration at the rim. The fixed smooth auxiliary layer permits exactly the complex-radius sector estimate of the positive-volume ellipsoid.

## Experiment 2. Meridian sections cannot hide a varying radial level

On a hypothetical real exterior hypersurface of complex zeros at \(\xi>0\), fix a subpatch away from the axis \(\omega=\pm e_1\). In \(n=2\) an interval lying on that axis would give a vanishing axial radial function and contradict its large-radius plane-wave asymptotic. In higher dimensions the axis has insufficient dimension. The map \(v=\omega_\perp/|\omega_\perp|\) to \(S^{n-2}\) has two-dimensional ambient kernel. Consequently its differential on an \((n-1)\)-patch has rank at least \(n-3\). If its rank is less than \(n-2\) throughout the patch, it is constantly \(n-3\), and the constant-rank theorem gives a relatively open piece of a full two-dimensional fixed-\(v\) meridian in the patch. Its analytic Helmholtz trace vanishes throughout that real meridian, contradicting the unit incident modulus at real infinity. This works even when \(d\) projects to zero on this meridian.

Otherwise shrink to a full-rank coordinate patch with nonexceptional \(v\), as the exceptional transverse directions have empty interior. Each one-real-dimensional connected section lies in the common zero set of the complex outgoing field and its incoming reflection on that meridian. In the finite angular projection of the inherited trace argument all its analytic curve components have constant radial parameter. Local finiteness and the finite fibers of the angular map make \(\xi\) locally constant along every section, hence constant there. The section gives a genuine angular interval, so analytic continuation on that same meridian makes the total field zero at its pole \(e_1\). The axial function \(\xi\mapsto U(\xi,e_1)\) is common to all meridians and nonzero at large real radii. Its zeros are discrete. Continuity on the full-rank product chart therefore forces a single value \(\xi_*>0\) for the entire patch. At this value the angular trace is zero on an open patch, hence on the entire connected sphere.

At \(\xi=0\) the total radial trace is zero. The radial energy between zero and \(\xi_*\) for each sufficiently high angular index is strictly positive: the controlled rotations \(L_{1j}\) have sum of squared norms at least \(l\) on each round harmonic degree \(l\), by subtracting the largest degree-\(l\) Casimir in the transverse variables from the full Casimir. The bounded-bandwidth angular potential makes the round low-degree mass of a high angular eigenfunction tend to zero. Hence two zero endpoints force each high total radial mode to vanish identically. The total field at real infinity has asymptotically constant angular \(L^2\) norm and tends weakly to zero, which is impossible if it lies in a fixed finite-dimensional angular space.

The real exterior complex-zero locus is analytic. Absence of a hypersurface implies it has dimension at most \(n-2\), by real analytic stratification. The connected screen complement stays path connected after deleting this locally stratified set, by a small transverse path perturbation on compact subdomains.

**What worked.** Every complete nonexceptional meridian passes through the same axial point. The oscillating large-radius real trace supplies the high modes even for incidence normal to the screen, whose incident trace at zero is constant. **Scope.** This uses the angular separation of the full ellipsoidal screen.

## Experiment 3. Perforated plates with arbitrarily small projected area

Let \(D_j\) be any admissible smooth soft solids lying in shrinking neighborhoods of \(S\). The number of components can vary. On a fixed encircling ball let \(V_j\) be the closed \(H^1\) space of zero-extended fields vanishing on \(D_j\). Sufficient conditions below force \(V_j\) to converge in the sense of Mosco to the full soft screen space \(V_S\).

First, let \(G_j\) be the orthogonal projection of the open true solid onto the screen's plane, intersected with \(S^\circ\) (relative interior). If every weak-* subsequential limit of \(\mathbf 1_{G_j}\) in \(L^\infty(S^\circ)\) is positive a.e., the assertion holds. For weakly convergent bounded \(u_j\in V_j\), compact traces on the fixed plane converge strongly in \(L^2(S)\). Along almost every normal line over \(G_j\), \(u_j\) has a zero at a height bounded in absolute value by the tube width \(h_j\). Absolute continuity gives \(\int_{G_j}|Tu_j|^2\le h_j\int|\partial_1u_j|^2\). A subsequential limit \(\theta\) therefore gives \(\int_S\theta|Tu|^2=0\). This covers staggered holes occupying a fixed fraction of face area.

Second, fix a compact inner patch of \(S^\circ\). Take a grid of tangent \((n-1)\)-cubes \(Q'\) of mesh \(\ell_j\downarrow0\) covering it in \(S^\circ\); write \(Q\) for the \(n\)-cube of side \(\ell_j\) with equatorial section \(Q'\). Suppose for each such cell there is a compact \(E_{j,Q}\subset \bar D_j\cap Q\) such that
\[
  \max_Q\frac{\ell_j^{\,n-1}}{\operatorname{cap}_{3Q}(E_{j,Q})}\longrightarrow0
\]
on each inner patch. Here the relative Dirichlet capacity uses \(H^1_0(3Q)\) and tests at least one quasi-everywhere on the compact set. No positive projected area fraction is needed. To see this, put \(b=\fint_{3Q}u_j\) and choose \(\eta\in C^\infty_c(3Q)\) equal to one on \(Q\), with \(|\nabla\eta|\le C/\ell_j\). For \(b\ne0\), \(\Re[\eta(1-u_j/b)]\) tests the relative capacity. Cube Poincaré gives
\[
 |b|^2\operatorname{cap}_{3Q}(E_{j,Q})\le C\int_{3Q}|\nabla u_j|^2 .
\]
The same inequality is automatic at \(b=0\). The scaled plane trace inequality on the cube applied to \(u_j-b\), plus the ordinary bulk Poincaré estimate, yields
\[
  \int_{Q'}|Tu_j|^2
   \le C\left(\ell_j+\frac{\ell_j^{\,n-1}}{\operatorname{cap}_{3Q}(E_{j,Q})}\right)
       \int_{3Q}|\nabla u_j|^2 .
\]
The enlarged cubes have bounded overlap, so the limit has zero trace on each inner patch and on the full screen. In both coverage methods, the polar rim handles the trace-to-space passage as in Experiment 1. The opposite Mosco inclusion follows by approximation with smooth functions vanishing near \(S\), since the solids lie in its shrinking tubes.

For an explicit example take one smooth solid ball centered on the plane per cell, radius \(r_j=\ell_j^\alpha\). In \(n\ge3\) take \(1<\alpha<(n-1)/(n-2)\). The capacity is bounded below by the whole-space ball capacity \(c_nr_j^{n-2}\). The criterion holds while the total projected area fraction is of order \((r_j/\ell_j)^{n-1}\to0\). In \(n=2\) comparison with an enclosing disk gives capacity at least \(c/\log(C\ell_j/r_j)\). For instance \(r_j=\ell_j\exp(-\ell_j^{-1/2})\) works. Use only grid centers in \(S^\circ\); each fixed compact inner patch is covered eventually.

With \(k_j\) in a compact positive band, the fixed outer variational estimate, limit uniqueness, and Mosco convergence give bounded physical norms and compact smooth convergence off \(S\), together with uniform far-field decay. Thus all matching rivals lie in a common ball by the farthest-point zero-trace argument. For any point in the nonzero exterior of the screen solution a compact path of nonzeros to the far region survives for large \(j\); on this path a rival cannot have a first contact because the true field is nonzero. The filled union of any equal-data pair therefore has volume tending to zero by dominated convergence and the zero-set result in Experiment 2. An unequal pair requires a fixed positive volume of discrepancy throughout a bounded positive band, a contradiction. Frequencies \(k_j\to0\) reduce to small capacity by rescaling the common bounded true enclosure. Consequently all sufficiently late members of either class in this experiment are identified against every admissible soft rival, uniformly in every \(0<k\le K\) and all incident directions.

**What worked.** The local \(n\)-dimensional capacity of the particles per unit \((n-1)\)-dimensional face area controls the limiting screen. Explicit disconnected arrays with vanishing planar projections inherit its one-wave obstacle uniqueness. **Limit.** A Hausdorff mesh of arbitrarily tiny particles alone can have total capacity tending to zero; it need not have the full screen as its variational limit. The threshold in the capacity ratio and the mesh size are qualitative for fixed \(S,K\).
