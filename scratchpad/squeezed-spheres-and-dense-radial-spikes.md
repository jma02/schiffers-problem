# Squeezed spheres and dense radial spikes at every capacity strength

Fix \(n\ge3\) and \(0<b<R\). Center the two reference balls at zero. A sound-soft solid made of a dense array of thin radial spikes of approximately length \(b\) can have the whole closed \(b\)-ball as its Hausdorff limit and a finite nonzero effective potential inside that ball. The following arrays have a uniform single-wave separation from mildly squeezed \(R\)-spheres, even when their effective strengths tend to infinity. The spike directions need no exact rotation symmetry.

## Geometry and conclusion

Put \(m=n-1\). On \(S^m\) choose a maximal set of points separated by geodesic distance \(\ell\), with their geodesic Voronoi cells \(C_i\). Each cell is contained in the \(\ell\)-ball of its point and contains its \(\ell/2\)-ball. Choose a concentric angular guard cap \(D_i\) of radius \(\ell/4\). For a strength \(q>0\) take the closed concentric subcap \(A_i(q)\) whose Dirichlet condenser capacity relative to \(D_i\), in the spherical metric, is \(q|C_i|\). Such a radius exists uniquely by the radial capacitary formula below. For \(q=0\) take \(A_i(0)\) empty. Define
\[
     T(q,L)=\{r\omega:0\le r\le L,\ \omega\in\bigcup_i A_i(q)\}.
\]
Fix \(0<\delta<1\), \(0<e<b\), and an arbitrary \(q>0\). Take any smooth solid \(K\), star-shaped about zero, satisfying
\[
 T((1-\delta)q,b-e)\ \subset K\
 \subset\overline B_e\ \cup\ T((1+\delta)q,b+e).                         \tag{1}
\]
For example use smooth angular bumps with flat tops on the smaller caps, support inside the larger ones, and baseline radial height \(e\). These give connected smooth solids with connected exterior. The holes between the spikes can be large compared with their angular diameters.

There exist positive upper bounds on \(\ell,\delta,e\) and the outer squeeze width \(\epsilon\), depending only on \(n,b,R\), such that every \(K\) in (1) has different full complex far field from every bounded \(C^2\) sound-soft solid \(O\) with connected exterior satisfying
\[
      \overline B_{R-\epsilon}\subset O\subset\overline B_{R+\epsilon}
\]
at every \(k>0\) for each prescribed traveling plane wave. All \(q>0\) are allowed. On a fixed compact positive frequency band the bounds can be chosen to give a strictly positive uniform \(L^2(S^m)\) far-field gap. The scales and the gap are qualitative.

## The angular corrector

Let \(w_q\) be zero on all the subcaps, harmonic on each guard annulus, and one off the guards. Set \(w_0=1\). For inner and outer angular radii \(s,t\) the capacity is
\[
   |S^{m-1}|\left(\int_s^t (\sin h)^{1-m}\,dh\right)^{-1}.
\]
It ranges continuously from zero to infinity since \(m\ge2\). For the profile of \(w_q\) the outward flux is constant per unit area on each guard boundary. Integration by parts therefore gives, for \(v\in H^1(S^m)\) vanishing on the closed subcaps,
\[
 \int_{S^m}\nabla_S w_q\cdot\nabla_S v
       =q\sum_i |C_i|\fint_{\partial D_i} v,\qquad
 \int_{S^m}|\nabla_S w_q|^2=q|S^m|.                                    \tag{2}
\]
For \(q=0\) the first identity has both sides zero. The squared \(L^2\) norm of \(1-w_q\) is at most \(C\ell^2q\) by Dirichlet Poincaré on the guard caps. If \(0\le q_-\le q_+\), the squared gradient norm of \(w_{q_+}-w_{q_-}\) is \((q_+-q_-)|S^m|\). Indeed this difference vanishes on the smaller subcaps and guard boundaries, so its gradient is orthogonal to that of \(w_{q_-}\).

The difference between the weighted sum of boundary means in (2) with \(q\) removed and \(\int_{S^m}v\) is at most \(C\ell\|\nabla_S v\|_2\). On each cell, the difference between its mean and its guard surface mean is at most \(C\ell^{1-m/2}\|\nabla_S v\|_{L^2(C_i)}\). To see this, take gnomonic coordinates centered at the mesh point: the cell is convex because the bisectors are great hyperspheres, the metric is uniformly comparable to the Euclidean metric, and the coordinate diameter is at most \(C\ell\). Apply Poincaré after subtracting the cell mean and use the rescaled trace estimate on the concentric guard, which has a collar of width comparable to \(\ell\) in the cell. The cells have volumes comparable to \(\ell^m\). Summing with Cauchy–Schwarz gives the estimate. All constants here are independent of the particular mesh.

## The limit in the buried ball

Suppose the four widths tend to zero, \(k_j\to k>0\), \(d_j\to d\), and the angular strengths \(q_j\) tend to \(q\in[0,\infty]\). Write \(u_j\) for the zero-extended physical totals of the inner solids. The star-shaped estimate gives local weak \(H^1\) and strong \(L^2\) subsequential convergence to \(u\). The limiting scattered field is outgoing by smooth convergence and the representation on a common free sphere. [Uniform multiplier](convex-silhouettes-without-curvature-bounds.md)

First take \(q<\infty\). For \(q_{\pm,j}=(1\pm\delta_j)q_j\) form \(w_{\pm,j}\) by (2). Lift each to a spatial corrector
\[
 W_{\pm,j}(r,\omega)
     =1-\eta_{\pm,j}(r)(1-w_{\pm,j}(\omega)),
\]
where \(\eta_{\pm,j}=1\) through radius \(b\pm e_j\), then decreases to zero over length \(\ell_j\), with derivative bounded by \(C/\ell_j\) in fixed length units. On each fixed compact annulus away from zero, \(W_{\pm,j}\to1\) strongly in \(L^2\) and weakly in \(H^1\). The radial derivative energy in its transition is \(O(\ell_j)\) by the bound on \(1-w_{\pm,j}\). The angular energy in the strip between the two unmollified endpoints and the two transition endpoints is \(O(e_j+\ell_j)\), including the bounded radial weight. On the common interior the energy identity for the difference of angular correctors gives
\[
                \|W_{+,j}-W_{-,j}\|_{H^1_{\rm loc}(\{r>0\})}\longrightarrow0 .
\]

If \(v_j\) is supported in a common compact annulus away from zero, bounded in \(H^1\), vanishes on \(K_j\), and converges strongly in \(L^2\) to \(v\), (2) and the cell mean estimate give
\[
     \int\nabla W_{-,j}\cdot\nabla v_j
                \ \longrightarrow\ q\int_{B_b}|x|^{-2}v(x)\,dx .       \tag{3}
\]
Indeed apply (2) to the angular slices through radius \(b-e_j\), where all lower subcaps lie in \(K_j\). Integrate with weight \(r^{n-3}dr\). The total error from replacing the guard means by cell means is \(O(\ell_j)\) by the uniform \(H^1\) bound and the support condition. The transition contribution tends to zero by Cauchy–Schwarz. The strong \(L^2\) limit gives (3) on the changing radial interval.

For a real compactly supported smooth test \(\phi\) away from zero, \(W_{+,j}\phi\) is admissible in the inner exterior for large \(j\) by the upper containment in (1). In its weak Helmholtz equation, the part containing \(\nabla W_{+,j}\) can be replaced by the lower corrector, with error tending to zero. Apply (3) to \(v_j=\phi u_j\); the remaining term \(\int u_j\nabla\phi\cdot\nabla W_{-,j}\) tends to zero by strong \(L^2\) and weak gradient convergence. The result for the complex total is
\[
             (-\Delta+q|x|^{-2}{\bf1}_{B_b}-k^2)u=0 .
\]
This equation extends through zero. The local Hardy inequality, applied after cutoff, gives \(u/|x|\in L^2_{\rm loc}\), and the point has zero \(H^1\) capacity. Smooth tests supported off zero are dense for the local energy norm by the same Hardy inequality.

If \(q_j\to\infty\), fix any \(M>0\). Its subcaps are contained in the lower spikes for large \(j\). For tests \(v_j=\phi u_j\) supported in \(0<r<b\), the same angular computation with fixed strength \(M\) gives \(M\int |x|^{-2}\phi u\) as a limit. The left side of (3) is bounded by \(C_\phi\sqrt M\) using (2) and the uniform field bound independent of \(M\). Let \(M\to\infty\) to find \(u=0\) throughout \(B_b\). Its exterior solves free Helmholtz with zero trace, hence is the hard \(b\)-ball total.

## Comparison with the outer sphere

For the finite \(q\) case the limiting wave equation is radial in its coefficients. In large angular degree \(l\), the interior Dirichlet-to-Neumann number \(\eta_l\) for boundary value one at radius \(b\) is real and at least the free interior number \(\eta_l^0\sim l/b\). This follows by minimizing the radial Dirichlet energy minus \(k^2\) times the mass at fixed trace, with the nonnegative inverse-square contribution. The free angular term \(l(l+n-2)/r^2\) makes this minimization coercive for large \(l\). There is a unique outgoing physical solution for finite \(q\): zero incoming amplitude gives zero exterior by the real energy flux, and each angular radial ODE continues zero Cauchy data inward on every compact subinterval of \(0<r<b\). The weak limit constructed above is thus the physical total.

Write \(j_l(r)=r^{1-n/2}J_{l+n/2-1}(kr)\), with \(h_l\) its outgoing Hankel counterpart, and \(\beta_l^D(a)=-j_l(a)/h_l(a)\). The normalized exterior response has the form \(j_l+\beta_l h_l\). Matching the logarithmic derivative at \(b\) gives
\[
       \left|\frac{\beta_l}{\beta_l^D(b)}\right|
       =\left|\frac{\eta_l-\eta_l^0}{\eta_l-h_l'(b)/h_l(b)}\right|\le1
\]
for all sufficiently large \(l\), since \(\operatorname{Re}(h_l'/h_l)(b)=-(l+n-2)/b+O(1/l)\). For \(q=\infty\) the ratio equals one. Yet \(\left|\beta_l^D(R)/\beta_l^D(b)\right|^{1/(2l)}\to R/b>1\). The prescribed traveling plane wave has a nonzero projection in every degree. These coefficients therefore exclude the \(R\)-sphere's measured column for every limiting strength. [Large-degree radial comparison](radial-coatings-versus-sound-soft-obstacles.md)

For shrinking squeeze widths the outer physical far fields converge to those of the \(R\)-ball on every compact positive frequency band. The inner limits just identified exclude both exact equality and vanishing error on such bands. The zero-frequency chamber bound and the high-frequency free-cap argument for all star-shaped buried solids exclude escaping exact matches. The caps at the outer tips in (1) stay within a fixed ball strictly smaller than \(B_R\) eventually. A contrary sequence with all widths tending to zero now proves the assertions. [Outer convergence and high-frequency cap argument](squeezed-spheres-and-buried-convex-solids.md)

## Unequal lengths and apertures

With a fixed finite upper strength \(Q\), let cell \(i\) have any strength \(q_{ij}\in[0,Q]\) and any length \(L_{ij}\in[0,b]\). In (1) use the corresponding lower and upper apertures and lengths \((L_{ij}-e_j)_+\), \(L_{ij}+e_j\) separately on each cell. On \((0,b)\times S^m\) define the bounded step function
\[
     a_j(r,\omega)=\sum_i q_{ij}{\bf1}_{\{r<L_{ij}\}}{\bf1}_{C_{ij}}(\omega).
\]
Every subsequential weak-* limit \(a\) in \(L^\infty\) gives the physical limiting equation away from zero with potential \(|x|^{-2}a(|x|,x/|x|)\), set to zero beyond \(b\). In particular if the limiting angular distribution of the active capacities is uniform at almost every radius, so \(a=a(r)\), vanishing far-field error to the squeezed sphere is impossible on a compact positive frequency band. The radial high-degree energy comparison holds unchanged for every such profile. Thus the separation also holds when individual spike lengths fluctuate by order one and their apertures vary by cell.

For the calculation, taper the spatial corrector belonging to guard \(i\) over a radial interval of length \(\ell_j\) starting at its individual lower or upper tip. The guards are disjoint. On a fixed compact annulus away from zero, the total angular gradient energy integrated over the individual transition intervals, including the lengths \(2e_j\) between the lower and upper tips, is at most \(C(\ell_j+e_j)\sum_i q_{ij}|C_{ij}|\). The radial derivative energy is at most \(C\ell_j\sum_i q_{ij}|C_{ij}|\) by Poincaré on each guard separately. The energy difference from the aperture perturbations on all untapered interiors is \(O(\delta_j Q)\). For the lower corrector the angular flux sum now runs over precisely the active cells at that radius, up to the length perturbations. The same cellwise trace estimate, summing over this subset with the weights bounded by \(Q\), has error \(O(Q\ell_j)\) after radial integration. The step functions for the perturbed and nominal tip lengths differ in \(L^2(dr\,d\omega)\) by at most \(C Q\sqrt{e_j}\). The right side in (3) is therefore the limit of \(\int |x|^{-2}a_j\phi u_j\), equal to \(\int |x|^{-2}a\phi u\) by weak-* convergence and local strong \(L^2\). The Hardy argument applies again. This proves the equation and the radial separation conclusion. For a general anisotropic limit this calculation gives the equation alone.

For a concrete arrangement take strengths and lengths with a fixed finite list of types. Partition the sphere into patches of diameter tending to zero that are unions of the mesh cells, with the area proportions of the types in each patch converging uniformly to prescribed fractions. For example, first take a fixed coarse Voronoi grid, place the types in the fine cells of each patch to approximate the fractions by area, and then take successively finer coarse grids with the fine mesh chosen sufficiently small. Patching boundary cells to their nearest coarse center keeps the patch diameter small. Integrating a continuous test and replacing its angular argument by any point in each patch proves that \(a_j\) converges weak-* to the radial weighted sum of the active type fractions. The locations of individual types inside each patch can be chosen freely subject to these proportions.
