# Finite path and eigenvalue certificates for porous sound-soft obstacles

Fix one real \(k>0\) and unit plane-wave incidence in \(\mathbb R^n\), \(n\ge2\). Let \(A\) be the true bounded soft solid with connected exterior and standard one-sided \(C^2\) walls. The comparison obstacles have the same admissibility and soft boundary condition. The volume and cell criteria below use no regularity bounds for a rival. All physical fields and frequencies in the fixed-wave test are deterministic.

## Experiment 1. A finite protected part of the exterior plus one spectral calculation

Choose a ball \(B_R\) beyond which the far seed is nonzero, and a finite union \(T\) of compact positive-volume sets, balls or tubes in \(E_A\cap B_R\), each connected to that seed by a compact path of nonzero physical total field \(U_A\). Paths can be included in \(T\). Every matching soft competitor misses \(T\): the first contact along such a nonzero path would be an accessible soft wall with zero trace, because the common field agrees up to that contact from the far side. More generally, the whole of \(T\) is in the common exterior reached from infinity.

Form \(F=B_R\setminus(\bar A\cup T)\). If \(\lambda_3(F_i)>k^2\) for each connected component of \(F\), **every matching rival is contained in \(\bar A\)**. Indeed a protruding rival supplies a bounded connected hidden open component \(C\) on the true exterior side, disjoint from the reached common exterior. The true field vanishes on its whole boundary by the two soft conditions and continuity from the common exterior. Both nonzero real quadratures belong to \(H^1_0(C)\) by positive/negative level truncation, including irregular boundaries. Unique continuation to the traveling incident field makes the quadratures independent on every open set. There is a strictly lower first Dirichlet eigenvalue by simplicity on this connected component. Its normalized ground state and the two phases are a three-dimensional subspace of Rayleigh quotient at most \(k^2\). Their zero extensions into the appropriate \(F_i\) contradict the test. A lower bound \(\lambda_1(F_i)\ge k^2\) also suffices by the strict ground-state inequality.

Once containment holds, a proper buried rival supplies the analogous hidden component inside one filled component \(A_j\), now using the field of the rival. Thus \(\lambda_3(A_j)>k^2\) for every \(j\) finishes uniqueness. Small individual diameter, small total volume, or the weaker sufficient small individual component volume follow by Dirichlet monotonicity or Faber–Krahn. This includes arbitrarily many separated sites. To implement the index test one may relax matching traces across a finite decomposition of \(F_i\), putting natural Neumann conditions on new cuts and Dirichlet on true zero sets. An upper count of two eigenvalues at or below \(k^2\) across the resulting pieces proves the test. It is a sufficient condition: an unprotected component with more low eigenvalues need not contain a rival.

## Experiment 2. An explicit elementary lower eigenvalue bound

Choose finitely many disjoint cubes \(Q\) of side \(h_Q\) in the search ball, and let \(\theta_Q=|Q\cap(\bar A\cup T)|/|Q|>0\). For a Dirichlet trial \(v\) on \(F\), extended by zero, Cauchy–Schwarz on the complement of the pinned set gives \(|Q||v_Q|^2\le(1-\theta_Q)\int_Q |v|^2\). The Neumann Poincaré constant on the cube is \(h_Q^2/\pi^2\). Therefore

\[
 \int_Q |v|^2\le L_Q\int_Q|\nabla v|^2,\qquad L_Q=h_Q^2/(\pi^2\theta_Q).
\]

A single ball of radius \(r_Q\) in the cube gives a better capacity-scale bound. Let \(b_Q\) be the largest distance from its center to a cube corner. Along each ray from the grain center the cube ends at some \(b\le b_Q\). Weighted Cauchy–Schwarz between \(r_Q\) and \(t\) bounds \(|v(t)|^2\) by \(\int_{r_Q}^t\rho^{1-n}d\rho\) times the radial energy along that ray. Integrating \(t^{n-1}dt\) and then over directions gives the alternative constants

\[
 L_Q=\frac{b_Q^n}{n(n-2)r_Q^{n-2}}\quad(n\ge3),\qquad
 L_Q=\frac{b_Q^2}2\log\frac{b_Q}{r_Q}-\frac{b_Q^2-r_Q^2}4\quad(n=2).
\]

Let \(L=\max L_Q\), choosing the best valid bound per cube. Let \(E=F\setminus\bigcup Q\) have volume at most \(V\), and set \(a=(V/\omega_n)^{1/n}\). Then

\[
 \lambda_1(F)\ge [L+C_n(R,V)]^{-1},\quad
 C_n=\frac{a^2}{2(n-2)}\ (n\ge3),\qquad
 C_2=\frac{a^2}{2}\left(\log\frac{2R}{a}+\frac12\right).
\]

At \(V=0\) take \(C_n=0\). For the proof sum the cube bounds. The norm squared of restriction \(H^1_0(B_R)\to L^2(E)\), with the Dirichlet energy norm, is the operator norm of the positive Dirichlet Green kernel compressed to \(E\). Its Schur bound is the largest integral of this kernel over \(E\) at one receiver. For \(n\ge3\) dominate by the Newton kernel \(|x-y|^{2-n}/[(n-2)|S^{n-1}|]\); among sets of volume \(V\) its integral is largest on a ball of radius \(a\) about the receiver, giving the constant. For \(n=2\) the disk Green kernel is bounded by \((2\pi)^{-1}\log(2R/|x-y|)\), as follows from the image-point formula. The same radial integration gives the displayed value. No zero trace is required at the interface between the covered cubes and \(E\).

In particular \(k^2(L+C_n)\le1\) rules out every protruding candidate. Cubes with a grain volume fraction \(\gtrsim h\) give \(L=O(h)\). The weaker capacity conditions \(h^n/r_h^{n-2}\to0\) in \(n\ge3\) or \(h^2\log(h/r_h)\to0\) in \(n=2\) already give \(L\to0\). Even a fixed small upper value of \(L\) can pass the finite test if the exterior paths are established independently.

## Experiment 3. Bound the physical change on prescribed reference paths

Suppose initially \(A\subset D\Subset B_R\), where the reference \(D\) is a fixed smooth solid. Write \(U\) for the zero extension of \(U_A\) to \(A\), \(M=\|U\|_{H^1(B_R)}\), and \(X=\|U\|_{L^2(B_R)}\). Use grain cubes contained in \(D\). Choose a smooth cutoff \(\chi=1\) on \(\bar D\), compactly supported in \(B_R\), and let \(V_D=|D\setminus\cup Q|\). The same cube and Green bounds applied to \(U\) and \(\chi U\) yield

\[
 \|U\|_{L^2(D)}\le\epsilon M,\qquad
 \epsilon^2=L+C_n(R,V_D)(\|\chi\|_\infty+\|\nabla\chi\|_\infty)^2.
\]

Take a smooth or Lipschitz field \(Z\) on \(D\) with \(Z\cdot\nu=1\) on its boundary, constructed by cutting off the tubular unit normal. Applying the divergence theorem to \(Z|U|^2\) gives \(\|U\|_{L^2(\partial D)}\le\tau M\), \(\tau^2=\|\operatorname{div}Z\|_\infty\epsilon^2+2\|Z\|_\infty\epsilon\).

The reference exterior Dirichlet solution operator \(P_D\) maps wall data in \(L^2(\partial D)\) to outgoing solutions in \(L^2(B_R\setminus D)\) with norm \(C_P\), and to \(C(T)\) with norm \(C_T\) on every compact exterior path set at positive clearance. The volume bound follows, for example, by solving the adjoint exterior inhomogeneous problem for \(L^2\) sources supported in the measurement ball; local boundary \(H^2\) estimates bound the normal trace in \(L^2\). The compact-path norm is bounded explicitly by the largest \(L^2(\partial D)\) norm of the Dirichlet Green conormal for a point on \(T\). Both operators refer only to the fixed reference. The scattered difference outside \(D\) is \(P_D(U|_{\partial D})\). Consequently \(X\le\|U_D\|_{L^2(B_R\setminus D)}+(\epsilon+C_P\tau)M\).

Let \(T_R\) denote the outgoing DtN operator of the round truncation sphere and put \(g=\partial_\nu I-T_R I\). Its real quadratic part is nonpositive: the log derivative of the modulus of every outgoing spherical/cylindrical radial mode is negative by Nicholson's positive integral for the squared Hankel modulus and the decreasing modified Bessel function \(K_0\). The real variational identity and \(R\int_{\partial B_R}|U|^2=n\int_{B_R}|U|^2+2\Re\int_{B_R}\bar U x\cdot\nabla U\) then give \(M^2\le (1+k^2)X^2+bM\), \(b=\sqrt{1+n/R}\|g\|_{L^2(\partial B_R)}\). In particular \(M\le b+\gamma X\), \(\gamma=\sqrt{1+k^2}\). Combining the estimates gives the a priori certificate

\[
 M\le M_*:=\frac{b+\gamma\|U_D\|_{L^2(B_R\setminus D)}}{1-\gamma(\epsilon+C_P\tau)},\qquad
 \sup_T|U_A-U_D|\le C_T\tau M_*
\]

whenever the denominator is positive. Thus \(C_T\tau M_*<\min_T|U_D|\) suffices to protect that finite set of paths and balls. Constants involving the reference Poisson operator and the reference field must be estimated for the particular reference; all remaining constants above are explicit. An alternative direct test is to verify positivity of the actual measured \(U_A\) on the finite tubes, avoiding a reference Poisson bound. [Nicholson's integral](https://dlmf.nist.gov/10.9.E30)

The path sets must be attached to a genuine common far seed. For uniform estimates in a family, the above control of the physical trace on the fixed wall gives the far scattered difference uniformly outside a sufficiently large sphere by the fixed reference Poisson kernel (decaying like \(|x|^{-(n-1)/2}\) uniformly over compact positive frequency bands). Enlarge the original \(B_R\) if necessary. Slightly protruding grains are covered by applying the same estimates to a smooth outer guard \(D^+\supset A\). If its difference from \(D\) is small, include the uncovered collar volume in \(V_D\). One can use a fixed sufficiently close parallel guard first, then refine the grains; equivalently use a smoothly convergent family of guards whose reference operator norms are uniformly bounded. In the latter case use the reference field of the guard on the paths; continuity in the smooth guard deformation returns the original path margin.

## Experiment 4. Actual identifiable arrays and connected porous solids

Assume the nonzero exterior component of \(U_D\) reachable from infinity covers almost every point of \(E_D\). In a fixed enclosing ball choose a compact subset of this open component leaving as little exterior volume as desired. Cover it by finitely many closed balls in the component and join their centers to the far seed by compact paths in it. Thicken these paths slightly inside the nonzero component to obtain a fixed finite \(T\) of positive minimum amplitude. No path crosses a wall or a critical zero. For all sufficiently fine grain arrays with \(L\to0\) as above and an uncovered interior boundary strip of volume tending to zero, Experiment 3 protects these same paths. Experiment 2, with omitted exterior volume first chosen small and then the mesh refined, proves \(\lambda_1(F)>k^2\). This establishes containment of all competitors. If each true component has \(\lambda_3(A_j)>k^2\), equality follows from Experiment 1.

A connected version keeps the material volume tending to zero while the diameter can approach that of any connected reference. For example in three dimensions take centered balls of radius \(r_h=h^2\) in all compactly interior mesh cells. The local Poincaré constant is at most \((\sqrt3/8)h\), yet their total volume is \(O(h^3)\). In general dimensions choose \(1<\alpha<n/(n-2)\) and \(r_h=h^\alpha\) for \(n\ge3\), or any fixed \(\alpha>1\) for \(n=2\). Join the grains by a smoothly embedded finite tree of very thin tubes inside the connected reference, keeping all designated balls. This can be done by successively joining distinct components by interior arcs disjoint from the existing filled components except at the chosen ends, using that a finite union of disjoint closed balls compactly inside a connected domain does not disconnect its ambient fluid. A regular neighborhood of a finite tree of balls joined by tubes is a single topological ball. Choose smoothing that keeps the balls and adds arbitrarily little volume per mesh. The connected obstacle still has volume tending to zero, hence Dirichlet ground eigenvalue tending to infinity by Faber–Krahn. The result produces ordinary smooth connected true obstacles of large diameter and one-wave uniqueness against all soft competitors. By using a full inner mesh and taking the tubes inside the reference, their filled sets converge in Hausdorff distance to the reference.

When reference accessibility holds for every wave on a compact positive frequency band and the incidence sphere, each finite protected cover and its strict nonvanishing margin persist on a parameter neighborhood. A finite subcover, the maximal frequency, and uniform fixed-geometry Poisson bounds give one sufficient mesh threshold for the whole parameter family. The [previous deterministic density theorem](all-waves-soft.md) supplies such accessible references arbitrarily close to any prescribed smooth shape; approximation and a diagonal choice therefore give vanishing-volume, ball-like true solids near any connected target in Hausdorff distance, with physical far columns converging uniformly on the prescribed band and with each individual wave identifying each sufficiently fine constructed solid. The target itself need not have the accessibility property for this last approximation statement.

## Experiment 5. What breaks at the opposite capacity scaling?

On a compact inner part of \(D\) put one centered grain in each \(h\)-cell and use its capacitary cutoff \(\eta_Q\), one on \(B_{r_h}\), zero outside \(B_{h/2}\), harmonic on the intervening annulus. Write \(\eta_h=\sum\eta_Q\), with disjoint interiors of the cutoff supports. The exact radial energy is \((n-2)|S^{n-1}|/(r_h^{2-n}-(h/2)^{2-n})\) in \(n\ge3\), and \(2\pi/\log((h/2)/r_h)\) in \(n=2\). Suppose \(r_h/h\to0\). If \(h^{-n}r_h^{n-2}=O(1)\) or \([h^2\log(h/r_h)]^{-1}=O(1)\), respectively, the total cutoff energy stays bounded. Poincaré on each small cutoff ball gives \(\|\eta_h\|_2=O(h)\). For any fixed nonzero smooth function \(f\) supported in that interior part, \(f(1-\eta_h)\) is an admissible zero-on-grains sequence with bounded energy and nonvanishing interior \(L^2\) limit \(f\). Thus bounded energy cannot force interior disappearance at the critical scaling without additional information. If these capacity densities tend to zero, the same cutoffs tend strongly to zero in \(H^1\), showing directly that the densely placed grains can impose asymptotically negligible Dirichlet constraints. This supplies a counterexample to any geometric conclusion based only on one point or an arbitrarily small grain per cell.

**What worked.** Finite protected paths reduce global competitor containment to a third Dirichlet eigenvalue. An explicit cell bound at the capacity scale and a Green estimate for the small uncovered volume provide verifiable sufficient constants. The same constants and the fixed reference's exterior Poisson operator control the physical field on the protected paths before an unknown rival is considered.

**What failed.** A curve of zero thickness alone can leave most of the exterior unprotected. Low material volume alone need not force the physical field to vanish inside the reference. Both the local anchoring and a sufficiently large protected part of the exterior are needed for this certificate. The method does not determine arbitrary fixed accessible reference shapes solely from this approximation.
