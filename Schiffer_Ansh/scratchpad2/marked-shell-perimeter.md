# How much rival wall a sealed planar chamber requires

Let \(W\) be a filled smooth planar Jordan sound-soft obstacle and \(K\Subset W^\circ\) an admissible sound-soft rival with the same full complex far field for one incident plane of frequency \(k>0\). Let \(N\) be the number of connected components of \(K\). Write \(P\) for the total wall length of \(K\), \(P_W\) for the wall length of \(W\), and \(j=j_{0,1}\). Suppose

\[
                       \sup_{p\in\partial W}\operatorname{dist}(p,K)\le e .
\]

The [prescribed-pole construction, §5](pole-marks-support.md) supplies this hypothesis for every strictly buried rival of a suitably marked analytic true obstacle. A boundary \(\delta\)-net on the original wall gives \(e=\delta+Ch+d_H(\partial W,\partial W_0)\). Choose the finite net before \(h\). The following estimates also apply whenever the same geometric hypothesis is available by other means.

There is a frequency-independent conclusion. For any \(0<r<\operatorname{reach}(\partial W)\), the outer strip of \(W\) alone gives
\[
                  rP_W+\pi r^2\le (r+e)P+N\pi(r+e)^2.                 \tag{0}
\]
Indeed the strip is contained in \(K_{r+e}\setminus K\) by the boundary-distance hypothesis, and the parallel-area inequality proved below applies. Given a fixed component cap and a fixed positive length deficit \(P_{W_0}-P\ge\eta\), a sufficiently fine marked analytic perturbation excludes every such contained rival at **all positive frequencies and all directions**. For example put \(r=\sqrt{e\ell}\) for any fixed reference length \(\ell>0\), then divide (0) by \(r\) and let \(e\to0\) while \(P_W\to P_{W_0}\). The reference length here is the whole boundary length \(P_{W_0}\) in the deficit, including all concave bays.

## 1. The finite-mesh perimeter and component estimates

Put \(\Omega=W^\circ\setminus K\), \(A=|\Omega|\). This shell is connected. Paths from its points to infinity in the connected open exterior of \(K\) can be joined through the free inner collar of the Jordan wall. The physical total for \(K\) equals the true total in the exterior of \(W\) by Rellich uniqueness, and hence vanishes on \(\partial W\). Its two real quadratures give independent Dirichlet eigenfunctions on \(\Omega\) at \(k^2\). A constant real linear dependence on the open shell would extend to the exterior of \(K\) and contradict the traveling plane at infinity. A sign-changing eigenfunction therefore provides two disjoint nodal domains. More generally, take \(q\) equal to any certified lower bound on the number of nodal domains of one real quadrature, always allowing \(q=2\). Each such domain costs area at least \(\pi j^2/k^2\) by Faber–Krahn. If the outer conormal of one real quadrature alternates strictly on \(2m\) wall arcs, the planar noncrossing partition of signs gives \(q\ge m+1\): join the terminals of each sign domain by a disjoint tree in the closed Jordan disk. The forest with \(B\) represented domains cuts the disk into \(2m-B+1\) regions. Every region has a positive even number of the \(2m\) cyclic boundary intervals because passing between consecutive terminals flips sign and each tree has only one sign. Thus \(B\ge m+1\). Inner holes do not obstruct the forest.

Define \(B=P_W+2\pi j\sqrt q/k\). For any \(0<r<\min\{\operatorname{reach}(\partial W),\sqrt{A/\pi}\}\),

\[
                  B\le (1+e/r)P+N\pi(r+e)^2/r.                         \tag{1}
\]

Indeed the exterior width-\(r\) strip of \(W\) lies in \(K_{r+e}\setminus K\), where \(K_s\) is the closed Euclidean \(s\)-offset. Its area is \(rP_W+\pi r^2\) by the regular outer normal coordinates and the total turning \(2\pi\). The inner width-\(r\) strip of \(\Omega\) also lies in \(K_{r+e}\setminus K\), since its nearest boundary lies in \(K\) or on \(\partial W\). The two strips are disjoint. Set \(a(t)=|\{x\in\Omega:\operatorname{dist}(x,\partial\Omega)>t\}|\). Distance coarea and planar isoperimetry give \(-a'(t)\ge2\sqrt{\pi a(t)}\) for almost every \(t\) before extinction. Hence the inner strip has area at least \(2r\sqrt{\pi A}-\pi r^2\). This remains true if the erosion is already empty at \(r\) under the stated upper bound on \(r\). Finally \(|K_s|-|K|\le sP+N\pi s^2\). This follows from the planar Szőkefalvi-Nagy concavity of \(|K_s|-N\pi s^2\) and the right derivative \(P\) at zero for smooth compact solids. Adding both strips and using \(A\ge q\pi j^2/k^2\) proves (1). [Parallel-volume theorem as stated by Stachó, p. 365](https://www.math.u-szeged.hu/~stacho/HTM2/PUB/acta76.pdf)

There is an explicit inverse estimate when \(\Delta=B-P>0\). If

\[
                 r_*=\sqrt{e^2+\frac{Pe}{N\pi}}
                   <\min\{\operatorname{reach}(\partial W),j\sqrt q/k\},
\]

insert \(r_*\) in (1). With \(t=N\pi e\) its right-hand side minus \(P\) equals \(2t+2\sqrt{t(P+t)}\). If \(2t\ge\Delta\), then \(t\ge\Delta^2/(4B)\) immediately. Otherwise subtract \(2t\) and square to obtain the same bound. Consequently

\[
                       N\ \ge\ \frac{(B-P)^2}{4\pi e B}.              \tag{2}
\]

For a uniform upper wall-length bound, compact upper frequency, and positive lower outer reach, the displayed condition on \(r_*\) holds on every sufficiently fine mesh, even if \(N\) grows. The perturbed true boundaries can converge in \(C^2\) to a fixed smooth embedded Jordan boundary and then have a common positive lower reach. Every fixed \(N\) and every \(\eta>0\) therefore admit analytic perturbations excluding all buried \(N\)-component rivals with
\[
       P\le P_{W_0}+2\pi j\sqrt2/k_{\max}-\eta
\]
at every individual \(0<k\le k_{\max}\) and direction. One can keep the actual \(q\) when stronger measured sign counts are known. The wall shapes and locations of the rival pieces are unrestricted within the true solid.

## 2. A stronger length cost for one or more limiting pockets

For \(m=2,3\) let \(b_m=\min_C P(C)\sqrt{\lambda_m(C^\circ)}\) over planar compact convex bodies of positive area. Fixing perimeter one and translating gives Hausdorff compactness. A sequence with bounded eigenvalues cannot collapse to a segment by Faber–Krahn, and on nondegenerate convex limits inclusions between slightly contracted and expanded homothetic copies give eigenvalue continuity. Thus the minima exist. They satisfy
\[
          2\pi\sqrt2\,j < b_2 < b_3 \le 2\pi j_{1,1}
                       < 4\pi j.                                     \tag{3}
\]
For the first strict inequality combine Krahn–Szegő with isoperimetry. At equality the convex minimizer would be a disk, whose second eigenvalue gives \(P\sqrt{\lambda_2}=2\pi j_{1,1}>2\pi\sqrt2\,j\). If \(b_2=b_3\), a convex \(b_3\)-minimizer would minimize \(\lambda_2\) at fixed perimeter with \(\lambda_2=\lambda_3\). The planar second-eigenvalue minimizer has simple second eigenvalue. Its variations need not preserve convexity: any sufficiently small smooth deformation of the convex optimizer stays connected, and its convex hull can only decrease both perimeter and \(\lambda_2\), by the slicing argument below. Testing the disk gives the upper bound. [Bucur, Buttazzo and Henrot, §2 and Lemma 2.1](https://cvgmt.sns.it/media/doc/paper/1398/BBH.pdf)

Along any sequence of pole-marked meshes with \(e_j\to0\), \(C^2\)-convergent true walls, uniformly bounded \(N_j\), and \(k_j\to k_*>0\), every sequence of exact buried rivals satisfies

\[
                \liminf_j P(K_j)\ \ge\ P_{W_0}+\frac{b_3}{k_*}.        \tag{4}
\]

It suffices to take a convergent-perimeter subsequence with bounded lengths. Extract a Hausdorff limit \(L\) of \(K_j\). The marks give \(\partial W_0\subset L\subset W_0\). The Dirichlet forms of the shell converge by planar Mosco compactness under the uniform complement-component bound, so the open set \(\Omega_*=W_0^\circ\setminus L\) satisfies \(\lambda_3(\Omega_*)\le k_*^2\). Indeed each original connected shell had a simple ground eigenfunction strictly below the two physical eigenfunctions. Three orthonormal modes retain their norms by compact embedding after zero extension. This count initially refers to the direct sum of all open pockets. [Proof of the shell compactness step](analytic-host-buried-competitors.md)

For each \(r>0\), the parallel-area inequality from §1 and Hausdorff convergence give
\[
 |L_r|-|L|\le r\liminf_jP(K_j)+(\sup_jN_j)\pi r^2.
\]
To see this, use \(L_r\subset (K_j)_{r+d_H(K_j,L)}\) and \(\limsup |K_j|\le |L|\). Now \(L_r\setminus L\) contains the outer \(r\)-strip of \(W_0\) and the inner \(r\)-strips of its disjoint open pockets \(\Omega_i\). Every pocket boundary belongs to \(L\). For each pocket the inner strip area divided by \(r\) has lower limit at least its De Giorgi perimeter \(P(\Omega_i)\), by coarea and lower semicontinuity of perimeter on the increasing interior erosions. Summing first over finite lists and letting \(r\downarrow0\) yields
\[
                      \liminf_jP(K_j)\ge P_{W_0}+\sum_i P(\Omega_i).
\]
This counts both sides of any common zero-width divider.

The convex hull \(C_i\) of the closure of an open connected pocket satisfies \(P(C_i)\le P(\Omega_i)\). Indeed its projection in each direction has the same length as the projection of \(\Omega_i\), an interval. Almost every nonempty perpendicular slice is a nonempty bounded open set and its one-dimensional variation is at least two. Integrating the directional perimeter and applying the convex Cauchy perimeter formula gives the comparison, including for pockets with irregular boundary. Any pocket carrying three Dirichlet modes at or below \(k_*^2\) therefore costs at least \(b_3/k_*\) by domain monotonicity. Otherwise at least two pockets carry a mode apiece. Each costs at least \(2\pi j/k_*\) by Faber–Krahn and isoperimetry. Equation (3) proves (4) in both cases.

## 3. A total-curvature obstruction for a single buried wall

There is an alternative geometric test requiring no perimeter budget. Let \(K\) have one smooth Jordan wall with total absolute curvature \(T=\int_{\partial K}|\kappa|\,ds\). If \(T\le4\pi-\tau\) for some \(\tau>0\), every point \(x\in W^\circ\setminus K\) has
\[
             \operatorname{dist}(x,\partial W)\le s=e\,\csc(\tau/4).        \tag{5}
\]
Indeed a continuous real lift of \(\arg(y-x)\) exists on the Jordan disk \(K\). Its maximum and minimum occur on the boundary since its gradient is nonzero. Write \(\gamma(s)\) for an arclength parametrization of the wall. For almost every unoriented line direction \(\theta\) through \(x\), the signed normal projection \(s\mapsto (\gamma(s)-x)\cdot(-\sin\theta,\cos\theta)\) has only transverse zeros and its critical points are finite and nondegenerate. The number of its zeros is at most its number of critical points by the periodic Rolle theorem, including the case of no zeros. Integrating in \(\theta\in[0,\pi)\) and using the one-dimensional area formula, the integral of the first count is the total variation of the argument on the wall. The integral of the second count is \(T\), since a critical point is a wall tangent parallel to the test line. A continuous periodic real function has twice its oscillation at most its total variation. Thus all bearings of \(K\) occupy a closed arc of angular length at most \(T/2\), leaving an open sector of width at least \(\tau/2\).

Take its central ray from \(x\) and its first exit point \(p\) on \(\partial W\). Every \(y\in K\) differs in bearing by at least \(\tau/4\), hence \(|y-p|\ge|x-p|\sin(\tau/4)\), by projection onto the ray through \(y-x\) when that projection is nonnegative, and by \(|y-p|\ge|x-p|\) otherwise. Here \(T\ge2\pi\) implies \(\tau/4\le\pi/2\). Since \(\operatorname{dist}(p,K)\le e\), we have \(|x-p|\le s\), proving (5). Thus \(K\) contains all true points at distance greater than \(s\) from the true wall. The same conclusion holds for any number of components whenever each shell point admits a sector of free bearings with width at least \(\tau/2\).

For \(s<\operatorname{reach}(\partial W)\) and \(Cs<1\), where \(C=\max|\kappa_W|\), the matching frequency must obey
\[
                         k^2\ge\frac{\pi^2}{s^2}
                               -\frac{C^2}{4(1-Cs)^2}.                \tag{6}
\]
Indeed the open shell lies in the inner collar of width \(s\). For the strict inclusion one can first use width \(s+\epsilon\), then let \(\epsilon\downarrow0\). In inward normal coordinates \(z=p-t\nu(p)\) the Jacobian is \(J=1-\kappa_W(p)t\). For a compactly supported Dirichlet test function put \(v=\sqrt J\,u\). At each \(p\), integration by parts gives
\(\int J|u_t|^2=\int (|v_t|^2-\kappa_W(p)^2|v|^2/(4J^2))\).
The tangential energy is nonnegative. One-dimensional Dirichlet Poincaré at both ends of the interval and integration over \(p\) prove (6). Thus for each upper frequency and each \(\tau>0\), sufficiently fine analytic marking excludes all connected rivals with \(T\le4\pi-\tau\).

This includes smooth nonstar-shaped walls. Take a thin closed tube of radius \(h\) about a circular arc of radius \(R\) and angle \(2a<\pi\), with semicircular tips. Its wall has absolute turning \(2\pi+4a<4\pi\). A center seeing its material would have to obey the inward halfplane conditions at the two points on the inner radius \(R-h\) at angles \(\pm a'\), where \(0<a'<a\). Hence its coordinate towards the midpoint of the arc would be at least \((R-h)/\cos a'\), while the maximum of that coordinate on the tube is \(R+h\). Sufficiently thin tubes violate this condition with a strict margin. The joins of the circular segments are \(C^1\); smoothing the tangent angle locally (or using a symmetric mollification of the periodic regular parametrization) gives smooth embedded walls with absolute turning arbitrarily close to \(2\pi+4a\) and preserves the strict nonstar conditions. The smooth wall retains a genuinely concave circular subarc and hence cannot be a finite union of convex pieces.

**What worked.** The two measured phases require enough fluid area to support independent standing modes. A dense set of compulsory material marks makes both the inside strip of that fluid and the outside strip of the true body charge the same rival parallel area. This adds their length costs and gives the explicit alternative (2) for an arbitrary number of components. The independent turning estimate controls the angle of an unobstructed ray even when the wall's perimeter is unknown.

**What remains.** An unrestricted connected rival can have arbitrarily large perimeter. The inequalities give no contradiction for such a wall. A single limiting pocket can carry the whole spectral multiplicity. Formula (4) raises the minimum length it consumes, without assuming multiple pocket openings or assigning a pressure phase to an individual opening.
