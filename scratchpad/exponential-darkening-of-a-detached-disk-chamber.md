# Exponential loss of the physical field in a detached disk chamber

Let the connected planar sound-soft Jordan solids \(D,L\) be disjoint and contained in the closed unit disk \(\bar B\). Suppose the exterior total \(U_D\) for one unit-amplitude traveling plane wave vanishes on \(\partial L\). Thus \(D\) and \(D\mathbin{\dot\cup}L\) have equal full complex far fields. Put \(a=j_{1,1}\) and \(\delta=k^2-a^2\). There are absolute \(c,C,\delta_0>0\) such that, whenever \(0<\delta<\delta_0\),
\[
 B_{1-h}\subset L^\circ,\qquad h\le C\sqrt\delta,\qquad
 \|U_D\|_{H^1(L^\circ)}\le C\exp(-c/h)
                    \le C\exp(-c'/\sqrt\delta).
\]
Here \(h=\sup\{1-|x|:x\in B\setminus L^\circ\}\) and the inclusion concerns the open centered subdisk. All constants are independent of direction, curvature, perimeter, and wall separation. Consequently the physical field in any such first-dipole countersequence goes to zero in both quadratures throughout the resonant chamber, including in every fixed interior \(C^m\) norm. These estimates give a necessary condition on a collision.

## A centered subdisk from the third eigenvalue

The following geometric bound by itself requires only that \(L\) be a Jordan solid in \(\bar B\) with \(\lambda_3(L^\circ)\le a^2+\delta\). Extend the first three Dirichlet modes of \(L^\circ\) by zero to \(B\). Intersect their span with the orthogonal complement of the disk ground state. Project this at least two-dimensional subspace to the two-dimensional disk dipole space. The projection is injective because \(b^2=\lambda_4(B)>a^2+\delta\). Lift an orthonormal dipole basis \(g_1,g_2\) to \(f_1,f_2\) in the subspace. Orthogonality in both mass and energy and the gap to \(b^2\) give
\[
 \sum_i\|\nabla(f_i-g_i)\|_2^2\le
     2b^2\delta/(b^2-k^2).
\]
In the purely geometric statement write \(k^2=a^2+\delta\). In the scattering application the chamber has a simple lower ground state and two independent real eigenfunctions at \(k^2\), so this estimate applies. [Disk projection estimate](../Schiffer_Ansh/scratchpad/soft-angular-threshold-margin.md)

Write \(s=\min(h,1/4)\). A path in \(\mathbb R^2\setminus L\) reaches from outside the disk to depth greater than \(s/2\), by exterior connectivity and approximation of a deepest point by exterior points. On that path take a point \(z\) of depth \(s/2\) and follow the path back towards the exterior as far as its first exit from the ball of radius \(s/16\) about \(z\). This produces a compact continuum \(E\) of diameter at least \(s/16\) inside the complement. In the concentric ball of radius \(s/8\) the distance to the disk boundary is comparable to \(s\). At every point of \(E\),
\[
  |(g_1,g_2)|=c_0 |J_1(a|x|)|\ge c_1s
\]
by the simple first Bessel zero. The lifts vanish on the path. For \(e=(f_1-g_1,f_2-g_2)\), a rescaled planar continuum estimate yields
\[
 s^2\le C\int_{B(z,s/8)} (|\nabla e|^2+s^{-2}|e|^2)
      \le C'\int_B |\nabla e|^2.
\]
For the first inequality apply a cutoff equal to one on \(B(z,s/16)\) to \(|e|/s\). In scaled coordinates the continuum projects onto some coordinate axis in an interval of length bounded below. One-dimensional Sobolev embedding on each perpendicular line through that interval, followed by integration, bounds the cutoff function's \(H^1\) norm from below. On an open neighborhood of the continuum the lifts vanish and the dipoles are smooth, so the line estimates apply with the indicated point values. The second inequality uses the disk Hardy inequality for \(H^1_0(B)\) and the depth comparison on the cutoff ball. Equivalently, on the outer half disk one can integrate the one-dimensional Hardy inequality radially from the unit circle. Thus \(s^2\le C\delta\), which for small \(\delta\) gives the asserted \(h\) bound.

## A crosscut of the common obstacle shields an angular sector

Consider any sequence of collisions with \(\delta\to0\). The patch-capacity result for protruding rivals puts true material near every point of the unit circle eventually. In particular, the interior of \(D\) meets small neighborhoods of two antipodal points, while all of \(D\) lies in the collar \(1-h\le r\le1\). [Boundary-patch capacity for the true obstacle, Experiment 2](../Schiffer_Ansh/scratchpad/soft-bare-ball-endpoint-shapes.md)

Join the two points by a simple polygonal path in \(D^\circ\). Its continuous lifted argument ranges over an interval of length greater than \(\pi/2\). On a subpath from the last hit of a chosen angular level to the first hit of a level \(\pi/3\) farther along, the argument stays strictly between the two levels. Reverse the path if needed and rotate each configuration to put these levels at \(0\) and \(\pi/3\). The subpath is a simple crosscut \(\gamma\) of the polar rectangle
\[
       Q=\{1/2<r<3/2,\quad 0<\theta<\pi/3\},
\]
with endpoints on different angular sides. Its closure lies in \(D^\circ\). The inner component of \(Q\setminus\gamma\), denoted by \(Q^-\), contains \(r<1-h\) in the rectangle and stays in \(r\le1\). The outer component stays in \(r\ge1-h\). These inclusions follow by joining points along radial segments to the corresponding circular side when the radius lies outside the entire radial range of the crosscut.

Let \(W\) be the common physical total in the exterior of \(D\cup L\), zero-extended over those solids. Its \(H^1\) norm on a fixed observing disk is bounded uniformly along every such sequence. Indeed the removed set is between the two closed disks of radii \(1-h\) and \(1\) (with inclusion by closure). Hence its zero-extended Dirichlet spaces converge in the sense of Mosco to those for the full disk, by weak closedness on every smaller ball and recovery by smooth exterior tests away from the disk. Localization gives the same result for the outer observation-circle formulation. If the norms diverged, normalize and pass to a homogeneous radiating disk solution, zero by uniqueness. Strong \(L^2\) compactness and the real part of the fixed-circle variational energy identity (or its uniform Gårding inequality) contradict unit norm. This bound uses only the common exterior solution. [Fixed-circle outgoing compactness argument](../Schiffer_Ansh/scratchpad/planar-hausdorff-nonzero.md)

Restrict \(W\) to \(Q^-\) and extend by zero to the rest of \(Q\), calling the result \(W^-\). The crosscut has positive distance from the fluid for each individual configuration, so this restriction is in \(H^1(Q)\). It vanishes outside \(1-h\le r\le1\). For an angular interval \(I\) write \(M(I)=\int_{Q\cap\{\theta\in I\}}|W^-|^2\). An angular cutoff \(\eta\) supported away from the two angular sides gives
\[
 \int_Q |\nabla(\eta W^-)|^2
   = k^2\int_Q |\eta W^-|^2+\int_Q |\nabla\eta|^2|W^-|^2 .
\]
Testing the exterior equation is legitimate because both physical walls are Dirichlet and the restriction across \(\gamma\) is taken through solid material. Radial one-dimensional Poincaré gives \(\int|\eta W^-|^2\le Ch^2\int|\nabla(\eta W^-)|^2\). For nested intervals with angular buffer \(Ah\) we obtain \(M(I_{\rm inner})\le (C/A^2)M(I_{\rm outer})\), after absorbing \(Ck^2h^2\). Choose the absolute \(A\) so the contraction is at most \(1/2\). Iterating a number of times proportional to \(1/h\) shows that \(\|W^-\|_{L^2}\le C e^{-c/h}\) in any fixed closed middle subinterval. Constants may depend on the chosen subinterval. The initial bound is the preceding common-field estimate.

## Transferring the decay to the physical chamber eigenfunctions

Fix a real unit incident phase and let \(w\) be its real projection of \(W\). For any compactly supported nonnegative smooth test \(\chi\) in \(Q\), the real absolute-value inequality gives
\[
  \int_{\partial L\cap Q^-}\chi|\partial_{\nu_L}w|\,ds
       \le \int_Q |w^-|(\Delta+k^2)\chi .
\]
Here the derivative is taken from the common exterior. At regular Dirichlet boundary points extension of \(|w|\) by zero contributes the positive surface measure \(|\partial_\nu w|\,ds\) to its distributional Laplacian. The interior nodal contribution is nonnegative by Kato's inequality. One direct justification integrates \(\sqrt{w^2+\epsilon^2}-\epsilon\) against the test on the fluid and passes to the limit, or applies the interior absolute-value inequality and Green's formula with inward one-sided derivative \(|\partial_\nu w|\) on a smooth zero wall. The crosscut introduces no interface term since it is compactly inside the obstacle. Thus the inner-side chamber conormal has total variation \(O(e^{-c/h})\) on every fixed compact middle-sector patch. This estimate has no inverse power of the clearance between the walls.

For clarity, the inequality with its full boundary coefficient also follows by first taking the distributional equation for the zero extension of \(w^+=\max(w,0)\) from the fluid. In the interior \((\Delta+k^2)w^+\ge0\), and at a regular wall point with nonzero conormal its inward derivative is the positive part of the inward derivative of \(w\). The same holds for \(w^-_{\rm sign}=\max(-w,0)\). Globally the absolute-value distribution is nonnegative, by the regularization above with zero first derivative at zero, followed by zero extension. On open wall patches of nonzero conormal ordinary integration by parts gives the displayed coefficient. At all remaining wall points the requested density is zero. This proves the claimed lower bound as measures.

Let \(t=\|\operatorname{Re}(e^{i\alpha}U_D)\|_{L^2(L^\circ)}\) and let \(v\) be that chamber quadrature divided by \(t\), extended by zero. Traveling-wave independence ensures \(t>0\). For any varying sequence of phases, a subsequence of these unit eigenfunctions converges strongly in \(H^1_0(B)\) to a unit disk dipole \(g\). Indeed every compact smooth test in \(B\) eventually lies inside \(L^\circ\), by the subdisk estimate. Weak \(H^1\) and strong \(L^2\) limits then give a unit Dirichlet eigenfunction at \(a^2\), and convergence of its gradient norm follows from \(\|\nabla v\|_2^2=k^2\). On \(Q\) restrict \(v\) to \(Q^-\) and extend by zero across \(\gamma\). This again gives an \(H^1(Q)\) function, since \(\gamma\) misses \(L\). Its difference from \(v\) is supported in \(1-h\le r\le1\), and tends to zero in \(H^1(Q)\) by the strong convergence. This step allows even an arm of \(L\) lying outside the crosscut.

For each smooth test \(\zeta\) compactly supported in the middle sector, Green's identity on the inner side gives
\[
  \int_{\partial L\cap Q^-}\zeta\,\partial_{\nu_L}v\,ds
    = \int_Q \nabla(v\mathbf 1_{Q^-})\cdot\nabla\zeta
                      -k^2(v\mathbf 1_{Q^-})\zeta
    \longrightarrow \int_{\partial B}\zeta\,\partial_r g\,ds .
\]
Some such test gives a nonzero limit because the conormal of any nonzero disk dipole is a nonzero first angular harmonic. The native field extends analytically through \(\partial L\), so its chamber-side and exterior-side derivatives in the same normal direction agree exactly. The last display therefore gives a positive lower bound times \(t\) on the physical conormal tested there, whereas the absolute-value estimate above gives \(C_\zeta e^{-c/h}\). The exponential constant can be fixed in advance by using tests supported in, for example, the middle third of the angle interval. Subsequence compactness makes the multiplicative bound uniform over shapes and phases: any sequence with unbounded \(t e^{c/h}\) would have the just-excluded dipole subsequence. The two ordinary real quadratures give the complex \(L^2\) estimate. Their Dirichlet eigenfunction identities give the \(H^1\) estimate, and interior Helmholtz estimates on fixed subdisks give the \(C^m\) assertion.

Unit normalization of a chamber eigenfunction and unit normalization of the incident wave are different here. The estimate permits an arbitrarily weakly excited pair of chamber modes. A lower bound on that excitation, or another argument handling such weak coupling, would be needed to conclude uniqueness by this route.

## Width of an angular opening

Let \(g\) be the supremum of the widths in radians of open angular intervals whose rays all miss \(D\). Use \(g=0\) if the radial projection of \(D\) covers the circle. The same collisions satisfy
\[
                  g\le C\frac{h}{\log(1/h)} .
\]
In particular \(d_H(D,\partial B)\le h+C h/\log(1/h)\). The latter follows by taking a radial direction in the projection nearest to any specified angle and using \(1-h\le |x|\le1\) on \(D\). The angular estimate applies to a straight opening through the whole collar.

To obtain a lower bound just outside the rim, fix sufficiently small absolute \(\eta>0\). The total \(W\) is uniformly bounded on \(r=1+\eta\) by the common-field compactness and interior estimates. Its zero-extended modulus is a weak subsolution of \((-\Delta-k^2)|W|\le0\) through both smooth zero walls. In \(1-h<r<1+\eta\), set \(s=r-1+h\) and \(F=s-3s^2\). For small \(h,\eta\), it is nonnegative, vanishes at the inner circle and satisfies
\[
 (-\Delta-k^2)F=6-(1-6s)/r-k^2(s-3s^2)>0 .
\]
A fixed multiple dominates the modulus on the outer circle. The annulus has first Dirichlet eigenvalue greater than \(k^2\) by radial Poincaré, so weak comparison gives \(|W|\le C F\) throughout and \(\sup_{r=1}|W|\le Ch\).

Let \(U_B\) be the full disk total at this same \(k\) and direction. The outgoing exterior solution \(W-U_B\) has boundary values \(W\) on the unit circle and hence is \(O(h)\) at the fixed outer circle \(r=1+\eta\). For example, the Fourier multiplier from one circle to the other is \(H_n^{(1)}(k(1+\eta))/H_n^{(1)}(k)\); at fixed \(\eta\) the multipliers have a uniformly summable geometric bound for \(k\) in this compact interval. The two circle bounds then give \(|W-U_B|\le C_0h\) throughout \(1\le r\le1+\eta\), by the same weak comparison applied to the modulus. One may use the positive supersolution \(1-M(r-1)^2\), with fixed \(2M>\sup k^2\) and \(\eta\) small. [Exterior circle evaluation and bounds](../Schiffer_Ansh/scratchpad/soft-angular-threshold-margin.md)

The disk calculation bounds its complex conormal away from zero on the **entire** circle at \(a\), so the bound persists for all sufficiently close \(k\), uniformly over directions by rotation. The disk solution has a uniform second radial derivative bound on this closed collar. Taylor expansion and the preceding \(C_0h\) estimate consequently give absolute \(A,c_0>0\) such that, for every unit vector \(p\),
\[
             |U_D((1+Ah)p)|=|W((1+Ah)p)|\ge c_0 h .
\]
Choose \(A\) large enough that the linear disk term exceeds \(2C_0h\), then take \(h\) small for the quadratic Taylor remainder. [Interval certificate of nonvanishing](../Schiffer_Ansh/scratchpad/disk_projective_flux_variation.py)

Take the middle direction \(p\) of any missed angular interval of width \(g'>0\), shortening it to at most one radian if needed. Put \(r=\min(g',h)/128\). Every disk of radius \(8r\) centered on the radial segment from \((1-2h)p\) to \((1+Ah)p\) is free of \(D\) for small \(h\), by the angular clearance. The initial disk also lies inside \(L^\circ\). Cover the segment by \(N+1\) centers starting and ending at the given points, a distance at most \(r\) between neighbors, with \(N\le C(1+h/r)\). The native field solves free Helmholtz across any part of \(\partial L\) these disks meet. Its local \(L^2\) norm in a fixed observation disk is uniformly bounded by the common exterior estimate and the chamber estimate already proved.

For explicit propagation, \(V(x,z)=e^{kz}U_D(x)\) is harmonic on each lifted ball in three real dimensions. On its radius-\(4r\) balls, \(\sup |V|\le C/r\) from the two-dimensional local Helmholtz \(L^2\)-to-supremum estimate on the free radius-\(8r\) disks. On the first radius-\(r\) ball the same bound acquires the factor \(e^{-c/h}\) from the chamber estimate. For complex harmonic functions the concentric three-ball inequality and interior supremum bound give, with a universal \(0<\beta<1\),
\[
 \sup_{B_{2r}}|V|\le C(\sup_{B_r}|V|)^\beta
                            (\sup_{B_{4r}}|V|)^{1-\beta}.
\]
Indeed the volume-normalized squared \(L^2\) means are log-convex in log radius by the harmonic homogeneous expansion. Apply this at radii \(r,3r,4r\) and pass from the radius-\(3r\) mean to the radius-\(2r\) supremum. Iterating the fixed-ratio inequality on the chain gives
\[
 |U_D((1+Ah)p)|\le (C'/r)\exp[-(c'/h)\exp(-C'h/r)] .
\]
Constants from the one-step inequality have a bounded geometric product. If \(g'\ge M h/\log(1/h)\), where \(M\) is a sufficiently large absolute constant, then \(r^{-1}=O(\log(1/h)/h)\) and the inner exponential is at least a constant times \(h^{1/2}\). The upper bound is then \(o(h)\), contradicting the exterior lower bound. Taking the supremum gives the claimed width estimate.

The [detached-component exclusion](strict-disk-enclosure-gap-against-detached-additions.md) now rules out this last configuration throughout a universal positive margin above the first disk dipole.
