# Angular pressure transport across a nearly spherical buried shell

Work in three dimensions. Rescale an outer enclosing sphere to radius one. Let \(B_{1-\eta}\subset W\subset B_1\) be a smooth sound-soft host with connected boundary and exterior. Fix any single incident traveling plane of unit amplitude. Suppose a strictly buried smooth rival \(K\Subset W\), with connected exterior, gives the same full complex far field. Write \(C=W\setminus K\), \(U_K\) for its physical total field, \(\kappa=j_{3/2,1}=4.493409\ldots\) for the first zero of spherical \(j_1\), and \(\Delta=k^2-\kappa^2\). The bounds below hold for sufficiently small \(\eta\) and \(|\Delta|\), uniformly in direction. They apply to real-analytic hosts without a common analytic continuation radius. [Dipole pressure signs and sphere saturation](three-dimensional-signs.md)

There is a unit complex number \(\alpha\) such that \(u=\Re(\alpha U_K)|_C\) is orthogonal in \(L^2(B_1)\), after zero extension, to the first filled-ball ground state. If \(M=\|u\|_{L^2(C)}\), the following lower bounds hold with positive absolute constants for this unit-radius band:
\[
       \Delta>0,\qquad M\ge c\,\Delta^{-1/2}.                           \tag{1}
\]
If in addition \(K\subset\{1-h\le|x|\le1\}\), \(h\ge\eta\), then for sufficiently small \(h,\Delta\)
\[
           M\ \ge\ c\exp\!\left(\frac{c'}{\max(h,\Delta^{1/5})}\right).
                                                                          \tag{2}
\]
In fact every buried rival, including ones that reach the center of the ball, satisfies
\[
                           M\ge c\exp(c'\Delta^{-1/5}).                 \tag{3a}
\]
The thickness assumption in (2) enters the positive two-sphere transfer and its angular flux identity. The unrestricted estimate (3a) follows by localizing the wrongly signed nodal phase. Counting the angular layers reached by this region strengthens the estimate to \(M\ge c\exp(c'/\sqrt\Delta)\). Even the smallest unit-phase mass is at least \(c\exp(c'\sqrt{|\log\Delta|})\). Both stronger estimates are proved in (5d), at the physical incident amplitude.

## A finite set of pressure patches

The two real physical shell phases are independent and solve the same Dirichlet eigenproblem. Thus the specified orthogonality costs just one real condition and leaves a nonzero unit phase. The energy identity of \(u/M\) is exactly \(k^2\). By the spectral gap above the three filled-ball dipoles there is a real unit dipole \(v(r,\omega)=c_0j_1(\kappa r)e\cdot\omega\), \(c_0>0,\ |e|=1\), such that
\[
                \|u/M-v\|_{L^2(B_1)}\le C\sqrt{\Delta}.                \tag{3}
\]
Here \(j_1(\kappa r)>0\) for \(0<r<1\). Orthogonality to the ground state yields \(\Delta\ge0\). Equality would make the zero-extended phase exactly a dipole, impossible on the open rival material.

Let \(q_{\alpha,d}\) be the reference ball's physical real conormal for the same phase and incident direction at \(\kappa\). For every \((\alpha,d,e)\) there is a cap on which \(q_{\alpha,d}\) and \(e\cdot\omega\) have the same strict sign. If there were no such cap, the physical conormal would have the weak sign of \(-e\cdot\omega\) in both open hemispheres, and vanish on their great circle by continuity. Axial symmetry forces \(e\) parallel to \(d\), as any other great circle samples an interval of latitude values. The only scalar projection vanishing at the equator has opposite signs at the two southern latitudes \(-1\) and \(-1/2\), a certified contradiction. [Exact integer sign check](sphere-dipole-sign-check.js)

By continuity and compactness choose finitely many pairs of concentric caps with strictly separated radii \(\theta_0<\theta_1\), accompanying smooth nonnegative bumps \(H\le1\) in the smaller caps, and signs \(\sigma\in\{-1,1\}\). For every parameter triple one choice satisfies \(\sigma e\cdot\omega\ge c_1>0\) on the larger cap and \(\int H\,\sigma q_{\alpha,d}\,dS\ge2c_2>0\). One may choose the patches for smaller overlapping parameter neighborhoods with closure inside the sets of strict inequalities. For sufficiently small squeeze and frequency difference, on at least one such choice
\[
           \int_{\partial W} H(x/|x|)\,\sigma q_W(x)\,dS_x\ge c_2,
           \qquad q_W=\partial_{\nu_W}\Re(\alpha U_W).                 \tag{4}
\]
Otherwise take a sequence, extract limiting direction, phase, and dipole axis, and use a patch for that limit. The zero-extended host fields converge in \(L^2\) to the ball field by the two-sided filled squeeze and exterior Dirichlet Mosco convergence. Their weak Helmholtz equations give convergence of the physical conormal against each fixed smooth angular bump, extended smoothly across the shrinking collar. This step uses a measured integral of the original plane only. [Physical pressure convergence](folded-wall-audit.md)

Choose a smooth nonnegative spatial cutoff \(\psi\) supported in the larger angular cone, equal to one over the support of the smaller bump and the full near-sphere wall collar. The positive measure \((\Delta_x+k^2)(\sigma u)_-\) of the zero-extended negative part contains \((\sigma q_W)_+\,dS\) on the outer wall. The sign is reversed because the outward derivative of a positive inner field is negative. Its other masses are nonnegative. On the cutoff cone the dipole \(\sigma v\) is nonnegative. Consequently (3)–(4) give
\[
       c_2\le\int_{B_1}(\sigma u)_-(\Delta_x+k^2)\psi
             \le C\|(\sigma u)_-\|_{L^2(\operatorname{supp}\psi)}
             \le CM\sqrt\Delta .
\]
The finite set of cutoffs has a common derivative bound. This proves (1) for arbitrary buried shapes.

## Exponential mass cost without material-free balls or screens

Use nested fixed spatial neighborhoods of the support of that pressure bump at the sphere, contained in its larger angular cone and in \(1/2<|x|<3/2\). The cutoff \(\psi\) can be supported in the smallest of these neighborhoods. Let \(D\) be the largest, \(w=(\sigma u)_-\), and \(A=\{w>0\}\cap D\). On \(D\cap B_1\) the positive dipole is bounded below by \(c(1-|x|)\), by the strict angular margin and its simple radial zero. On \(A\), (3) therefore implies
\[
                  \int_A (1-|x|)^2\,dx\le C\Delta.                     \tag{5a}
\]
Every \(g\in H^1_0(B_1)\) vanishing almost everywhere off \(A\) satisfies
\[
                   \|g\|_2^2\le C\Delta^{2/5}\|\nabla g\|_2^2.         \tag{5b}
\]
Indeed put \(s=\Delta^{1/5}\). On \(1-|x|<s\), radial one-dimensional Hardy along each ray bounds the mass by \(Cs^2\int |\nabla g|^2\), since \(g\) has zero outer trace and this collar stays away from the origin. On the remainder, (5a) bounds the support volume by \(C\Delta/s^2\). Hölder and the zero-extension Sobolev inequality in \(\mathbb R^3\) bound that mass by \(C(\Delta/s^2)^{2/3}\int|\nabla g|^2\). Both costs are \(O(\Delta^{2/5})\).

For every Lipschitz cutoff \(\zeta\) supported in \(D\), the physical shell equation tested against \(\zeta^2 w\) gives the exact identity
\[
       \|\nabla(\zeta w)\|_2^2=k^2\|\zeta w\|_2^2+
                                      \int w^2|\nabla\zeta|^2 .
\]
This uses the selected phase on the wrong-sign nodal set and its zero trace on both actual walls. The product \(\zeta w\) satisfies (5b). For \(\Delta\) sufficiently small the \(k^2\) term can be absorbed. If \(\zeta=1\) on an inner neighborhood and falls to zero across a buffer of thickness \(L_0\Delta^{1/5}\), the mass in that neighborhood is at most \(C/L_0^2\) times the mass in the expanded neighborhood. Take \(L_0\) fixed so that this factor is below \(1/2\). Pack at least \(c\Delta^{-1/5}\) nested expansions between \(\operatorname{supp}\psi\) and the boundary of \(D\). This proves \(\|w\|_{L^2(\operatorname{supp}\psi)}\le CM\exp(-c'\Delta^{-1/5})\). The measured positive wall mass tested above bounds the same norm below by a fixed constant, proving (3a). This argument uses only zero-extended Dirichlet functions and is unaffected by material crossing the angular patch at arbitrarily small scales.

### The least amplified physical phase

In fact every unit real phase \(u_\alpha=\Re(\alpha U_K)|_C\) satisfies
\[
      \min_{|\alpha|=1}\|u_\alpha\|_{L^2(C)}
          \ \ge c\exp\!\bigl(c'|\log\Delta|^{1/5}\bigr).               \tag{5c}
\]
Here all scales and \(\Delta\) are in the unit-ball normalization. To prove this, span the first Dirichlet ground state of the shell and its two real physical modes in \(H^1_0(C)\). One may use any one shell ground vector. Its eigenvalue is strictly below \(k^2\) for small enough \(\Delta\): otherwise the two physical phases would both be ground vectors, whereas on any connected component on which they are both nonzero their restrictions are independent by unique continuation in the connected exterior of \(K\). Every component carrying a ground eigenfunction has a simple first eigenvalue. The physical phases cannot vanish on any open component by the same unique continuation. The three-dimensional trial space has Rayleigh quotient at most \(k^2\). Its subspace orthogonal to the filled-ball ground has dimension at least two. Orthogonal projection to the ball dipole space is injective there and differs from the identity by at most \(C\sqrt\Delta\) in \(H^1\) on unit vectors, by spectral expansion. Pick orthonormal dipoles \(\phi_1,\phi_2\) in its image and exact preimages \(v_i\) with \(\|v_i-\phi_i\|_{H^1}\le C\sqrt\Delta\).

Let \(\phi_0\) be the unit filled-ball ground, \(L\) the common axial zero line of the two dipoles, and \(\rho=\operatorname{dist}(x,L)\). For \(0<\varepsilon<1/4\), take \(\chi(\rho)\) zero up to \(\varepsilon^2\), one beyond \(\varepsilon\), and affine in \(\log\rho\) between. Use the multipliers
\[
 b_i=\frac{\chi\phi_0\phi_i}{\phi_1^2+\phi_2^2},\qquad
 z=b_1v_1+b_2v_2\in H^1_0(C).
\]
At the common boundary zeros the ratio extends by cancellation of the radial factor. In orthonormal dipole axes \(e_i\), the multiplier is a constant times \(\chi(\sin(\pi r)/j_1(\kappa r))(e_i\cdot x)/\rho^2\). The radial ratio and its derivative are bounded through \(r=0,1\) by the simple radial zeros and the series at zero. Thus \(\|b_i\|_{W^{1,\infty}}\le C\varepsilon^{-4}\). The identity \(\sum b_i\phi_i=\chi\phi_0\), and \(\int_{\varepsilon^2}^{\varepsilon}|\chi'|^2\rho\,d\rho=1/|\log\varepsilon|\), show
\[
 \|z-\phi_0\|_{H^1(B_1)}
       \le C\bigl(\varepsilon^{-4}\sqrt\Delta+|\log\varepsilon|^{-1/2}\bigr).
\]
Set \(\varepsilon=\Delta^{1/16}\). For any \(F=u_\alpha/\|u_\alpha\|_2\), the weak eigen-equation tested on \(z\) gives \(|(\pi^2-k^2)\langle F,\phi_0\rangle|\le C\|z-\phi_0\|_{H^1}\). The ball energy expansion with this ground coefficient gives \(L^2\) distance at most \(C|\log\Delta|^{-1/2}\) from some real unit dipole. Repeat (4), (5a), (5b) and the cutoff iteration with \(\tau=|\log\Delta|^{-1}\) on the right of (5a) in place of \(\Delta\). This proves (5c).

### Sharper growth from the volume of the wrong-sign region

The energy bounds above in fact imply the stronger rates
\[
  M\ \ge c\exp(c'/\sqrt\Delta),\qquad
  \min_{|\alpha|=1}\|\Re(\alpha U_K)\|_{L^2(C)}
     \ \ge c\exp\!\bigl(c'\sqrt{|\log\Delta|}\bigr).                  \tag{5d}
\]
In both cases the normalized physical phase \(F\) has \(H^1(B_1)\) distance at most \(C\sqrt{\tau}\) from a unit dipole \(v\), with \(\tau=\Delta\) in the ground-orthogonal case and \(\tau=1/|\log\Delta|\) in the general case. This follows from the same energy expansion: for the components above the dipoles the sum of \((\lambda-\kappa^2)\) times the squared coefficients is at most \(\Delta+(\kappa^2-\pi^2)|\langle F,\phi_0\rangle|^2\), and \(\lambda/(\lambda-\kappa^2)\) is uniformly bounded there. On the wrong-sign region \(A\) of the fixed collar cone, \(|F-v|\ge c(1-r)\). Radial Hardy on \(1/2<r<1\), using the zero trace of both terms on \(r=1\), yields
\[
 |A|\le C\int_{1/2<|x|<1}\frac{|F-v|^2}{(1-|x|)^2}\,dx
       \le C\tau.                                                       \tag{5e}
\]

Use regular angular coordinates \((z_1,z_2)\) centered at the pressure patch and depth \(t=1-r\), with \(D_R=\{\max(|z_1|,|z_2|,t)<R,\ t>0\}\). The pressure bumps may be chosen in advance small enough that for two fixed radii \(0<a<b\) the part of \(\operatorname{supp}\psi\) inside the ball lies in \(D_a\), and \(D_b\) lies in the strict-sign cone with \(r>1/2\). Metric and volume weights are uniformly comparable to the Euclidean ones. The finitely many patches allow uniform constants.

Use a fixed large \(A_0\) and length \(L=A_0\sqrt\tau\). For each consecutive multiple \(R\) of \(L\) between \(a\) and \(b-L\), partition the ring \(D_{R+L}\setminus D_R\) into coordinate cubes of side \(L\) using the grid anchored at the origin. Call a ring good if its wrong-sign volume is at most \(b_0L^3\). The disjoint rings and (5e) bound the number of bad rings by \(C\tau/(b_0L^3)\). Once \(b_0>0\) is fixed small, \(A_0\) can be chosen so that at least \(c/L\) rings are good. On any cube \(Q\) of a good ring, Hölder and the uniformly scaled three-dimensional cube Sobolev inequality give
\[
 \int_Q w^2\le C b_0^{2/3}
             \left(L^2\int_Q|\nabla w|^2+\int_Q w^2\right).
\]
Choose \(b_0\) to absorb the final term. Summation gives \(\int_{\rm ring} w^2\le C L^2\int_{\rm ring}|\nabla w|^2\) on a good ring.

Take a Lipschitz cutoff equal to one on \(D_R\), zero beyond \(D_{R+L}\), and with gradient bounded by \(C/L\). It can be extended across the outer wall of the ball since \(w\) already has zero trace there. Globally \(\|\zeta w\|_2^2\le C\tau^{2/3}\|\nabla(\zeta w)\|_2^2\) by (5e) and the three-dimensional Sobolev inequality. The earlier exact cutoff identity therefore absorbs its \(k^2\) term and gives, on writing \(E(R)=\int_{D_R}|\nabla w|^2\),
\[
 E(R)\le C L^{-2}\int_{\rm ring}w^2
      \le C(E(R+L)-E(R))
\]
on good rings. On all other rings use monotonicity of \(E\). Iterating across the \(c/L\) good rings gives \(E(a)\le C e^{-c'/\sqrt\tau}E(b)\). The shell energy identity bounds \(E(b)\le k^2\|u_\alpha\|_2^2\). On \(D_a\), radial Poincaré from its zero top trace bounds \(\|w\|_2^2\le C E(a)\), while the measured pressure test already bounds this same local mass below by a positive constant. This proves (5d).

## Exponentially weak transfer to a distant angular patch

Assume now that all material of \(K\) lies in the stated thin layer. Choose
\[
       \delta=C_0\max(h,\Delta^{1/5}),\qquad r_0=1-\delta
\]
with \(C_0\ge4\) fixed sufficiently large and \(\delta\) small. A neighborhood of thickness at least \(\delta/4\) around the inner test sphere \(r=r_0\) is native fluid. Replace the comparison dipole by \(v_k=c_0j_1(kr)e\cdot\omega\), whose \(L^2(B_1)\) distance from \(v\) is \(O(\Delta)\). Both \(u/M\) and \(v_k\) satisfy the *same* Helmholtz equation near the inner sphere. Interior \(L^2\)-to-sup estimates on balls of radius \(\delta/4\) and (3) give
\[
    \sup_{|x|=r_0}|u(x)/M-v_k(x)|\le C\delta^{-3/2}\sqrt{\Delta}.
\]
The first radial zero is simple and \(k-\kappa=O(\Delta)\), so \(j_1(kr_0)\) lies between two positive constants times \(\delta\). Increasing \(C_0\) makes the right side smaller than half the lower dipole bound on the larger cap. Hence \(\sigma u(r_0\omega)>0\) on that cap, and \(|u(r_0\omega)|\le CM\delta\) on the whole sphere.

In the layer \(A=(W\setminus K)\setminus\overline B_{r_0}\), solve the *real* Helmholtz equation for \(w\), with boundary data \(H(x/|x|)\) on \(\partial W\) and zero on \(K\) and \(\partial B_{r_0}\). The ambient annulus \(B_1\setminus\overline B_{r_0}\) has first Dirichlet eigenvalue \(\pi^2/\delta^2\) by radial separation, so comparison gives \(w\ge0\), and its outward radial derivative \(w_r\) on the inner sphere is nonnegative. The Green identity for the actual matched field gives
\[
   \int_{\partial W} H\,\sigma q_W\,dS
           =-\int_{\partial B_{r_0}}\sigma u\,w_r\,dS.                 \tag{5}
\]
This identity prices the flux arriving from other angular directions: the integral of \(|u|w_r\) outside the larger cap must already be at least \(c_2\). The portion inside the larger cap has the opposite contribution to the right side of (5).

Write \(b\) for the cap center and take \(\lambda=1/4\). A nonnegative supersolution on the whole layer is
\[
  V(r,\omega)=\frac{2}{r}\sin\!\left(\frac{\pi(r-r_0)}{2\delta}\right)
       \exp\!\left[\frac{\lambda(b\cdot\omega-\cos\theta_0)}{\delta}\right].
\]
On the support of \(H\), the exponential is at least one and \(r-r_0\ge\delta-h\), so \(V\ge H\) on the outer wall. The inner and material inequalities hold by positivity. In the open layer, dividing \((\Delta_x+k^2)V\) by \(V\) gives the negative term \(-\pi^2/(4\delta^2)\) plus \(k^2\) and the angular terms \(r^{-2}[\lambda^2(1-(b\cdot\omega)^2)/\delta^2-2\lambda(b\cdot\omega)/\delta]\). The sum is negative for all sufficiently small \(\delta\). Therefore \(0\le w\le V\), implying on angles outside the larger cap
\[
        0\le w_r(r_0,\omega)
          \le C\delta^{-1}
               \exp[-\lambda(\cos\theta_0-\cos\theta_1)/\delta] .
\]
The finitely many patches have a uniform positive exponent. Inserting the inner-sphere bound in (5) gives \(c_2\le CM e^{-c'/\delta}\), which proves (2). This also gives a conditional exclusion whenever a proposed resonator class has a uniform upper bound on its physical mass that grows more slowly than the right side of (2).

## What a dipole moment identity detects

Use the real Hilbert space on \(S^2\) with probability surface measure. Let \(q_1,q_2\) be the two independent real pressure functions of the actual unit-ball column, and let \(P\) be the orthogonal projection to the three dipoles. Both pressures are zonal about \(d\), so \(Pq_1,Pq_2\) lie in the single axial line. In particular some nonzero real combination \(q_\xi\) satisfies \(Pq_\xi=0\) but \(q_\xi\ne0\).

This excludes an exact effective model \(q_i=Tg_i\) with both \(g_i\) real dipoles and a single bounded, self-adjoint positive-semidefinite transfer operator \(T\) under the same angular identification of the two walls. Indeed \(\langle g_\xi,Tg_\xi\rangle=\langle g_\xi,Pq_\xi\rangle=0\), so \(Tg_\xi=0\), a contradiction. The hypothesis holds, for example, for a proposed angular multiplication law by a nonnegative bounded window density. An actual reciprocal two-boundary map generally has an off-diagonal transfer with its transpose on the reverse path; this symmetry of the full map alone does not give positivity of the angular cross operator. The exact test applies whenever the stated positive-semidefinite factorization has been independently derived, including when two limiting amplified input dipoles and their transfer have a finite common normalization.

Even operator positivity and agreement of every limiting moment do not control diverging input coefficients. Choose orthonormal real dipoles \(a_1,a_2\) transverse to \(d\). They have zero integral and are orthogonal to both zonal pressures. Set
\[
     v_i^\varepsilon=q_i+\varepsilon a_i,\qquad
     T_\varepsilon=\varepsilon\left(C\,1\otimes1+
                \sum_{i=1}^2 v_i^\varepsilon\otimes v_i^\varepsilon\right).
\]
For \(0<\varepsilon\le1\) a common sufficiently large \(C\) makes the continuous kernel strictly positive pointwise. The operator is self-adjoint, positive semidefinite and has norm \(O(\varepsilon)\). Yet
\[
          T_\varepsilon(\varepsilon^{-2}a_i)
                 =q_i+\varepsilon a_i\longrightarrow q_i
\]
uniformly with every fixed angular derivative. Thus all tested latitude integrals and multipole moments have the prescribed physical limits. The transfer can be included in a nonnegative reciprocal network energy: take cross conductance \(T_\varepsilon(x,y)\ge0\), integrate \(T_\varepsilon(x,y)(f(x)-g(y))^2\), and, if desired, add nonnegative diagonal conductances to ground. The two off-diagonal blocks are then \(-T_\varepsilon\) and its transpose. Making \(\varepsilon\) exponentially small is compatible with very large amplitudes. This construction tests a moment relaxation; it does not represent a geometric Helmholtz perforation or produce an exact matched obstacle.

The local Green identity supplies a constraint missing from this nonlocal model. It forces a quantified amount of oppositely signed physical flux from separated directions when the interior sphere is free. The exponential lower bound still allows resonances of arbitrarily high amplitude in unrestricted geometries; no universal upper bound was obtained from the prescribed column.
