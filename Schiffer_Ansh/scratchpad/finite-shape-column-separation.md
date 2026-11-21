# Finite uncertainty cells for a one-plane-wave separation certificate

Fix \(n\ge2\), \(k>0\), and one incident direction \(d\). The obstacles are regular closed, sound-soft, have connected exterior, and lie in a known ball. A reference gives an infinite-dimensional uncertainty cell through interior diffeomorphisms supported away from the outer measurement sphere. Sections 1–3 bound finite far measurements on that entire cell. Section 4 gives an independent near-wall and propagation certificate when a common-fluid path is known.

## 1. An explicit finite-rank error for the physical forward inverse

Choose a free sphere \(S_L\) strictly enclosing all obstacles under consideration. Put \(\Omega=B_L\setminus D\) and \(V=\{v\in H^1(\Omega):v|_{\partial D}=0\}\). Set
\[
 E(v)=\int_\Omega|\nabla v|^2-\langle\Lambda_0\gamma v,\gamma v\rangle,\qquad
 \|v\|_p^2=E(v)+k^2\int_\Omega|v|^2 .
\]
Here \(\Lambda_0\) has multiplier \(-(\ell+n-2)/L\) for each spherical degree \(\ell\), taking zero for the planar constant mode. This directly defines a positive equivalent Hilbert norm. Let \(A\) represent the exact outgoing form \(a(u,v)=\int_\Omega(\nabla u\cdot\nabla\bar v-k^2u\bar v)-\langle\Lambda_k\gamma u,\gamma v\rangle\) in that norm. The forcing is \(g=(\partial_r-\Lambda_k)e^{ikd\cdot x}\) on \(S_L\). No second physical illumination is needed.

Extend each \(v\in V\) by zero into \(D\). Project in \(L^2(B_L)\) to cell means on \(C=B_L\cap Q\), with \(Q\) an axis-aligned cube of mesh \(h\). The convex-cell Poincaré inequality gives a projection error of norm at most \(\sqrt n\,h\|\nabla v\|/\pi\). The error of the *bilinear* mass form uses the two orthogonal projection residuals, hence is \(O(h^2)\) with that constant squared. At the outer sphere write \(\nu=\ell+(n-2)/2\). The multiplier of \(\Lambda_k-\Lambda_0\) is \(d_\ell=kH_{\nu-1}^{(1)}(kL)/H_\nu^{(1)}(kL)\) by the derivative recurrence. For \(\nu\ge1/2\), its magnitude is at most \(k\) by Nicholson's modulus integral and \(|H_{-\mu}^{(1)}|=|H_\mu^{(1)}|\). The possible planar low exception is retained exactly. On modes \(\ell>J\), the squared boundary trace is bounded by \(L/(J+n-1)\) times the \(-\Lambda_0\) energy. Thus replacing the mass by its cell projection and retaining only spherical modes \(\ell\le J\) gives an operator \(A_{h,J}\) with
\[
 \boxed{\displaystyle \|A-A_{h,J}\|_{p\to p}
 \le \varepsilon_{h,J}=2k^2 n h^2/\pi^2+kL/(J+n-1).}                 \tag{1}
\]
This holds uniformly in the shape, including trapping configurations. [Nicholson's integral](https://dlmf.nist.gov/10.9.E30) and [Payne–Weinberger convex Poincaré inequality](https://doi.org/10.1007/BF00252910)

The finite-rank form is \(I+\Phi^*D_m\Phi\). Here \(\Phi\) contains the unit-\(L^2\) normalized cell integrals and the orthonormal-in-\(L^2(S_L)\) retained spherical trace integrals. \(D_m\) has diagonal entries \(-2k^2,-d_\ell\), and the star uses the positive \(p\)-Riesz map. Compute enclosures of \(G=\Phi\Phi^*\) by static positive solves only. If \(M_f\) bounds \(\|(I+GD_m)^{-1}\|_2\), Woodbury gives
\[
 M_1=1+\|\Phi\|^2\|D_m\| M_f,\qquad
 \|A^{-1}\|\le\Gamma=M_1/(1-M_1\varepsilon_{h,J})                  \tag{2}
\]
whenever \(M_1\varepsilon_{h,J}<1\). A sharper norm estimate on the actual finite-rank inverse can replace \(M_1\). For example diagonalize the positive Gram to compute its square root, and use \(\|(I+G^{1/2}D_mG^{1/2})^{-1}\|\) on its range, together with one on the orthogonal complement. This norm stays bounded when \(A\) has a bounded inverse and (1) tends to zero, even if the unscaled observation array has become ill-conditioned. The formula remains valid with a singular Gram: on its nullspace the displayed middle matrix is the identity. It follows by the partial isometry in the polar decomposition of \(\Phi\).

For explicit residual bounds choose an outer empty shell of thickness \(b\). Radial integration along its fibers gives \(\|\gamma v\|_{L^2(S_L)}\le C_T\|v\|_p\) with
\[
 C_T^2=2(L/(L-b))^{n-1}\max\{1/(k^2 b),b\}.
\]
In particular \(\|\Phi\|^2\le k^{-2}+C_T^2\). For a Gram column with volume source \(f\) and spherical source \(g_s\) choose a conforming trial \(z\in V\) and a flux trial \(\sigma\in H({\rm div},\Omega)\) with square-integrable outer normal trace. Integration by parts bounds its residual dual norm by
\[
 k^{-1}\|f-k^2z+{\rm div}\sigma\|_{L^2(\Omega)}
 +\|\sigma-\nabla z\|_{L^2(\Omega)}
 +C_T\|g_s+\Lambda_0\gamma z-\sigma\cdot\nu\|_{L^2(S_L)} .
\]
The positive Riesz solution's \(p\)-error is at most that quantity. Each Gram entry is thereby bounded by a computable integral plus an explicit residual times the norm of the observing functional. The same procedure with the finite complex sphere multipliers certifies the original forced solve after (2), multiplying its dual residual by \(\Gamma\). A shape-specific forward uniqueness theorem is ordinary exterior Dirichlet uniqueness and carries no assumption about inverse scattering. An interval inverse for a midpoint matrix \(M\) can be validated from any approximate inverse \(B\) by \(\sup\|I-BM\|<1\) over the matrix box.

## 2. Pullback bounds over a whole class and an actual numerical example

Let \(\Psi\) take a reference solid to a candidate and be the identity near \(S_L\). Suppose \(\|D\Psi-I\|_{\mathrm{op},\infty}\le s<1\). In the reference integrals the Jacobian is between \((1-s)^n\) and \((1+s)^n\) and the pulled-back gradient tensor has eigenvalues between \((1-s)^n/(1+s)^2\) and \((1+s)^n/(1-s)^2\). Put
\[
 e(s)=\max\left\{1-\frac{(1-s)^n}{(1+s)^2},\
 \frac{(1+s)^n}{(1-s)^2}-1,\ 1-(1-s)^n,\ (1+s)^n-1\right\}.
\]
The form changes by at most \(e(s)\) in \(p\)-norm, and the outside load is exactly the same. If \(\Gamma e(s)<1\),
\[
 \|U_\Psi\circ\Psi-U_0\|_p\le
       \frac{\Gamma e(s)}{1-\Gamma e(s)}\,\|U_0\|_p .                 \tag{3}
\]
An outgoing difference outside the sphere has an explicit diagonal trace-to-far map. Thus any finite group of orthonormal far harmonic coefficients has a rigorous Euclidean error radius from (3), the spherical trace constant and the known finite modal multipliers. For two independently varying shapes, subtract the two center observation vectors and both error radii (also subtract both numerical center observation uncertainties). Any positive answer lower-bounds the difference of the *entire* far columns on the product of the two infinite-dimensional cells. Higher angular modes cannot cancel this lower bound in \(L^2\).

Here is a nonasymptotic example with no uncomputed inverse or numerical PDE errors. Work in three dimensions in electrical coordinates \(k=1\), choose \(L=1/4\), and take the two center balls of radii \(a=1/16,\ b=1/8\). Allow arbitrary admissible \(C^2\) deformations in (3) with \(s\le1/250\) for each ball. The following uniform estimate applies to every solid inside \(B_L\). For zero-extended \(v\), integration of \({\rm div}(x|v|^2)\) gives
\[
 \|v\|_2^2\le (2L/3)\|\gamma v\|_2^2+(4L^2/9)\|\nabla v\|_2^2
             \le (2L^2/3)E(v).
\]
In three dimensions \(-\Lambda_0\ge1/L\) on the whole sphere, and \(|d_\ell|\le k\) for every degree. Hence
\[
 {\rm Re}\,a(v,v)\ge[1-kL-2(kL)^2/3]E(v),\qquad
 \Gamma\le\frac{1+2(kL)^2/3}{1-kL-2(kL)^2/3}=25/17.
\]
The incident load obeys \(\|g\|_{p^*}\le \sqrt{4\pi L}(2kL+\sqrt{1+(kL)^2})\). Indeed the normal derivative of the incident plane field and its bounded \(d_\ell\) contribution each cost at most \(k\sqrt{4\pi}L\sqrt L\). The static boundary term has norm at most the square root of its static energy on the plane trace. Apply \(\ell+1\le1+\ell(\ell+1)\) and \(|\nabla_{S_L}I|\le k\) to bound that energy by \(4\pi L(1+(kL)^2)\).

Normalize the outgoing field as \(r^{-1}e^{ikr}F(\omega)\). Its monopole mean satisfies \(\overline{\Delta F}=L e^{-ikL}\operatorname{avg}_{S_L}(\Delta U)\), where the overline in this formula denotes angular averaging. The norm of this observation on an outgoing trace is at most \(\sqrt{L/(4\pi)}\) from the \(p\)-norm of the solution. The ball monopole is exactly \(-e^{-ia}\sin a\) at \(k=1\), independently of incidence direction. Thus for the two deformed shapes the absolute difference of the monopole means is at least
\[
 \sin(1/16)-2L\Gamma(2kL+\sqrt{1+(kL)^2})
                       \frac{\Gamma e(1/250)}{1-\Gamma e(1/250)}
                       >0.028 .
\]
Upon restoring physical units the mean difference exceeds \(0.028/k\) and the \(L^2(S^2)\) difference exceeds \(0.099/k\). This includes arbitrarily many angular deformation parameters around either ball. For example any positive radial graph \(r=a+f(\omega)\) with \((\|f\|_\infty+\|\nabla_S f\|_\infty)/a\le1/1500\) belongs to its cell, and likewise at \(b\). Multiply \(f\) by a radial cutoff supported between \(a/2,3a/2\), one at \(a\), with slope at most \(4/a\). The derivative of the radial vector extension differs from the identity by at most \(6(\|f\|_\infty+\|\nabla_Sf\|_\infty)/a\). This estimate uses no higher derivative bound.

**What worked.** The computable high-mode and cell-average tails bound the true forward inverse, and the ball example proves a strictly positive one-wave separation for two explicit families of nonspherical obstacles. **Where it stops.** Two overlapping uncertainty balls for the measured vectors do not imply equal data. Arbitrarily close distinct shapes can have arbitrarily close far fields, so these cells cannot yield a positive global margin over every distinct pair.

## 3. A finite cover that can actually carry the tests

Suppose each entire physical boundary has two-sided reach at least \(\rho>0\), and the enclosing test sphere has clearance at least \(\rho/3\) from the prescribed obstacle enclosure. The following digital cover gives finitely many explicit reference functions. It does not require a parametrization shared by all obstacles.

Sample the signed distance clipped to \([-\rho/2,\rho/2]\) at the nodes of a cubical grid of mesh \(h_g\). Round values to an alphabet with maximum spacing \(q\) including the two endpoints. Extend them constantly over nearest-node cells and by \(+\rho/2\) beyond a box containing the enclosure plus a \(\rho\)-collar. The sup error of this step function against the true clipped distance is at most \(\eta=(\sqrt n h_g+q)/2\) by the global distance Lipschitz bound. Mollify it at scale \(\tau\) with any fixed centered radial nonnegative unit-mass kernel supported in the unit ball, for instance a normalized smooth bump or \(c(1-|x|^2)_+^4\). Denote the resulting explicit function by \(g\), and \(C_\chi=\|\nabla\chi\|_1\); the polynomial kernel allows direct evaluation. Choose \(\tau+\eta<\rho/8\). Near the band \(|\delta_D|\le\rho/4\), the signed distance has Hessian norm at most \(2/\rho\), since absolute principal curvatures at the wall are \(\le1/\rho\). Radial centering and first-order Taylor then give
\[
 |g-\delta_D|\le H_0=\eta+\tau^2/\rho,\qquad
 |\nabla g-\nabla\delta_D|\le H_1=C_\chi\eta/\tau+2\tau/\rho .
\]
Any zero of \(g\) belongs to this band using the global error \(\tau+\eta\) against the clipped distance. Take \(H_0<\rho/16\) and \(H_1<1/4\). On every true wall normal, the derivative of \(g\) is at least \(1-H_1\) on this band. Hence \(\{g=0\}\) has one normal-graph height \(u\) on every true component, \(|u|\le H_0\), and
\[
       |\nabla_{\partial D}u|\le(1+H_0/\rho)H_1/(1-H_1).
\]
Extend the normal displacement with a cutoff in the true signed normal distance, one at zero, supported in \(|\delta_D|<\rho/4\), with derivative bounded by \(8/\rho\). The normal projection derivative is bounded by \(4/3\), and the extended unit normal derivative by \(4/(3\rho)\). Thus a true-to-reference map satisfies
\[
 s_D\le(8+4/3)H_0/\rho
         +(4/3)(1+H_0/\rho)H_1/(1-H_1).
\]
For \(s_D<1\), it is globally invertible by the Lipschitz perturbation of identity, and the reference-to-true derivative error for (3) is \(s_D/(1-s_D)\). Taking \(\tau\) of order \(\sqrt{\rho\eta}\) drives this explicit error to zero. Testing a cell requires only its quantized function \(g\); the unknown normal graph supplies the uniform guarantee.

From the finite alphabet and fixed box there are finitely many patterns. For each pattern that could be realized by the class, bound the forward observations on its reference and thicken by (3). An impossible pattern can be removed by a proved incompatibility, or kept and tested along with the others. A failed forward inverse or geometric validation simply leaves that pattern undecided. A finite list of successful pairwise observation inequalities covering a specified pair region is a mathematical certificate even if a huge grid is impractical. For an alternative nearer exact-wall geometry, the same observable can use the previously derived coercive projection bound for all solids between two known offsets; (1) supplies an explicit norm-tail estimate for its compact remainder. [Soft shape sandwich](soft-sandwich-linear-far-field.md)

If a known equality obstruction reduces the remaining search to \(|D\triangle K|\ge v>0\), the reach and enclosure turn this into an explicit off-diagonal cover. Indeed if filled Hausdorff distance is \(\delta\le\rho/2\), each side of the symmetric difference is in the other's exterior \(\delta\)-tube. With both solids inside \(B_R\), an exterior tube of thickness \(\rho/2\) gives \(|\partial D|,|\partial K|\le 2^n|B_{R+\rho/2}|/\rho\) from its lower normal Jacobian. Hence
\[
 |D\triangle K|\le 2^{n+1}|B_{R+\rho/2}|\,\delta(1+\delta/\rho)^{n-1}/\rho .
\]
This shows exactly how a volume gap can discard close pairs in searching for *equal* columns. It supplies no positive far difference by itself. Continuity on a compact set would give a positive minimum only after injectivity there was already proved. Bounded-reach \(C^2\) families can furthermore limit on \(C^{1,1}\) shapes: even an injectivity claim restricted to the smoother subclass does not alone exclude collisions on its closure.

## 4. An independent mark-to-far bound and the geometric pocket issue

Let \(w=U_D-U_K\) in their common fluid, and certify upper bounds for both individual field \(H^1\) norms in a containing ball, for example with §§1–2. Consider a patch \(\Sigma\subset\partial K\) of area at least \(A\), and its outward normal band \(C_t=\{y+s\nu_K(y): y\in\Sigma,\ t<s<2t\}\). Assume this band and its short lower tube are in the true fluid of \(D\), the band is in the unbounded joint fluid with specified paths below, and \(|U_D|\ge m>0\) on the band. These are independent geometric and field hypotheses; \(|U_D|\) can be interval-bound on a known compact free chart. With \(0<2t<\rho\) and \(M_K\ge\|\nabla U_K\|_2\) in the tube,
\[
 \|w\|_{L^2(C_t)}\ge a_t=
 m\sqrt{At(1-2t/\rho)^{n-1}}-
       2t[(1+2t/\rho)/(1-2t/\rho)]^{(n-1)/2} M_K .
\]
Indeed integrate \(U_K\) from its zero boundary along each normal, use Cauchy–Schwarz, then the two-sided normal Jacobian bounds. For a uniform nonzero patch lower bound this is positive for sufficiently small explicit \(t\). A lone point estimate without a patch size and growth control cannot be substituted in this inequality.

Cover the band by \(Q\) spatial balls of radius \(r/2\) centered in or adjacent to the band, so at least one has \(\|w\|_2\ge a_t/\sqrt Q\) when \(a_t>0\). One may use a maximal separated net with the usual elementary enclosing-volume upper bound on \(Q\). Supply for every possible such ball a chain of at most \(N\) steps from a free spherical exterior annulus to its center. Successive centers are at distance at most \(r\), and all \(B_{4r}\) are in joint fluid and the containing norm enclosure. Let \(M_0\) bound the spatial \(L^2\) norm of \(w\) there by the sum of individual norms. The lift \(W(x,s)=e^{ks}w(x)\) is harmonic in \(n+1\) dimensions. With
\[
 M_*=\sqrt{8r}\,e^{4kr}M_0,\qquad z=\sqrt r\,e^{-kr/2}a_t/\sqrt Q ,
\]
the lifted \(B_{4r}\)-norm is at most \(M_*\) and the last lifted \(B_r\)-norm is at least \(z\), since the ball contains \(B_{r/2}^n\times(-r/2,r/2)\). For harmonic fields \(\|W\|_{B_{2r}}\le\|W\|_{B_r}^{1/2}\|W\|_{B_{4r}}^{1/2}\) exactly, by the orthogonal homogeneous spherical expansion. Thus the initial spatial ball, placed inside the exterior annulus \(r_1<|x|<r_2\), has \(L^2\) norm at least
\[
             b_*=\frac{e^{-kr}}{\sqrt{2r}}\,M_*(z/M_*)^{2^N}.
\]
All ratios in a consistent witness satisfy \(0<z/M_*\le1\). The doubly-exponential chain cost can be severe.

Here is a finite-harmonic quantitative Rellich estimate for this witness. Choose a wholly free sphere \(r_0<r_1\) still enclosing all obstacles, with free inner collar. Let \(\lambda=(J+1)(J+n-1)\), \(h_J=r_0/\sqrt\lambda\), with the \(h_J\) collar empty. At \(r_0\), the high angular trace obeys
\[
 \|\Pi_{>J}w\|_{L^2(S_{r_0})}
 \le T_J\|\nabla w\|_{L^2(r_0-h_J<|x|<r_0)},\qquad
 T_J^2=4(r_0/(r_0-h_J))^{n-1}r_0/\sqrt\lambda .
\]
Apply the elementary one-sided radial trace bound to its tail on that collar, estimating the volume tail \(L^2\) by \(r_0/\sqrt\lambda\) times the angular-gradient norm. Nicholson's formula makes \(|H_\nu(ks)|\) decreasing in its positive argument. For the outgoing \(w\) this propagates the high trace to the annular \(L^2\) norm with factor \(B=[(r_2^2-r_1^2)/(2r_0)]^{1/2}\), using the positive radial prefactor \(r^{-(n-2)/2}\). The low modes from the far coefficient in the normalization \(e^{ikr}r^{-(n-1)/2}F(\omega)\) have annular norm at most
\[
 L_J\|\Pi_{\le J}\Delta F\|_2,\qquad
 L_J^2=\frac{\pi k}{4}(r_2^2-r_1^2)|H_{J+(n-2)/2}^{(1)}(kr_1)|^2 .
\]
This follows from the exact outgoing partial-wave normalization and Nicholson's monotonicity in order and radius. Consequently if \(M_\nabla\) bounds the sum of the two individual gradient norms,
\[
         \|\Pi_{\le J}\Delta F\|_2
           \ge [\,b_*-BT_J M_\nabla\,]_+/L_J .
\]
Since \(T_J\to0\), every valid positive witness eventually gives an explicit positive receiver bound. No inverse uniqueness assumption enters this implication.

Separate two-sided reach bounds do not guarantee uniformly wide access to a *specified* internal pocket. For a planar example take thickened upper and lower arcs on a large fixed circle, overlapping on the left. On the right their circular tips have centers separated by twice their radius plus \(\epsilon\). The round tip facing its partner can be kept exact while smoothing the two distant cap joins with fixed positive reach and \(C^2\) bounds; alternatively take two fixed smooth hooked shapes with such tips and translate one by \(\epsilon\), preserving its reach exactly. The union contains a loop around a central pocket except for the length-\(\epsilon\) gap on the straight segment between the tip centers. The centerline arcs, a join inside the left overlap, and this closing segment form a Jordan loop. Every path from the pocket to infinity has to cross the gap with clearance at most \(\epsilon/2\). At contact the pocket can become a bounded component of the joint fluid, while both individual obstacles retain connected exteriors. This example invalidates a mark argument that assumes a clearance depending only on individual reach. Other exterior marks for the same pair can still be accessible, and §§1–3 avoid joint-fluid paths altogether.

**What worked.** A whole soft boundary patch gives a stable near-field witness using only total energy and a verified margin on the other field. An explicit propagation chain and a finite far projection transfer it to the receiver data. **Where it stops.** A volume or Hausdorff discrepancy need not provide a nonzero true-field mark on a readily accessible cap. The scheme supplies a positive answer only for the geometry or the forward-response cells that pass their stated inequalities.

The [rational certificate](finite-shape-column-check.py) verifies the 3D example by exact arithmetic. It bounds each spherical-mean uncertainty by 0.01722397224 in electrical units and obtains a lower separation of 0.02801136542. The example uses only the monopole mean of the measured column.

## 5. Larger explicitly separated uncertainty cells

An independent sharpened estimate uses only elementary three-dimensional spherical recurrences. Put \(x=kL\le1\). In the notation of §1,
\[
 d_0=ik,\qquad d_\ell=\frac{k^2 L}{2\ell-1-Ld_{\ell-1}},\quad
 |d_\ell|\le k^2 L\quad(\ell\ge1).
\]
The estimate follows from the exact \(\ell=1\) denominator \(1-ix\), then the lower bound \(2\ell-1-x^2\) for \(\ell\ge2\). Consequently the real DtN correction is zero in the constant mode and costs at most \(x^2/2\) of the static trace energy on all higher modes. Together with the previous mass estimate this gives \(\Gamma\le(1+2x^2/3)/(1-7x^2/6)\) whenever its denominator is positive. At \(x=1/4\) this is \(100/89\). The pulled-back gradient tensor's exact eigenvalues are the product of all other singular values of \(D\Psi\) divided by the given singular value. Thus in dimension three the common gradient and volume perturbation error improves to \(e(s)=(3s+s^2)/(1-s)\).

The Wronskian of \(j_\ell,h_\ell^{(1)}\) gives the incident forcing multiplier of modulus \(k/(x^2 |h_\ell^{(1)}(x)|)\) times the unit-sphere plane expansion coefficient \(4\pi |Y_{\ell m}(d)|\). Using the static trace cost \(\ell+1\) in the load dual norm,
\[
 \|g\|_{p^*}^2\le4\pi L\sum_{\ell\ge0}\frac{2\ell+1}{\ell+1}
             \frac1{x^2|h_\ell^{(1)}(x)|^2}
 \le 4\pi L[1+2x^2\exp(x^2/4)].
\]
In fact \(|h_0|=1/x,\ |h_1|\ge1/x^2\). For \(\ell\ge2\), the above recurrence yields \(|h_\ell/h_{\ell-1}|\ge (2\ell-1-x^2)/x\ge2(\ell-1)/x\). The tail sum is bounded by \(2x^2\sum_{j\ge0}(x^2/4)^j/(j!)^2\). These improvements were supplied by the independent exterior-padding audit.

For the same two center balls, the rational check now gives a mean-column separation exceeding \(0.04135644/k\) for all deformations with \(s\le1/100\), and exceeding \(0.00549849/k\) for \(s\le1/40\). It bounds the load factor at \(x=1/4\) by \(1.062\) using \(e^u\le(1-u)^{-1}\). **What worked.** The constant spherical mode is purely dissipative and does not affect the real coercivity lower bound. Exact tensor and separated incident-load estimates permit more than six times the original maximum deformation in the second certificate. **Limit.** Both comparisons retain the prescribed center radii and the free enclosing sphere.
