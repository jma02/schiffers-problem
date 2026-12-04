# Pressure mismatch and physical amplification at a general Dirichlet threshold

Let \(V\) be a fixed bounded connected \(C^2\) domain in \(\mathbb R^n\), \(n\ge2\), with connected boundary and exterior. Write \(\mu=\lambda_2(V)\), let \(E\) be its real Dirichlet eigenspace, and fix a compact set of incident directions \(D\). Use one unit-amplitude traveling plane, its full complex far field, and the normal pointing from the host into its exterior. Suppose that at frequency \(\sqrt\mu\) the reference satisfies
\[
 \text{for every }d\in D,\quad |\alpha|=1,\quad v\in E,\ \|v\|_2=1,
 \quad
 \Re(\alpha\partial_\nu U_{V,d})(p)\,\partial_\nu v(p)<0
 \quad\text{at some }p\in\partial V.                                \tag{1}
\]
Here \(U_{V,d}\) is the actual total field for that single illumination. A finite set of smooth nonnegative wall bumps suffices, by compactness and continuity. The example below verifies the condition on a solid torus without computing its scattering field.

Let a smooth connected host \(W\) with connected boundary and exterior lie between the inner and outer \(\epsilon\)-offsets of \(V\), in a fixed length normalization. A smooth nonempty regular closed rival \(K\Subset W\) with connected exterior gives the same full column. Take \(C=W\setminus K\) and put \(s=|k^2-\mu|+\epsilon\). For sufficiently small \(s>0\),
\[
       \max_{|\alpha|=1}\|\Re(\alpha U_{K,d})\|_{L^2(C)}
                 \ \ge c\exp\!\left(c' s^{-1/(n-1)}\right).           \tag{2}
\]
If \(W\subset V\), the exponent uses \(s=k^2-\mu>0\) alone, once the squeeze is sufficiently small for the wall pressure test. No rate of convergence of the rough host conormals, common curvature bound, or bound on the depth of burial is needed. A class with physical complex mass at most \(M\) consequently excludes strict matches when \(s<c_1(1+\log_+ M)^{-(n-1)}\), with adjusted constants in this fixed neighborhood. This applies, for instance, to uniformly bounded local outgoing Dirichlet solution operators tested against the plane cutoffs, including in dimensions two and three point-star-shaped rivals with arbitrary star center in a bounded region. The conclusion here concerns strictly buried rivals. [Graham, Pembery and Spence, Theorem 2.5](https://arxiv.org/abs/1801.08095)

## Spectral and pressure estimates

First suppose \(W\subset V\). The two real physical shell phases are independent, since a constant real combination vanishing in an open fluid set would extend to infinity and contradict the incident plane asymptotics. They are Dirichlet eigenfunctions on \(C\) at \(k^2\), because the physical fields agree outside \(W\) and the rival solution continues across its wall. All shell functions below are extended by zero as elements of \(H^1_0(V)\). Choose a physical unit phase orthogonal to the ground \(\phi_0\) of \(V\), and normalize its shell mass to obtain \(F\). Its energy is \(k^2\). Spectral expansion and the gap above \(E\) put \(F\) within \(C\sqrt{s}\) in \(H^1(V)\) of a unit \(v\in E\). In fact the sum of \((\lambda-\mu)\) times the squared coefficients above \(E\) is \(s\), and \(\lambda/(\lambda-\mu)\) is bounded there. Equality at \(s=0\) would make the extended \(F\) an eigenfunction on all of \(V\) vanishing in an open part of \(K\), which is impossible.

For general two-sided squeeze choose a smooth compactly supported vector field with strictly positive normal component along \(\partial V\). Its flow \(T\) for a suitable fixed multiple of \(\epsilon\) satisfies \(W\subset T(V)\), \(T-\mathrm{id}=O(\epsilon)\) in every fixed derivative norm. This follows from a tubular coordinate and the positive lower bound for the normal speed. By pullback, shell energy is computed with a symmetric uniformly elliptic matrix \(A=I+O(\epsilon)\), and squared mass with density \(J=1+O(\epsilon)\). Impose ordinary \(L^2(V)\) ground orthogonality on the pulled-back physical phases. After their ordinary \(L^2(V)\) normalization the Rayleigh quotient is at most \(k^2+C\epsilon\). The spectral conclusion holds with \(s=|k^2-\mu|+\epsilon\). The original normalization and physical normalization differ by a factor \(1+O(\epsilon)\).

For (1), let \(\sigma\) be the sign of the measured reference pressure at the selected point. On a fixed wall patch with a strict margin, \(\sigma v\ge c\,t\) throughout an inward collar, with \(t=\operatorname{dist}(x,\partial V)\). This follows from its zero trace, uniform continuity of its gradient, and the opposite sign of its outward derivative. A finite bank of smaller smooth fixed ambient bumps \(H\) can be chosen so that, for a choice with this larger collar,
\[
            \int_{\partial W} H\,\sigma\partial_{\nu_W}
                            \Re(\alpha U_{W,d})\,dS \ge c_0 .          \tag{3}
\]
Indeed the two-sided squeeze yields exterior Dirichlet Mosco convergence on a fixed reporting ball. The inner offset forces each weak limit to vanish inside \(V\); smooth tests off \(\overline V\) give recovery, retaining free traces at the truncation. The outgoing variational equation, compactness and uniqueness give locally strong \(L^2\) convergence of the hosts' zero-extended total fields. Testing their distributional Helmholtz equation with each fixed bump gives conormal convergence under the varying wall areas. The same holds for bumps transported by \(T\), which converge in \(C^2\), or simply for a fixed ambient bump supported strictly inside the transported larger collar. Varying \(k,d,\alpha,v\) are handled by compactness. [Pressure convergence details](folded-wall-audit.md)

Let \(w=(\sigma\Re(\alpha U_K))_-\) be unnormalized and extended by zero from the shell. The positive Kato measure \((\Delta+k^2)w\) contains the positive part of the signed measured pressure on \(\partial W\). Choose a smooth nonnegative cutoff \(\psi\ge H\) over the wall, supported in the interior of the larger patch tangentially and a small two-sided collar normally. Equation (3) gives \(\|w\|_{L^2(\operatorname{supp}\psi)}\ge c_1\) by moving the differential operator onto \(\psi\). In the flow case this estimate transports with uniform constants. In the fixed patch the normalized wrongly signed region \(\mathcal A\) satisfies
\[
 |\mathcal A|\le C\int_{\text{collar}}\frac{|F-v|^2}{t^2}
                \le C\|F-v\|_{H^1(V)}^2\le Cs.                      \tag{4}
\]
The Hardy step is the one-dimensional inequality along the inward normals with uniformly comparable chart density. Both functions have zero trace on the reference wall.

## The exponent in every dimension

Use tangential coordinates \(z\in\mathbb R^{n-1}\) and inward distance \(t\) in that fixed patch. Write \(D_R=\{\|z\|_\infty<R,\ 0<t<R\}\). After shrinking the pressure bump, choose fixed \(0<a<b\) so that the relevant part of its test cutoff lies in \(D_a\) and \(D_b\) lies within the strict-sign collar. For \(L=A_0 s^{1/(n-1)}\), use the disjoint grid rings \(D_{R+L}\setminus D_R\), with \(R\) a multiple of \(L\) between \(a\) and \(b-L\). A bad ring contains wrongly signed volume more than \(b_0 L^n\). Equation (4) bounds their number by \(Cs/(b_0L^n)\). For \(b_0\) fixed small and then \(A_0\) fixed large there are at least \(c/L\) good rings.

Each ring is a union of coordinate cubes of side \(L\). On any cube of a good ring, Hölder and the rescaled unit-cube \(H^1\)-Sobolev inequality give
\[
 \int_Q w^2\le C b_0^{1-2/p}
       \left(L^2\int_Q|\nabla w|^2+\int_Qw^2\right),
 \quad p=\frac{2n}{n-2}\ (n>2),\qquad p=4\ (n=2).
\]
Absorb the mass term and sum over the ring. For a cutoff \(\zeta\) one on \(D_R\) and dropping to zero over that ring, testing the physical shell equation on the negative part gives exactly
\[
 \int A\nabla(\zeta w)\cdot\nabla(\zeta w)
 = k^2\int J(\zeta w)^2+\int w^2 A\nabla\zeta\cdot\nabla\zeta .
\]
Here \(A=I,J=1\) without transport. The cutoff may extend across \(t=0\), where \(w\) already has zero trace. Globally the same Sobolev inequality on \(H^1_0(V)\) and (4) give \(\|\zeta w\|_2^2\le Cs^{1-2/p}\|\nabla(\zeta w)\|_2^2\). Absorb the \(k^2\) term for small \(s\). Writing \(E(R)=\int_{D_R}|\nabla w|^2\), on each good ring one obtains \(E(R)\le CL^{-2}\int_{\rm ring} w^2\le C(E(R+L)-E(R))\). On bad rings use monotonicity. Radial Poincaré from \(t=0\) and the lower mass bound after (3) give \(E(a)\ge c\). Iterating over the good rings and bounding \(E(b)\) by the full physical eigenfunction energy proves (2).

The exponent \(1/(n-1)\) is the scale for this propagation argument given only the wrongly signed volume. In a straight tube \(0<x<1,\ y\in(0,L)^{n-1}\), the separated solution
\[
 e^{-x\sqrt{(n-1)\pi^2/L^2-k^2}}\prod_{i=1}^{n-1}\sin(\pi y_i/L)
\]
solves the Helmholtz equation, is positive, vanishes on the lateral wall, and has occupied volume \(L^{n-1}\). Its attenuation over a unit longitudinal distance is precisely of exponential order \(e^{-c/L}\). This example concerns the volume estimate and supplies no scattering match.

## All phases and higher thresholds

The same proof works for any isolated interior eigenlevel \(\mu\) and any normalized physical phase \(F\) whose projection on all lower reference modes has norm at most \(h\), replacing \(s\) by \(C(s+h^2)\) in (4). Indeed their negative contribution to the energy defect is bounded by \(C h^2\). A two-dimensional physical phase space automatically removes one real condition. It need not remove two.

There is a useful sufficient condition for the small lower projections. Put \(\ell=N_V^<(\mu)\). Suppose there are \(\ell+r\) independent shell trials spanning a space of Rayleigh quotient at most \(k^2\) before transport. In a strict one-wave match the first shell ground and the two real phases always supply three such trials: the shell is connected by rerouting paths in the connected exterior of \(K\) along the free collar of \(\partial W\), and the ground is simple. Orthogonality to all \(\ell\) lower reference modes leaves \(r\) dimensions that project injectively to \(E\) by the spectral gap. Thus some orthonormal \(\phi_1,\ldots,\phi_r\in E\) have preimages \(v_i\) in the pulled-back shell form domain with \(\|v_i-\phi_i\|_{H^1}\le C\sqrt{s}\).

Assume that, for each such orthonormal \(r\)-tuple and each normalized lower reference eigenmode \(g\), one has multipliers \(b_i\in W^{1,\infty}(V)\) with
\[
 \|g-\textstyle\sum b_i\phi_i\|_{H^1}\le a(\rho),
 \qquad \sum\|b_i\|_{W^{1,\infty}}\le b(\rho).
\]
Then \(z=\sum b_i v_i\) is shell-admissible and approximates \(g\) in \(H^1\) to \(a(\rho)+C\sqrt{s}b(\rho)\). Test the physical weak equation against \(z\). In the untransported reference form \(\int \nabla F\cdot\nabla z-k^2Fz\) the discrepancy is \(O(\epsilon)\|z\|_{H^1}\). Since \(g\) is a lower eigenmode with a fixed spectral gap, this bounds its coefficient in every normalized physical \(F\) by \(C[\epsilon+a(\rho)+\sqrt{s}\,b(\rho)]\) when the approximation error is at most one. Thus the exponent in (2) uses
\[
    s+\left[\inf_\rho\{a(\rho)+\sqrt{s}\,b(\rho)\}\right]^2
\]
for every unit physical phase, with adjusted constants. For general higher modes, shared interior nodal hypersurfaces can obstruct such approximants to a positive ground state. No capacity hypothesis follows from spectral multiplicity alone.

## A solid torus with the full rate for the least amplified phase

In three dimensions take
\[
  V=\{(\rho,\theta,z):(\rho-2)^2+z^2<1\},\qquad
  \rho=\sqrt{x_1^2+x_2^2}.
\]
Its meridian \(D_1\) is a translated unit disk. After Fourier separation in \(\theta\) and conjugation by \(\sqrt\rho\), the meridian Dirichlet operator for integer \(m\) is
\[
               -\Delta_{\rho,z}+(m^2-1/4)/\rho^2 .
\]
Everywhere \(\rho\ge1\). The second \(m=0\) eigenvalue is at least \(\lambda_2(D_1)-1/4\), while the first \(|m|=1\) eigenvalue is at most \(\lambda_1(D_1)+3/4\). Bounding by the circumscribed and inscribed squares gives \(\lambda_2(D_1)\ge5\pi^2/4,\ \lambda_1(D_1)\le\pi^2\), so the former is strictly greater than the latter. The first eigenvalues increase strictly with \(|m|\) by min–max and the positive potential difference. Positivity and simplicity of each sector ground now show that \(\mu=\lambda_2(V)=\lambda_3(V)\) consists exactly of \(h_1(\rho,z)\cos\theta,\ h_1(\rho,z)\sin\theta\), with \(h_1>0\) inside and strictly negative outward derivative on the wall. Its ground \(h_0\) likewise vanishes simply on the wall.

For either axial incident direction the measured \(q_\alpha=\Re(\alpha\partial_\nu U_{V,d})\) is independent of \(\theta\), by uniqueness of forward scattering. On some meridional orbit it is nonzero, since zero Dirichlet and Neumann data on the entire wall would kill that physical phase by unique continuation. The derivative of every unit threshold mode takes both signs on the orbit. This proves (1) uniformly in \(\alpha,v\). Compactness and continuity extend (1) to fixed closed direction cones about both axial directions. This includes single oblique incidences.

Take the three shell trials in the previous section, so \(\ell=1,r=2\); the projected orthonormal pair spans all of \(E\). For an orthonormal basis \(\phi_i\) of \(E\), set \(b_i=h_0\phi_i/(\phi_1^2+\phi_2^2)\), using consistent \(L^2\) normalization. Up to a basis rotation and a constant these are \((h_0/h_1)\cos\theta,(h_0/h_1)\sin\theta\). The meridian elliptic operators are smooth on the closed disk, and both positive meridian modes have a simple boundary zero by Hopf. Division by a smooth defining function therefore extends their ratio smoothly to the wall. Since \(\rho\ge1\), the angular functions and their derivatives are globally bounded too. Thus \(a=0,b=C\), and
\[
      \boxed{\displaystyle
      \min_{|\alpha|=1}\|\Re(\alpha U_{K,d})\|_{L^2(W\setminus K)}
              \ge c\exp(c'/\sqrt{s}) .}                               \tag{5}
\]
The hosts in this estimate can be nonsymmetric and arbitrarily folded within the two-sided tolerance. The incident direction may vary in the fixed cones. For \(W\subset V\) the exponent again uses \(s=k^2-\mu\). Consequently even a uniform upper bound on just one unit physical phase for each prospective rival rules out all its strict matches in a common neighborhood.

For \(n\ge3\) the same construction takes \(z\in\mathbb R^{n-2}\) and a meridian ball \(D_a\) centered at \((R,0)\), with \(R>a\) and \((R-a)^{-2}<\lambda_2(D_a)-\lambda_1(D_a)\). This is a smooth tubular neighborhood of a circle with connected exterior and connected boundary. The sector potential and positive meridian quotient are unchanged. For any direction in the \((n-2)\)-dimensional fixed subspace of the circle action, and directions in a sufficiently small common neighborhood of those, every physical phase attains (2)'s exponent \(1/(n-1)\).

## Slightly oblate spheroids for every incident direction

In three dimensions fix a sufficiently small \(b>0\) and let \(V_b\) have semiaxes \(1,1,1-b\). For this reference **every** incident direction satisfies (1), at its own level \(\mu_b=\lambda_2(V_b)=\lambda_3(V_b)\). Thus (2) holds for the larger real phase with \(s=|k^2-\mu_b|+\epsilon\), or just positive \(k^2-\mu_b\) for inner hosts. Every unit phase also obeys the lower bound \(c\exp(c'\sqrt{|\log s|})\). Constants may depend on \(b\), since the spectral gap to the longitudinal mode closes as \(b\downarrow0\).

For the splitting, the normal speed from the sphere is \(-\omega_z^2\) and the normal derivatives of the three unit dipoles are constant multiples of \(\omega_i\). The multiple-eigenvalue Hadamard matrix has entries proportional to \(\int_{S^2}\omega_z^2\omega_i\omega_j\). The off-diagonal entries vanish; the longitudinal diagonal entry is three times either transverse one. Pullback by axial linear scaling gives an analytic family of real forms on the fixed ball. The isolated rotational sector \(|m|=1\) continues as the conjugate transverse doublet with equal eigenvalues, and the longitudinal sector increases faster. All other levels have a fixed gap at \(b=0\). Hence the claimed ordering holds for small \(b>0\). [Hadamard perturbation of multiple Dirichlet eigenvalues](https://arxiv.org/abs/0705.1263)

Smooth elliptic estimates on the fixed ball, after linear pullback and normalization, give convergence of the three-dimensional spectral cluster and its eigenfunctions in every fixed finite derivative norm. For the exterior reference fields one can use a smooth globally invertible map equal to this linear map near the obstacle and the identity at a fixed truncating sphere. The exact outgoing boundary problem there remains invertible at the fixed positive limiting frequency by exterior uniqueness; operator-norm continuity on the common \(H^1\) space and local boundary elliptic estimates give \(C^1\) convergence on the pulled-back wall. This is used only for the **smooth spheroid reference family**. The actual squeezed hosts in the theorem still need only weak measured pressure convergence. If (1) failed along \(b\downarrow0\), compactness of directions, phases and eigenmodes and these convergences would give a failure for some ball dipole, contrary to the [three-latitude sign certificate](three-dimensional-signs.md).

For the all-phase bound, use the fixed-ball representation of the meridian eigenfunctions. Let \(h=1-|x|^2\). The two pulled-back transverse modes can be written \(x_i h f_b(x)\), \(i=1,2\), with the same smooth rotation-invariant factor, bounded above and away from zero with bounded first derivatives. Indeed smooth division by \(h\) preserves convergence in the fixed ball, by the simple boundary defining function. The cosine sector is odd in \(x_1\), hence its quotient by \(h\) can in turn be divided by \(x_1\), using integration of its first derivative along the segment to \(x_1=0\). Derivative convergence follows by differentiating this integral. At \(b=0\) the resulting factor is a positive multiple of \(j_1(\kappa r)/(r(1-r^2))\), positive through both endpoints. Rotation gives the sine sector with the same factor. The pulled-back ground has the form \(h g_b\) with smooth bounded \(g_b\).

The common interior zeros of the two modes lie on the single line \(\rho=0\). Use the ordinary cutoffs \(\chi_\xi=0\) up to \(\rho=\xi^2\), \(\chi_\xi=1\) past \(\rho=\xi\), affine in \(\log\rho\) between. The multipliers \(\chi_\xi g\,\phi_i/(\phi_1^2+\phi_2^2)\) for the ground \(g\) and orthonormal transverse pair have \(W^{1,\infty}\) norm \(O(\xi^{-4})\) by the factors above. The missing piece \((1-\chi_\xi)g\) has \(H^1\) norm \(O(|\log\xi|^{-1/2})\), by the two-dimensional transverse radial integral. Apply the all-phase criterion with \(\xi=s^{1/16}\) to obtain the stated rate. This argument gives no torus-style estimate (6) on the whole boundary of the spheroid from bounded conormal multipliers, because its two transverse conormals vanish simultaneously at the poles.

## A quantitative screen condition on the torus

For the solid torus and indeed the stated \(n\ge3\) tubes, let \(P\) be a fixed reporting ball containing all the solids strictly inside. Every \(v\in H^1(P)\) vanishing quasi-everywhere on the rival \(K\) satisfies
\[
       \|\operatorname{Tr}_{\partial V} v\|_{L^1(\partial V)}
                    \le C\sqrt{s}\,\|v\|_{H^1(P)}.                   \tag{6}
\]
Here \(s=|k^2-\mu|+\epsilon\); if \(W\subset V\) use \(s=k^2-\mu\) once the pressure test is valid. This estimate concerns arbitrary admissible tests for a single hypothetical rival. It also bounds their \(L^2\) trace by \(Cs^{1/(2n)}\|v\|_{H^1(P)}\), by interpolation with the bounded \(H^1\)-trace embedding into \(L^{2(n-1)/(n-2)}(\partial V)\).

The restricted physical two-dimensional phase space projects isomorphically to \(E\), since every normalized phase is within \(C\sqrt{s}\) of its orthogonal projection and \(\dim E=2\). Choose exact preimages of a fixed orthonormal basis \(\phi_i\); the corresponding full physical phases have incident scalar coefficients bounded by \(C\exp(-c s^{-1/(n-1)})\) by the lower bound for the least physical phase. Their shell restrictions, after pullback and extension by zero, differ from \(\phi_i\) by at most \(C\sqrt{s}\) in \(H^1(V)\). Their remaining pieces outside \(W\) are the corresponding small multiples of the true host exterior field, uniformly bounded at unit amplitude in \(H^1(P)\) by exterior Mosco convergence and the variational estimate. The full pulled-back physical solutions \(F_i\), extended by zero through the rival, therefore have \(H^1(P)\) distance \(O(\sqrt{s})\) from \(\phi_i\mathbf1_V\).

The two smooth \(\partial_\nu\phi_i\) never vanish together on \(\partial V\). Choose smooth compactly supported \(b_i\) in \(P\) whose boundary restrictions are \(\partial_\nu\phi_i/\sum_\ell|\partial_\nu\phi_\ell|^2\). With \(v_T=v\circ T\), each \(b_i|v_T|\) is admissible in the full pulled-back rival equation. Insert \(\phi_i\mathbf1_V\) for \(F_i\) in this test, replace the coefficients by the Euclidean ones, and replace \(k^2\) by \(\mu\). The total error is \(O(\sqrt{s})\|v_T\|_{H^1(P)}\). Green's identity on \(V\) and summation over \(i\) give (6) for \(\operatorname{Tr}v_T\). The transfer to \(v\) uses \(\int_{\partial V}|v(Tp)-v(p)|^2\le C\epsilon\|\nabla v\|_{L^2(P)}^2\), by integrating on the transverse flow segments and then using density. The flow is identity near the edge of \(P\).

For any compact \(Q\Subset V\), \(\operatorname{cap}(K\cap Q)\le C_Qs\). In pulled coordinates either one of the two smooth eigenmodes has modulus at least a fixed \(c_Q>0\) on each patch of a finite cover of a slightly larger compact set. A fixed cutoff times \(\min(1,|\phi_i-v_i|/c_Q)\), with \(v_i\) its shell preimage, is one quasi-everywhere on the omitted material in the patch and has squared \(H^1\) norm \(O_Q(s)\). Return to original coordinates by the uniformly controlled flow. These interior cutoffs and separation outside \(\bar V\) give strong recovery for every \(H^1(P)\) function of zero \(\partial V\)-trace, by approximation on both sides. Equation (6) supplies the weak Mosco condition. Thus the rival spaces converge to the entire torus screen on every sequence with \(s\to0\).

With Newtonian capacity in any fixed normalization, there is also
\[
                         |\operatorname{cap}(K)-\operatorname{cap}(\bar V)|
                           \le C\sqrt{s}.                              \tag{7}
\]
The equilibrium \(e_K\) is between zero and one, equals one quasi-everywhere on \(K\), and has uniformly bounded energy by outer containment. Apply (6) to \(1-e_K\). The equilibrium of the smooth solid \(\bar V\) has bounded nonnegative surface charge density and total charge \(\operatorname{cap}(\bar V)\) in the energy normalization. Consequently \(\int\nabla e_V\cdot\nabla e_K\ge\operatorname{cap}(\bar V)-C\sqrt{s}\). Energy Cauchy–Schwarz gives the lower capacity bound, and \(K\subset T(\bar V)\) gives the upper bound by changing variables in the equilibrium trial; its energy changes by \(O(\epsilon)\). For the inner-only layout \(K\subset\bar V\), monotonicity supplies the upper bound directly.

## Trapping rivals made of finitely many star-shaped pieces

For each fixed \(N\), the explicit torus and its stated tubes have a common squeeze and threshold interval, uniformly in the stated incident cones, excluding **strictly buried** matching rivals made of at most \(N\) compact point-star-shaped pieces. The pieces may intersect and need no inradius or separation bounds. This follows from the full-screen and interior-capacity conclusions even if the union has an unbounded scattering resolvent.

Here is the geometric fact for any bounded \(C^2\) reference \(V\) in \(n\ge3\). There is an open wall patch \(\Gamma\) and \(c>0\) such that
\[
               (y-p)\cdot\nu_p\le -c|y-p|^2
                 \quad (p\in\Gamma,\ y\in\bar V).                    \tag{8}
\]
Take \(p_0\) maximizing distance from a fixed interior point \(o\). The enclosing ball of radius \(R=|p_0-o|\) gives (8) at \(p_0\) with \(c=1/(2R)\), and the local curvatures of \(\partial V\) there are strictly convex by the supporting sphere. On a smaller patch the local graph with uniform quadratic inward displacement gives (8) for \(y\) nearby, including interior points by the one-sided graph; compactness and the strict support inequality at \(p_0\) give it for \(y\) away from that patch.

Suppose full-screen matching rivals \(K_j\) exist at vanishing tolerances, with their capacities tending to zero on each interior compact. Choose a fixed small ambient neighborhood \(O\) of a point of \(\Gamma\) whose closure meets the wall only in a compact subpatch. A smaller compact subneighborhood already carries a uniformly positive rival capacity. Otherwise small-capacity cutoffs would approximate a smooth bump of nonzero wall trace strongly by tests vanishing on \(K_j\), contrary to weak Mosco convergence. The portion of this neighborhood separated from the wall by any fixed positive interior depth has capacity tending to zero; exterior containment handles the other side. By diagonal choice there are subsets of capacity bounded below with distances to the patch tending uniformly to zero. They may be taken compact, using inner approximation of Newtonian capacity. One of the \(N\) star pieces carries at least a fixed fraction of this capacity by subadditivity. Delete a ball of a fixed sufficiently small radius \(\delta>0\) about that piece's star center \(c_j\); a subset \(A_j\) of positive capacity remains. Thus \(|x-c_j|\ge\delta\) on \(A_j\).

Let \(p_x\in\Gamma\) be the nearest reference wall point to \(x\in A_j\). The centers \(c_j\) are within \(o(1)\) of \(\bar V\). Hence (8) and \(|x-p_x|=o(1)\) give
\[
                (c_j-x)\cdot\nu_{p_x}\le-c|c_j-x|^2+o(1)
\]
uniformly there. Let \(d_V\) be signed distance, negative inward. Its \(C^2\) norm is bounded on the chosen wall collar. For a sufficiently small fixed \(\theta>0\), the entire segment to \(x+\theta(c_j-x)\) stays in this collar, and Taylor's inequality gives
\[
 d_V(x+\theta(c_j-x))
      \le o(1)-c\theta |c_j-x|^2+C\theta^2|c_j-x|^2
      \le -c\theta\delta^2/3
\]
for all large \(j\). The resulting homothetic image of \(A_j\) belongs to \(K_j\) and lies in a fixed compact subset of \(V\). Its Newtonian capacity is \((1-\theta)^{n-2}\operatorname{cap}(A_j)\), contradicting interior capacity loss. Only one exposed patch was required, so global nonconvexity of the solid torus causes no problem. [Sphere version and Mosco framework](sphere-screen-threshold-audit.md)

### How many star-shaped pieces a match would cost

For the stated circle tubes in \(n\ge3\), any representation of a strictly buried match by \(N\) compact point-star-shaped pieces obeys
\[
                       N\ge c\,s^{-(n-1)/(n+3)} .                     \tag{9}
\]
In three dimensions the power is \(1/3\). This uses (6) as a quantitative estimate, together with the size of the first meridian mode throughout the material. Since \(h_1>0\) in the open meridian and vanishes simply on its boundary, \((\phi_1^2+\phi_2^2)^{1/2}\ge c\,\operatorname{dist}(x,\partial V)\) on \(V\). The \(H^1\) norm of the vector of its two shell approximation errors is \(O(\sqrt{s})\); its length is at least \(ct\) quasi-everywhere on \(K\) at depth \(t\) for \(t\ge C\epsilon\), allowing for the small outer flow. Truncating that length divided by \(ct\) at one, as a zero-extended Dirichlet test, gives
\[
                    \operatorname{cap}(K\cap \overline{V_{-t}})
                             \le Cs/t^2 .                              \tag{10}
\]
For \(W\subset V\) the flow and restriction \(t\ge C\epsilon\) are unnecessary.

Choose a fixed smooth nonnegative bump \(\eta\) supported near the globally exposed patch, with positive wall integral. Choose \(\delta=\gamma N^{-1/(n-1)}\) with \(\gamma>0\) sufficiently small. All centers together then cover at most a quarter of this wall integral by their \(2\delta\)-balls, since a fixed smooth surface has area \(O(\delta^{n-1})\) in every such ball. If \(\delta^2\le C_0\epsilon\), then \(N\ge c\epsilon^{-(n-1)/2}\), which suffices; take \(C_0\) sufficiently large in the other case. Let \(L_i\) be the part of piece \(i\) in \(\operatorname{supp}\eta\) at distance at least \(\delta\) from its own center. Its part at depth at least \(b\delta^2\) has capacity at most \(Cs/\delta^4\) by (10). The remaining part has signed distance at most \(O(\epsilon)\) and at least \(-b\delta^2\). Its ambient nearest boundary point is in the exposed patch. Inequality (8) gives
\[
                 (c_i-x)\cdot\nu_{p_x}
                   \le -c|c_i-x|^2+C(b\delta^2+\epsilon).
\]
With \(b\) sufficiently small and \(C_0\) sufficiently large, the fixed homothety in the previous proof sends this part to depth at least \(b\delta^2\) in the same piece. Its capacity is therefore also at most \(Cs/\delta^4\). Newtonian capacity is subadditive, so the union \(L=\bigcup_i L_i\) has capacity at most \(CNs/\delta^4\).

Let \(e_L\) be the equilibrium of \(L\) (the compact \(L_i\) can be used as defined). Its \(H^1(P)\) norm is bounded by \(C\sqrt{\operatorname{cap}(L)}\) by the homogeneous Sobolev inequality, and \(0\le e_L\le1\). Let \(\xi\) be the maximum of smooth cutoffs equal to one on the \(\delta\)-balls at all centers, zero off their \(2\delta\)-balls, valued in \([0,1]\). Its squared gradient integral is at most \(C N\delta^{n-2}\), by the pointwise gradient rule for a finite maximum. The function
\[
                      v=\eta(1-\xi)(1-e_L)
\]
vanishes quasi-everywhere on \(K\), since each material point in the bump lies in \(L\) or a center ball. When \(\operatorname{cap}(L)\) exceeds a fixed small constant, \(Ns/\delta^4\ge c\), which is (9). Otherwise the ordinary trace theorem makes the loss in the bump integral contributed by \(e_L\) at most one quarter, upon fixing this constant small enough. Thus \(v\) has wall integral at least a fixed positive number, and \(\|v\|_{H^1(P)}\le C(1+\sqrt{N\delta^{n-2}})\). Equation (6) forces \(1\le C\sqrt{s}(1+N^{1/(2(n-1))})\). For small \(s\) this already requires \(N\ge c s^{-(n-1)}\), more than (9).

Deleting just one small-capacity center ball after selecting a capacity-carrying piece gives the weaker power \((n-2)/(n+2)\). Testing the trace after removing all the small surface-area caps is what improves it. The exponent in (9) is a lower bound from this argument; its optimality for scattering has not been established.

## Full uniqueness in oblique directions and a curvature exclusion

Choose any compact set of directions in the stated pressure cones that avoids directions fixed by the circle action. One can take a small closed annular cone about the axis in dimension three. For every such **single** oblique direction, the results exclude matching rivals in the indicated classes regardless of location. Indeed the rotational reference has connected exterior nonzero set at every positive frequency for each such direction; the high azimuthal mode argument and its stability under a rough host squeeze give containment in the actual \(W\). Both the exterior argument and the positive volume of any putative bounded chamber persist along convergent sequences of frequency and direction. Compactness gives common tolerances. A contained competitor touching the connected host wall must share it by same-side contact propagation, and a connected rival exterior then forces equality. Every other match is strictly buried. At the exactly axial directions only the buried conclusion has been proved here. Near the oblique directions the common interval includes frequencies above the actual hosts' third Dirichlet levels after making the true squeeze smaller, by the two-sided eigenvalue bounds. [Oblique exterior paths and Mosco stability](../scratchpad/soft-rotational-squeezed-neighborhood.md) · [Same-side contact](../scratchpad/contact-audit.md)

In three dimensions the same oblique uniqueness holds for any fixed rival Willmore cap strictly less than \(8\pi^2/\sqrt3\) for this major-radius-two torus, with no genus bound. For strictly buried rivals the cap works on the full pressure cones, including axial incidence. In fact if a sequence of smooth rival walls \(\Sigma_j\) has uniformly bounded \(\mathcal W(\Sigma_j)=\tfrac14\int|\mathbf H_j|^2\), the [varifold argument for a complete screen](sphere-screen-area-willmore.md) applies to the torus. The required inputs have been proved above: full screen convergence, local interior capacity loss, outer confinement, and a smooth connected limiting surface. The area and first variation bounds from bounded support and bounded Willmore energy, the potential estimate removing interior mass, the nonvanishing by local monotonicity, constancy of integral multiplicity on the smooth surface, and evenness by the mod-two closure theorem all hold verbatim. For the final curvature estimate use \(L^2\)-mean-curvature lower semicontinuity: test first variation against smooth vector fields and use the variational characterization of its squared \(L^2\) norm. Every limiting varifold is \(m|\partial V|\) with \(m\) a positive even integer and has Willmore energy \(m\mathcal W(\partial V)\). For clarity the smooth torus with radii \(R,a\) has area \(4\pi^2Ra\); its principal curvatures have simultaneous-sign convention \(1/a,\ \cos t/(R+a\cos t)\) and area element \(a(R+a\cos t)\,dt\,d\theta\). Integration gives \(\mathcal W=\pi^2R^2/(a\sqrt{R^2-a^2})\). Thus the respective area and Willmore lower limits at \(R=2,a=1\) are \(16\pi^2\) and \(8\pi^2/\sqrt3\). The area estimate assumes bounded Willmore energy. The Willmore lower limit holds also without that auxiliary bound, by taking a bounded-energy subsequence if the liminf is finite.

One local condition on the **true** wall instead removes all rival restrictions on the same compact oblique cones. Require, on any one prescribed reference-wall patch, that the true wall be a single graph in a fixed real box, with uniformly bounded holomorphic extensions of the graph on a fixed complex polydisk. Elsewhere retain only the rough two-sided squeeze. If matching sequences existed as the tolerances vanished, the graph functions would converge on smaller complex polydisks to the reference graph, by the squeeze, normal families and uniqueness. In this chart the exterior host fields have a uniform local \(H^1\) bound by the rough-squeeze Mosco argument. Local analytic Dirichlet boundary estimates on smaller charts give a common spatial two-sided continuation collar with convergence there to the native torus field. The flattened coefficients have uniform ellipticity and factorial derivative bounds on the graphs, and the Dirichlet data are zero. [Local analytic continuation argument and Morrey–Nirenberg reference](clearance-to-uniqueness.md)

On a smaller wall patch some fixed real phase of the limiting conormal is bounded strictly away from zero; zero Cauchy data on the whole initial patch would contradict the incident plane. Along the shallow inward normals on a smaller patch the continued phase therefore has a strict one-sided sign for all large indices. No rival can first be met on such a normal segment: up to the first encounter its own total field agrees with the same continuation by analyticity from the outside, whereas it must vanish at the encounter. This gives a fixed ball crossing the limiting wall that is entirely free of the rival (the exterior part is free by containment). A smooth bump supported in this ball, nonzero on \(\partial V\), violates (6). Thus the near-torus one-wave theorem is unrestricted for these hosts in oblique directions, even if their walls have arbitrarily large slopes and curvatures away from the one controlled patch. For exactly axial directions the argument excludes every strictly buried rival. The patch is allowed to vary within the given holomorphic bound, including for analytic true walls.

**What worked.** The tube meridian provides a double threshold mode whose two components never vanish together in the material interior. This represents the lower ground exactly by bounded products and preserves the full rate for every phase. Their conormals also never vanish together, which tests the absolute value of every rival-admissible trace and gives the capacity rate. The opposing boundary signs follow from the measured wave's axial symmetry and continue to nearby single directions. **Where the estimate stops.** A general domain need not satisfy the pressure mismatch, and a higher threshold has additional lower-mode projections. An arbitrarily trapped buried rival might realize the required amplification and screen limit when no patch is controlled. The tube propagation example explains the exponent without prescribing any physical rival.
