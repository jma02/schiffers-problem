# Heat, capacity, and current prices for a bounded joint-fluid pocket

Let two nonempty \(C^2\) sound-soft generators at the same traveling plane wave and \(k>0\) have equal complex far fields. Write \(P_{12}\) for the union of bounded components of their joint exterior on which the fields have different analytic germs. For incomparable generators choose one unmatched physical nonzero chamber \(A\) from the first, and \(B\) from the second. They are bounded, connected, each has two independent Dirichlet eigenfunctions at \(k^2\) and a strictly lower ground eigenvalue, and \(A\cap B\subset P_{12}\). These facts are established by the [overlap identity](soft-overlap-volume-and-ambiguity.md). A bounded open test enclosure \(\Omega\) containing \(A\cup B\) can omit known solids, common chambers and regions certified absent from both. Sections 1 and 2 use no assumptions on the pockets' own eigenmodes. Sections 3 and 4 work directly on any individual bounded joint-fluid component \(P\), with its two physical fields \(U_1,U_2\).

## 1. Heat in the actual overlap

Let \(Z_D(t)=\operatorname{Tr}e^{t\Delta^D_D}\). For every \(t>0\),
\[
 Z_\Omega(t)+Z_{A\cap B}(t)\ \ge\ Z_A(t)+Z_B(t)>6e^{-k^2t}.                 \tag{1}
\]
For the first inequality extend every Dirichlet heat kernel by zero. For smooth relatively compact test domains \(A',B'\) with transverse boundaries, fix a positive initial smooth test supported in their intersection. In the intersection the difference of the four heat evolutions (the \(\Omega\) and intersection terms with plus signs) satisfies the heat equation with zero initial data. On either boundary it is nonnegative by ordinary domain monotonicity. The parabolic minimum principle gives the pointwise kernel inequality on the intersection, by approximation of the point source. If the source or observation point lies outside the intersection, ordinary domain monotonicity suffices. Integrate the diagonal. For general open sets exhaust \(A,B\) from within by increasing transverse smooth test domains. The increasing Dirichlet heat kernels converge to those of the open sets, also for the intersected exhaustion, by monotone convergence of the zero-trace form domains. The strict inequality in (1) uses the ground state below the two independent threshold modes. This is a deterministic inequality of heat kernels.

In particular
\[
 |P_{12}|\ge \sup_{t>0}(4\pi t)^{n/2}
                       (6e^{-k^2t}-Z_\Omega(t))_+ .
\]
If all possible mismatch locations on a branch are contained in a comparison open set \(L\), a time with \(Z_\Omega(t)+Z_L(t)\le 6e^{-k^2t}\) rules out incomparability. Then a prescribed solid volume makes the remaining candidates unique, since distinct nested regular open solids have different volumes. The criterion uses the entire spectrum of the known mismatch enclosure and is independent of whether that enclosure contains a Dirichlet mode at \(k^2\). When using measured multiroom decompositions, pairwise comparison only requires the stated containment for the two selected chambers and their overlap.

For explicit spectral arithmetic take \(n=2,k=1\); choose a rectangle \(\Omega\) of sides \(30.1\pi,\pi/\sqrt{0.99}\), with \(L\) a rectangle of sides \(6\pi,\pi/\sqrt{0.99}\). The lowest three eigenvalues of \(\Omega\) are below one, and the fourth is above it, so it is a one-packing enclosure in the sense of the overlap note. Its area exceeds 298, while two elementary chamber-volume charges sum to less than 73. Even the area of \(L\) exceeds 59. Nevertheless at \(t=50\), separation of variables gives
\[
 e^{50} Z_\Omega(50)<5.40,\qquad e^{50}Z_L(50)<0.42.
\]
For side \(c\pi\) the normalized trace equals \(e^{1/2}(\sum_{m\ge1}e^{-50m^2/c^2})(\sum_{j\ge1}e^{-49.5(j^2-1)})\). The [exact arithmetic check](pocket-heat-check.py) bounds those sums, including both tails. This is a comparison-geometry example; it does not posit an actual nonunique physical datum or assert that an unknown branch has this mismatch localization.

One **individual** mismatching pocket must also carry a mode at an explicit scale, even with no assumed information on the pockets' sizes or locations. If \(\delta=6-e^{k^2t}Z_\Omega(t)>0\), then for every \(0<s<t\) there exists a component \(P\subset P_{12}\) with
\[
 \lambda_1^D(P)
 <\frac{k^2t+\log\!\left(|\Omega|/(\delta(4\pi s)^{n/2})\right)}{t-s}.      \tag{1a}
\]
Indeed write \(\ell=\inf_P\lambda_1(P)\); Dirichlet monotonicity on the pieces of \(A\cap B\) gives \(Z_{A\cap B}(t)\le e^{-(t-s)\ell}Z_{A\cap B}(s)\le e^{-(t-s)\ell}|\Omega|(4\pi s)^{-n/2}\). Now use the strict inequality in (1), which also permits choosing an actual component from the infimum. Faber–Krahn bounds the volume of that individual pocket from below by \(\omega_n(j_{n/2-1,1}/\sqrt{\lambda_1(P)})^n\). In the rectangle just tested use \(s=1,\ |\Omega|<300,\ \delta>0.60\): some mismatch pocket has \(\lambda_1<1.10\) and area \(>16.5\). More generally take sides \(3.01\pi/\sqrt{\varepsilon},\pi/\sqrt{1-\varepsilon}\), \(k=1\), \(t=1/(2\varepsilon)\). For all sufficiently small \(\varepsilon>0\), this enclosure still has three eigenvalues below one and normalized trace less than \(5.40\) (the longitudinal sum is fixed and the transverse factor tends to one). Its area grows as \(\varepsilon^{-1/2}\), but (1a) requires a single pocket with \(\lambda_1<1+O(\varepsilon\log(1/\varepsilon))\). Thus arbitrarily many subwavelength pockets with thresholds uniformly above the physical one cannot supply the discrepancy in this one-packing regime.

**Worked.** Placing the cost in the heat trace of the overlap retains information lost in the volume of a long region. The individual-pocket estimate also prevents the whole deficit from being split among many high-energy pockets. **Limit.** For other enclosures the right side after subtracting \(Z_\Omega\) can be nonpositive at every time.

## 2. A positive capacity charge at a strict sixth-eigenvalue gap

Suppose \(\lambda_6^D(\Omega)>k^2\). Use global Bessel capacity \(\operatorname{cap}_1(S)\) with energy \(\int_{\mathbb R^n}(|\nabla\psi|^2+\psi^2)\) and cutoffs at least one near \(S\). Every intersecting pair \(A,B\) above has \(\operatorname{cap}_1(A\cap B)\ge c_*>0\), where one can take any \(c_*\) with \(M\sqrt{c_*}<1\) and
\[
 \frac{k^2}{1-M\sqrt{c_*}}+
 \frac{M^2c_*}{(1-M\sqrt{c_*})^2}<\lambda_6^D(\Omega),
 \qquad
 M=e^{n/4}(2\pi n/k^2)^{-n/4}.                                            \tag{2}
\]
Indeed on the entire spectral subspace below or at \(k^2\) on \(A\),
\(\|u\|_\infty\le M\|u\|_2\). Write \(u=e^{-tL}e^{tL}u\) with \(L=-\Delta^D_A\); the semigroup norm \(L^2\to L^\infty\) is at most \((8\pi t)^{-n/4}\) by the free heat kernel, and use \(t=n/(4k^2)\). Cut out a cutoff \(0\le\psi\le1\) of energy \(c<c_*\) for \(A\cap B\), and write \(\eta=1-\psi\). For a unit vector from the first three eigendirections of \(A\),
\[
 \|\eta u\|_2\ge1-M\sqrt c,\qquad
 \|\nabla(\eta u)\|_2^2
 =\int \eta^2 u L u+\int u^2|\nabla\eta|^2
 \le k^2\|\eta u\|_2+M^2c .
\]
Thus this compressed three-plane has Rayleigh quotients bounded by the left side of (2). Its zero extensions are orthogonal in both \(L^2\) and energy to the first three modes in \(B\), since the compressed functions vanish on the open intersection and outside \(A\). Together the six vectors contradict min–max on \(\Omega\). The argument does not require the cut chambers to remain connected. A certified small-capacity enclosure for every possible joint pocket therefore also enforces comparability. It applies, for example, to any finite union of trial disks with sufficiently small summed logarithmic capacity in a fixed ball, using ordinary radial cutoff energies.

**Worked.** The whole spectral plane has a universal \(L^\infty\) bound even on irregular chambers. A cutoff need only be paid on one of the two sides. **Limit.** Packing number one alone need not imply the strict sixth-eigenvalue gap; (2) is stated with the actual spectral assumption.

## 3. Exactly uniform angular current for real quadratures

Let \(u=\Re(\alpha U_1)\), \(v=\Re(\beta U_2)\) for arbitrary nonzero complex constants. On every point of \(\partial P\), at least one is zero, because some physical wall owns that point and the two separate physical fields extend continuously from \(P\) to its closure. On any connected sign component \(C\subset P\) of \(uv\ne0\), replace \(u,v\) by their positive signed versions. Write
\[
 \rho^2=u^2+v^2,\qquad \theta=\arctan(v/u)\in(0,\pi/2),\qquad
 J=\rho^2\nabla\theta=u\nabla v-v\nabla u .
\]
Helmholtz gives \(\operatorname{div}J=0\). A stronger statement than net flux cancellation is
\[
              \theta_\#(\rho^2|\nabla\theta|^2\,dx|_C)=c_C\,d\vartheta
                         \quad (0<\vartheta<\pi/2).                          \tag{3}
\]
To see this, use \(h(\theta)\chi_\varepsilon(\rho)\) as a divergence test, where \(h\) is compactly supported inside the angle interval and \(\chi_\varepsilon\) rises from zero to one on \((\varepsilon,2\varepsilon)\) with slope \(O(1/\varepsilon)\). For fixed \(\varepsilon\) this test is compactly supported in \(C\), by the boundary alternatives. Since \(\rho|\nabla\theta|\le|\nabla(u,v)|\), the cutoff error is bounded by a constant times \(\int_{C\cap\{0<\rho<2\varepsilon\}}|\nabla(u,v)|^2\to0\). The resulting pushforward finite measure annihilates all \(h'\), proving (3). Unless \(v\) is a constant multiple of \(u\) on \(P\), continuation gives \(c_C>0\) on **each** sign component. Consequently its ratio \(v/u\) assumes every value in \((0,\infty)\) there. An integration over one angular subinterval yields the same current per radian as any other subinterval, including when portions of the pocket wall are inaccessible.

For every \(m\ge1\), \(w_m=\rho\sin(2m\theta)\) belongs to \(H^1_0(C)\), by its zero boundary values, bounded gradient and level truncation. Inside \(C\) the polar form of Helmholtz gives
\[
 (-\Delta-k^2)w_m=(4m^2-1)|\nabla\theta|^2 w_m .
\]
The self-energy identity follows by testing with \(\operatorname{sgn}(w_m)(|w_m|-\varepsilon)_+\) and letting \(\varepsilon\downarrow0\); the potential times \(w_m^2\) is integrable by (3). Polarization on the compactly supported level truncations of \(w_j\) gives the mixed identity as well, with \(|\nabla\theta|^2|w_iw_j|\) integrable. In particular (3) gives
\[
 \int_C(\nabla w_i\cdot\nabla w_j-k^2 w_iw_j)
        =\delta_{ij}(4i^2-1)c_C\,\pi/4 .
\]
For \(m=1\) this yields the lower current price
\[
 3\int_C \frac{u^2v^2\,|u\nabla v-v\nabla u|^2}{(u^2+v^2)^3}
 \ \ge\ (\lambda_1^D(C)-k^2)\int_C \frac{u^2v^2}{u^2+v^2}.                 \tag{4}
\]
Thus subcritical pocket lobes with nonzero recorded overlap intensity force a quantitative disagreement in the projected currents. On a lobe where \(|\nabla\theta|\le L\), the first \(j\) test functions yield \(\lambda_j^D(C)\le k^2+(4j^2-1)L^2\), by weighted sine orthogonality and min–max. The tests are independent by (3). Measured Gram integrals of the \(w_m\) give sharper finite-mode tests.

A polynomial alternative works directly on all of \(P\). The four products \(u_a v_b\) of the two real phase bases lie in \(H_0^1(P)\) and span dimension at least three. On a patch with the two denominators nonzero, divide by \(u_1v_1\). For nonconstant analytic ratios \(f=u_2/u_1,g=v_2/v_1\), the four functions \(1,f,g,fg\) span at least three: if \(g\) were nonconstant affine in \(f\), \(fg\) would contain the independent quadratic. For any single product, testing against \(uv^2\) and \(vu^2\), both zero-trace, gives the exact formula
\[
 3\int_P|\nabla(uv)|^2=4k^2\int_P u^2v^2+\int_P |v\nabla u-u\nabla v|^2 .
\]
The Ritz matrices of the four products directly bound the first three eigenvalues of the pocket, even if the real phase spaces do not meet. These formulas do not assert low eigenvalues at the physical frequency without a verified estimate.

**Worked.** A bounded pocket admits intrinsic conserved fluxes and finite energy comparisons from both proposed continuations. Sign lobes confining a ratio to a proper angular interval cannot occur unless the quadratures are proportional. **Limit.** The [rectangular local model](incompatible-pocket-index.md) has complementary soft arcs and can have arbitrarily high first eigenvalue. Large angular gradients supply the required current. A local model does not certify a physical collision.

## 4. Critical crossings and an obstruction specific to a physical plane wave

On a bounded component \(D\) of the intersection of \(P\) with an affine two-plane, the map \(x\mapsto(u(x),v(x))\) sends its boundary into the coordinate cross. A boundary point of such a slice component cannot be interior to \(P\). Its Brouwer degree at any pair of nonzero target values is zero by contraction along the cross to the origin. Hence every regular fiber at such a target has equal numbers of positive and negative oriented crossings on the slice. A single transverse crossing always forces another preimage in the same slice component, even if other preimages are critical, by local degree/excision. In dimension two this applies to \(P\) itself; the area formula also gives zero integral of the signed Jacobian there. In arbitrary dimension all regular simultaneous levels \(u=a,v=b\) for \(ab\ne0\) are compact interior codimension-two manifolds. At every regular level \(u=a\ne0\) on which \(v\) takes a nonzero value, \(|v|\) attains a positive maximum on that level *inside* \(P\); its frontier values would otherwise have \(v=0\). At such a maximum \(\nabla v\) is parallel to \(\nabla u\).

For a physical nonempty one-plane soft scatterer, **no** nonzero real quadrature \(u\) satisfies \((D^2u\,\nabla u)\wedge\nabla u=0\) identically on any open exterior set. Otherwise analyticity propagates it to the connected exterior. Write \(u=\Re(\alpha e^{ikd\cdot x})+\Re(\alpha w(x))\) with outgoing far field \(F\). On a ray \(x=r\omega\) choose \(\beta=d\cdot\omega\) irrational with \(0<|\beta|<1\). Select an unbounded sequence of radii at which the incident cosine has zero value and a fixed nonzero signed gradient \(s d\). Its incident Hessian vanishes. The factors \(e^{ikr}\) at these regularly spaced radii are dense on the circle since \(1/\beta\) is irrational. Write \(p=(n-1)/2\). The differentiated outgoing expansion reads
\[
 D^2u=-k^2 r^{-p}\Re(\alpha e^{ikr}F(\omega))\,\omega\otimes\omega
             +O(r^{-p-1}),\qquad \nabla u=s d+O(r^{-p})
\]
on that sequence. Substitution in the asserted wedge identity gives
\(\beta\,(\omega\wedge d)\Re(\alpha e^{ikr}F(\omega))=o(1)\). Density on the circle forces \(F(\omega)=0\); density of the rays and continuity force \(F\equiv0\). Rellich then gives the incident plane wave as the total, contrary to a nonempty Dirichlet boundary. This argument uses deterministic density of an irrational rotation, with any chosen one prescribed direction.

Consequently, on any component where nonzero real phases of the two physical branches have \(\nabla u\wedge\nabla v\equiv0\), one must have \(v=cu\) for a real constant \(c\). On a regular patch write \(v=f(u)\). If \(f''\ne0\) somewhere, the two Helmholtz equations give \(|\nabla u|^2=k^2(uf'-f)/f''\) on a smaller patch. Differentiating contradicts the preceding physical wedge obstruction. Otherwise \(f\) is affine and the constant term vanishes by Helmholtz; continue the equality. This proof avoids any classification of isoparametric hypersurfaces. The related condition \(|\nabla u|^2=b(u)\) is standard in [Wang's treatment of transnormal functions](https://gdz.sub.uni-goettingen.de/fulltext/PPN235181684_0277/00000645?_format=xml).

In the rank-zero phase-intersection case identified in the [pocket index test](incompatible-pocket-index.md), every nonzero real cross-pair thus has full differential rank on an open dense subset, yet it must lose rank inside the pocket as above. In two dimensions its Jacobian must attain both signs: choose a regular nonaxis projected value near a full-rank point and use degree cancellation. In every dimension a hypothetical complete pocket on which two recovered real gradients stay in separated fixed cones making a nonzero signed planar minor everywhere is excluded, by slicing through a nonaxis full-rank point. This phase test is independent of the frequency index and of the outward normals of inaccessible faces.

**Worked.** A freely prescribed local pair can have functionally dependent gradients. The single traveling incident wave and its outgoing radiation exclude this degeneracy for two independent physical quadratures. Combined with degree zero it gives an orientation or repetition check on any proposed pocket. **Limit.** Neither high-index enclosures nor arbitrary changing-orientation continuations are excluded by these tests alone.
