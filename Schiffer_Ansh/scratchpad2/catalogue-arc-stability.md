# Quantitative angular selection and stability at the actual incident wave

The [compact incidence-catalogue theorem](incident-catalogues-and-crossing-budget.md) gives qualitative selection of one wave. The [angular jet theorem](../scratchpad/soft-incidence-jet-separation.md) bounds the order of a collision for a fixed pair but leaves its norm constant pair-dependent. The experiments below separate that issue from the size of the catalogue.

## 1. A finite grid of directions with an explicit far-field margin

Fix a frequency, and \(P\ge1\) specified pairs of known planar soft obstacles in \(B_R\). For a finite list of \(n\) candidate shapes and unknown truth in the list, put \(P=\binom n2\); against a known truth it suffices to use just the comparison pairs. Let \(G_i(\theta)\) be the full complex far-field difference of pair \(i\) at incidence \(d=(\cos\theta,\sin\theta)\), in the Hilbert receiver space \(H=L^2(A)\) on a fixed nonempty open arc or the full receiver circle. Choose a positive verified lower bound \(s\le\min_i\sup_\theta\|G_i(\theta)\|_H\). An all-incidence, aperture-restricted kernel RMS lower bound suffices. For a finite list of distinct pairs this spread is positive by analyticity in receiver angle and full-kernel uniqueness; a numerical guarantee needs its magnitude.

For each obstacle use any upper bound on the norm of its linear incident-to-scattered-far map on \(H\) when the empty-space incident field on \(B_R\) has norm \(\sup|v|+R\sup|\nabla v|\). A fixed smooth obstacle has such a bound by its boundary trace estimate and the exterior Dirichlet resolver; the [forward inverse certificate](../scratchpad/finite-shape-column-separation.md) gives one way to certify it. Let \(M\) bound the sum of the two gains in every pair, and set \(\rho=kR\). On both incidence lines \(|\operatorname{Im}\theta|=u\), the entire plane waves have modulus at most \(e^{\rho\sinh u}\) in \(B_R\) and dimensionless gradient at most \(\rho e^u\) times this number. Thus every \(G_i\) has \(H\)-norm at most
\[
                          H_u=M(1+\rho e^u)e^{\rho\sinh u}.
\]
For its incidence Fourier truncation \(P_{i,L}\) to \(|m|\le L\), contour displacement and the geometric series give
\[
                         \|G_i-P_{i,L}\|_\infty\le
                          T_L=\frac{2H_u}{e^u-1}e^{-Lu}.
\]

Inside any prescribed open incidence arc fix a closed subarc of length \(0<a\le\pi\) in radians. Define
\[
 B=\frac{2\pi\exp(1)P}{a},\qquad
 u=2\log B+\log2,\qquad
 L=\max\!\left(1,\left\lceil\log_2
                  \frac{16H_u}{s(e^u-1)}\right\rceil\right),\qquad
 \eta=\frac{s}{2B^{2L}} .
\]
Among its \(2LP+1\) equally spaced nodes, including the endpoints, at least one single incidence satisfies \(\|G_i\|_H>\eta\) for every comparison. Indeed if every node had a pair at most \(\eta\), one pair would be small on \(n+1\) distinct nodes with \(n=2L\). In their order the angular gaps are at least \(\Delta=a/(nP)\). The polynomial \(e^{iL\theta}P_{i,L}(\theta)\) in \(e^{i\theta}\) has degree \(n\) and is vector-valued. Lagrange interpolation at these nodes gives a whole-circle norm bound \(B^n(\eta+T_L)\): denominators in term \(j\) are at least \((2\Delta/\pi)^n j!(n-j)!\), numerators at most \(2^n\), and \(n!\ge(n/\exp(1))^n\). Since \(B^{2L}T_L\le s/8\), the resulting bound on \(\|G_i\|_\infty\) is at most \(3s/4\), contradicting its prior spread.

Maximizing the minimum pair distance over this fixed grid selects a direction using the candidate forward models. A measurement error of less than \(\eta/2\) in \(H\) then allows unique nearest-pattern classification. The estimate controls finite pairs supplied before the incidence is chosen. Counting a compact family's *exact returning* rivals does not count all its near matches. The grid guarantee does not confer that margin on a different already-measured direction.

## 2. A physical obstruction with two shapes, no exceptional angles and macroscopic distance

Fix \(0<kR<j_{0,1}\). Compare the filled disk \(D=\overline B_R\) with a connected smooth Jordan belt \(K_\epsilon\Subset B_R\). Let its radii be \(R-3\epsilon\) to \(R-\epsilon\) except for a single radial gap of angular width \(2\epsilon/R\); smooth the four corners within \(O(\epsilon)\) neighborhoods and preserve a positive gap. Then \(d_H(K_\epsilon,\partial B_R)\to0\) and \(d_H(K_\epsilon,D)\to R\). No incidence matches these two shapes. A match would give nontrivial Dirichlet eigenfunctions on \(B_R\setminus K_\epsilon\) at \(k^2<\lambda_1(B_R)\), against domain monotonicity. Yet
\[
              \sup_{d\in S^1}\|F_{K_\epsilon}(\cdot,d)-F_D(\cdot,d)\|_{H}
                                    \longrightarrow0 .
\]
Indeed, with a fixed outer reporting disk and the variational exact outgoing radiation condition, planar Dirichlet Mosco convergence for complements with bounded component count yields the limiting exterior-disk scattering and a decoupled interior disk with zero Dirichlet data. The interior has no resonance at \(k\), so the limiting homogeneous problem is unique on both pieces. Compactness, the outer-boundary Gårding estimate and the free outer collar then give convergence of far fields for every sequence \(d_\epsilon\to d\), proving the supremum statement by compactness of the incidence circle. [Detailed related sealed-wall convergence proof](../scratchpad/filled-wall-limit-resonant-band.md)

Each pair alone is a compact, zero-dimensional, regular analytic shape catalogue. Thus cardinality, a fixed reporting diameter, fixed frequency, macroscopic filled-Hausdorff separation, and even an empty exceptional-angle set do not supply a uniform positive signal margin. This example varies the catalogue and loses uniform wall reach. A fixed compact regular family with a fixed spatial-resolution cutoff has the qualitative positive margins of the incidence-catalogue theorem.

## 3. Local Lipschitz stability at every actual direction in regular material charts

Let the catalogue be a compact semianalytic set in finitely many finite-dimensional charts of admissible planar sound-soft shapes. Assume its regular material embeddings extend analytically in parameters into \(C^2\) to neighborhoods of the compact sets. Parameters may be redundant, and their map to distinct footprints need not have injective derivative. Fix a spatially \(C^2\) true footprint \(D\), a compact positive frequency interval \(I\) and a nonempty open receiver arc \(A\). There are \(c,r>0\) such that every catalogue member with \(d_H(K,D)<r\), every \(k\in I\), and every actual incidence \(d\) satisfy
\[
       \|F_K(\cdot,d,k)-F_D(\cdot,d,k)\|_{L^2(A)}
                                      \ge c\,d_H(K,D).                      \tag{1}
\]
If the family omits \(D\), compactness gives a positive minimum geometric distance and the local statement is vacuous. Otherwise work near a parameter representing \(D\).

**Resolution of the full-kernel norm.** Fix any auxiliary frequency \(\kappa>0\). Let \(\mathcal G(x)\) be the difference from \(D\) of the full complex far kernel at \(\kappa\), valued in \(L^2(S^1\times S^1)\). It is analytic in the raw material chart. The scalar \(J(x)=\|\mathcal G(x)\|^2\) vanishes precisely at footprints equal to \(D\), by full-data uniqueness. This is a comparison of known forward models; the measured data in (1) use a single direction. Resolve \(J\) over a compact chart by principalization of a real-analytic function, giving \(J\circ\pi=u(y)y^{2\nu}\) in finitely many precompact subcharts with \(u>0\). Omit components with \(J\) identically zero. The Hilbert-valued difference factors as \(\mathcal G\circ\pi=y^\nu G_*(y)\), with analytic \(G_*\) and \(\|G_*\|=\sqrt u\). Indeed along one coordinate the norm estimate forces all Taylor coefficients below its indicated order to vanish. Divide successively on the dense set where previous factors are nonzero and extend by continuity. [Related resolution for normalized data secants](../scratchpad/one-column-singular-model-norming.md)

**Resolution of the physical normal velocities.** Write the moving material embedding as \(X(y)=X_{\pi(y)}\), and denote its unit outward normal in fixed material coordinates by \(n(y)\). For each divisor coordinate with \(\nu_i>0\), the scalar normal speed \(a_i(y)=\partial_i X(y)\cdot n(y)\) is analytic into \(C^1\) on the fixed reference wall. The normal is obtained by rotating the tangent and dividing by its nonzero length. The same argument in higher dimensions uses the normalized normal-area vector in fixed charts. Write \(B_{\rm all}(y)\) for the full-kernel shape derivative at \(\kappa\) applied to a normal speed in these fixed coordinates. Write \(B_{d,k}(y)\) for the single incidence and aperture derivative. Both are continuous in the base wall and normal speed. Indeed their boundary load is \(-v\,\partial_\nu U\) in material coordinates and the fixed-domain exterior solver depends continuously on the \(C^2\) chart. Every \(B_{d,k}(y)\) is injective on real \(C^1\) speeds. Zero aperture data give zero outgoing derivative field by analytic receiver continuation and Rellich. The conormal of the true traveling-wave total is nonzero on a dense subset of every wall component by boundary Cauchy uniqueness. Thus its product with \(v\) vanishes only for \(v=0\). Continuity in incidence gives injectivity also in the full-kernel Hilbert norm.

The chain rule gives \(\partial_i(\mathcal G\circ\pi)= B_{\rm all}(y)a_i(y)\). The left side is divisible by \(y^{\nu-e_i}\). The speed has the same divisibility, \(a_i=y^{\nu-e_i}v_i(y)\) with analytic \(C^1\)-valued \(v_i\). To verify this fix all coordinates except \(y_j=t\), away from the other divisors. If \(a_i\) had a first nonzero coefficient of order less than \(\nu_j-\mathbf 1_{j=i}\) in \(t\), the continuous operator \(B_{\rm all}\) at \(t=0\) would transmit that coefficient to a nonzero coefficient of the same order, by its injectivity. This contradicts divisibility of the data derivative. Taylor division in each coordinate and continuity across the remaining divisors prove the claim. Off the divisors cancellation of the common monomial now gives
\[
       B_{\rm all}(y)v_i(y)=\nu_i G_*(y)+y_i\partial_iG_*(y).
\]
The identity extends by continuity, so \(v_i(y_0)\ne0\) at every \(y_0\) with \(y_{0,i}=0\), including intersections of exceptional divisors.

**Integration from the matching wall.** Around such a point use rectangular coordinates and let \(y(s)\) replace \(y_i\) by \(s y_i\), \(0\le s\le1\), keeping other coordinates fixed. The wall at \(s=0\) is \(D\) because \(J=0\). Integrating the single-column shape derivative gives, wherever \(y^\nu\ne0\),
\[
 \frac{F_{K_y}(\cdot,d,k)-F_D(\cdot,d,k)}{y^\nu}
    =\int_0^1 s^{\nu_i-1} B_{d,k}(y(s))v_i(y(s))\,ds .
\]
The right side is continuous in \(y,k,d\). At \(y_i=0\) its value is \(B_{d,k}(y)v_i(y)/\nu_i\ne0\). Compactness yields a common positive norm bound near the lifted matching set for every \((k,d)\in I\times S^1\).

The same coordinate path gives \(d_H(K_y,D)\le C|y^\nu|\). To see this, transport labels along the moving rim by the compensating tangential velocity: in material coordinates solve \(\dot p=-(D_pX)^{-1}\operatorname{pr}_{T}\dot X\). This is a \(C^1\) spatial vector field on the compact reference wall. Along the transported labels the physical velocity is exactly its normal component, with norm bounded by \(|y_i|\|a_i(y(s))\|_\infty\). It extends to an ambient isotopy with the same speed bound by extending this velocity constantly along short normals to each rim and tapering by a cutoff in a tubular neighborhood. The ordinary differential equation for this extended field carries each filled solid along the prescribed boundary path. Integrating the norm gives the claimed \(C|y^\nu|\) displacement. Equivalently the estimate follows by a signed-distance comparison along the smooth moving walls with the same normal-speed bound. Finite covering of the lifted matching set and properness of the resolution now prove (1). No high spatial derivatives of the \(C^2\) footprint, or analytic dependence of a normal-graph reparametrization, enter this proof.

At any actual direction where \(D\) alone gives its column, compactness extends (1) globally about \(D\) on this catalogue. At an exceptional measured direction fix instead the finite set \(\mathcal F\) of footprints giving the measured column, including \(D\). Applying (1) separately at each catalogue footprint in the fiber and compactness away from their neighborhoods gives
\[
 \|F_K(\cdot,d,k)-F_D(\cdot,d,k)\|_{L^2(A)}
             \ge c_{D,k,d}\min_{D'\in\mathcal F}d_H(K,D').
\]
That estimate controls spatial distance to the actual fiber with exponent one. It cannot distinguish members of the same fiber.

The estimates can also use finitely many deterministic real readings of the one column. For a fixed truth and a \(p\)-parameter catalogue the [normalized-data sampling argument](../scratchpad/one-column-singular-model-norming.md) needs \(p+1\) real point quadratures at the fixed wave, or \(p+3\) uniformly on a planar compact frequency-and-incidence band, from any prescribed receiver arc. Its hypotheses here are analytic dependence of the far kernels in the compact nuisance charts and analytic dependence on receiver angle, both already used above. The true shape is the zero-parameter member of this comparison. That norming theorem transmits (1) and the distance-to-fiber estimate to the sampled data using a constant depending on the selected receivers.

## 4. One angle on an arc for a continuous catalogue at every spatial resolution

Fix \(k>0,D,A\) and a compact semianalytic comparison family as in the incidence-catalogue theorem. Let \(Z\subset S^1\) denote the finite set of angles returning an inequivalent footprint. There are model-dependent constants \(c>0\), \(m\ge1\) such that every candidate \(K\) and every prescribed direction \(d\) satisfy
\[
       \|F_K(\cdot,d)-F_D(\cdot,d)\|_{L^2(A)}
             \ge c\,d_H(K,D)\,\min(1,\operatorname{dist}_{S^1}(d,Z))^m .       \tag{2}
\]
Use factor one when \(Z\) is empty. In particular the estimate uses a single direction and a single fixed receiver aperture at all spatial resolutions.

To check the subanalytic step without assuming the Hausdorff metric is subanalytic for smooth spatial rims, use the known full-kernel energy
\[
 J(x)=\int_{S^1}\int_A |F_{K_x}(\omega,d)-F_D(\omega,d)|^2\,d\omega\,dd .
\]
It is real analytic in model parameters, and vanishes exactly at the true footprint by angular analyticity and full-kernel uniqueness. By compactness choose \(\epsilon>0\) so that \(J<2\epsilon\) puts the footprint inside the uniform neighborhood (1). There is no inequivalent exact return anywhere in this neighborhood. For \(J\ge\epsilon\) minimize the squared aperture discrepancy as a function of \(x\) on this fixed compact semianalytic parameter set. The resulting continuous nonnegative function \(g(d)\) is globally subanalytic on the circle by proper restricted-analytic projection. Its zero set is \(Z\). If this comparison set is empty or \(Z\) is empty, compactness gives the statement directly. Otherwise the one-dimensional Łojasiewicz inequality gives \(\sqrt{g(d)}\ge c_1\min(1,\operatorname{dist}(d,Z))^m\) for some integer \(m\). Because all footprints lie in a common bounded ball, this inequality implies (2) on the separated comparison set. On \(J<2\epsilon\) use (1).

If \(\#Z\le M_Z\), take \(M_Z+1\) midpoint nodes of equal subintervals in a closed prescribed arc of length \(a\le\pi\). Each exceptional point is within strictly less than \(a/[2(M_Z+1)]\) of at most one node. One node therefore has the global comparison margin in (2) with angular factor at least \(\min(1,a/[2(M_Z+1)])^m\). This is a catalogue selection step before taking any observation. At an already fixed angle a positive global constant about the truth follows from its own distance to the exceptional set, or from (1) locally without angular information. At an actual exceptional angle the finite-fiber estimate in §3 remains available. None of the exponents or prefactors in (2) is fixed by catalogue cardinality. In contrast §1 supplies explicit constants for a finite list with a certified full-kernel spread and a forward gain.

## 5. A physical sufficient test for the angular exponent

At a returning angle \(\theta_0\), let \(L\ne D\) be a matching footprint. Its fixed-pair discrepancy against \(D\) has first nonzero angular coefficient \(b\,t^j\) in the receiver Hilbert space, \(t=\theta-\theta_0\), \(b\ne0\). It is obtained from the two forward models with the \(j\)-th derivative of the incident plane wave. The fixed-pair angular jet theorem gives a spectral upper bound on \(j\).

Apply the §3 construction about \(L\). On a lifted chart meeting a divisor \(y_i=0\) we have \(F_{K_y}(\cdot,\theta)-F_L(\cdot,\theta)=y^\nu C_i(y,\theta)\), where the integral defining \(C_i\) in §3 is continuous and \(C_i(y,\theta_0)=B_{\theta_0,k}(y)v_i(y)/\nu_i\ne0\) on \(y_i=0\). Let \(V\) be the finite union of the compact sets of limits of \(\operatorname{sign}(y^\nu)C_i(y,\theta_0)\) as inequivalent candidates approach this lifted matching set in its selected coordinate boxes. For an isolated \(L\) use the cone \(\{0\}\). A sufficient test on the side \(\sigma\in\{1,-1\}\) is
\[
            -\sigma^j b\ \notin\ \{av:a\ge0,\ v\in V\}\cup\{0\}.            \tag{3}
\]
At a passing side, all nearby candidates satisfy \(\|F_{K_y}(\cdot,\theta_0+t)-F_D(\cdot,\theta_0+t)\|\ge c(|y^\nu|+|t|^j)\) for small \(\sigma t>0\). Indeed the total discrepancy is \(y^\nu C_i(y,\theta_0+t)+t^j b+O(|t|^{j+1})\). After division by \(|y^\nu|+|t|^j\), every limiting leading expression belongs to \(\{a v+(1-a)\sigma^j b:0\le a\le1,\ v\in V\}\), a compact set omitting zero by (3) and §3. When all local comparison footprints equal \(L\), its fixed-pair jet suffices by itself. Running (3) at each returning footprint gives local angular exponent \(\max_L j_L\) on any passing side, using compactness of the remaining comparisons and (1) at the truth. When the cone contains the cancelling coefficient, this first-order test leaves the optimized exponent undetermined. Computing the test uses the specified forward models.

## 6. An explicit single-column calibration at every frequency

Consider disks with known center and unknown radius \(r\in[r_0,R]\), \(0<r_0<R\), and fix any \(k>0\) and any actual incidence. Translate the center to the origin, undoing the known translation phase on the observed far field. With the convention \(U^s\sim r_{\rm obs}^{-1/2}e^{ikr_{\rm obs}}F\), the receiver Fourier coefficient of order \(m\) equals \(\sqrt{2/(\pi k)}e^{-i\pi/4}e^{-im\theta}a_m(r)\), where \(a_m=-J_m(kr)/H_m^{(1)}(kr)\). Choose \(m=\max(1,\lceil kR\rceil)\). The regular radial ODE \((rJ')'=(m^2/r-k^2r)J\) and its positive initial Frobenius term give \(J_m(kr)>0\) up through \(R\). Thus \(\phi(r)=\arg H_m^{(1)}(kr)\) stays in \((-\pi/2,\pi/2)\). The Wronskian gives \(\phi'(r)=2/(\pi r|H_m^{(1)}(kr)|^2)>0\). Set \(\gamma=\phi(R)-\phi(r_0)<\pi\). The formula \(a_m=-(1+e^{-2i\phi})/2\) yields the explicit bound
\[
 |a_m(r_2)-a_m(r_1)|\ge
     \frac{\sin\gamma}{\gamma}
       \min_{r_0\le r\le R}\frac{2}{\pi r|H_m^{(1)}(kr)|^2}\,
                       |r_2-r_1|.
\]
One complex Fourier moment on the full receiver circle therefore bounds the filled Hausdorff separation at the prescribed direction. Its constant can be very small for a large radius ratio. This example uses one incident direction regardless of the number of forced radial oscillations inside the largest disk. The general aperture result in (1) also applies on every open receiver arc; the Fourier-moment constant above is for full-circle reception.

**What worked.** Physical complex-incidence growth gives an explicit grid once a full-kernel spread and a forward gain are certified. Independently, the injective Dirichlet shape derivative controls small wall displacements even at the actual direction on a singular finite-dimensional material shape model. This removes the need to fix a spatial resolution before selecting a direction on a continuous compact regular analytic catalogue.

**What failed.** A bound on how many occasions of exact coincidence may occur does not constrain the size of a positive discrepancy. A connected nearly sealed belt can keep all discrepancies nonzero while letting every incidence signal vanish in the limit.
