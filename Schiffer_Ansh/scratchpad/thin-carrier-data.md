# An all-frequency one-column test for thin plates, crossed screens, and perforated sheets

Fix \(k>0,\ d\in S^{N-1},\ N\ge2\). Use \(I=e^{ikd\cdot x}\) and the far-field normalization \(F_K(\omega)=\int_{\partial K}e^{-ik\omega\cdot y}q_K(y)\,ds_y\), where \(u_K=I-Sq_K\) and \(q_K=\partial_{\nu_K}u_K\). The solid \(K\) is admissible and sound-soft. No uniform regularity, component count or capacity bound is imposed. Fix an enclosing ball \(B_L\).

## Experiment 1. An a priori bound near a nonseparating carrier

Let \(S\) be a compact set of measure zero and connected complement. Uniformly over all \(K\subset B_L\cap\{x:\operatorname{dist}(x,S)<h\}\) for sufficiently small \(h>0\),
\[
       \|\widetilde u_K\|_{H^1(B_T)}
           + \int_{\partial K}|q_K|\,ds \ \le C_{S,L,T,k},              \tag{1}
\]
where \(T>L+2\) is any fixed radius and \(\widetilde u_K\) is zero inside the obstacle. The same holds uniformly over a compact collection of carriers whenever every subsequential Hausdorff limit of their parts in a fixed ball is contained in such a carrier. Incident directions and constant unit incident phases may vary.

For the first term suppose the norms diverge along \(h_j\downarrow0\). Normalize the fields by their \(H^1(B_T)\) norms and take a weak \(H^1\) and strong \(L^2\) limit \(v\). The incident data tend to zero. The outer boundary condition uses the exact radiating Dirichlet-to-Neumann map \(\Lambda^+\) on \(\partial B_T\). Testing the variational equation with the normalized field itself is allowed since it vanishes on \(K_j\). Taking imaginary parts gives
\[
    \Im\langle\Lambda^+ v_j,v_j\rangle\longrightarrow0.
\]
Here \(\Im\Lambda^+\) is a positive compact quadratic form on \(H^{1/2}\), since it equals \(k\) times the squared \(L^2\) norm of the smooth angular far field of the outgoing Dirichlet solution. The map from a bounded set of traces to its far fields is compact, by the explicit outgoing layer representation on any strictly larger enclosing sphere and local interior regularity. Thus the limit has zero outgoing far field. Its free outgoing continuation across the outer sphere is valid by the weak equation in a fixed free collar and boundedness of \(\Lambda^+\). Rellich followed by unique continuation gives \(v=0\) throughout the complement of the limiting carrier. Its zero volume gives \(v=0\) in \(L^2(B_T)\). Finally the fixed-sphere Gårding bound
\[
 \Re\left(\int_{B_T}(|\nabla w|^2-k^2|w|^2)-\langle\Lambda^+w,w\rangle\right)
       +C\|w\|_{L^2(B_T)}^2\ge c\|w\|_{H^1(B_T)}^2
\]
contradicts the unit norms. It holds on the whole space \(H^1(B_T)\): the DtN has negative order-one principal symbol; on a sphere its real angular multipliers are bounded above, so the adverse \(L^2(\partial B_T)\) trace term can be absorbed by the trace interpolation inequality. Neither the truncation nor the constants involve the inner topology.

For a real phase \(v\) of the unnormalized total field, \((\Delta+k^2)|\widetilde v|\) is a positive measure which dominates \(|\partial_{\nu_K}v|\,ds\) on the walls. For a direct proof smooth \(|s|\) by \(\phi_\epsilon(s)=\sqrt{s^2+\epsilon^2}-\epsilon\), with \(\phi_\epsilon(0)=\phi_\epsilon'(0)=0\). The zero extension of \(\phi_\epsilon(v)\) has zero value and derivative jumps at the walls. In the exterior its Helmholtz operator is \(\phi_\epsilon''(v)|\nabla v|^2+k^2(\phi_\epsilon(v)-v\phi_\epsilon'(v))\ge-k^2\epsilon\), giving positivity in the limit. On an open wall patch where the normal derivative is nonzero the sign of \(v\) is fixed on the exterior side locally by boundary regularity. Integration by parts gives the exact surface contribution \(|\partial_{\nu_K}v|\,ds\) there. The rest of the wall has zero target density. Taking a fixed nonnegative compactly supported cutoff equal to one on \(B_L\), the mass on the walls is bounded by \(C\|\widetilde v\|_{L^2(B_T)}\). Summing the bounds for both real phases gives the second part of (1).

**What worked.** Pure radiation and connectedness remove all normalized large fields in the complement of the carrier. Positivity of the absolute-value Helmholtz measure then gives control of wall charge in total variation even when boundary area diverges.

**Where it stops.** A bounded resonant chamber enclosed by a carrier can support a nonzero normalized field invisible outside. The proof does not justify (1) for every separating carrier. The constants given by this compactness argument are not numerical.

## Experiment 2. Measured moments of a plate or finite mirror arrangement

For a finite complex angular measure \(g\), set \(\psi_g(y)=\int e^{-ik\omega\cdot y}\,dg(\omega)\). If \(\psi_g=0\) on \(S\), the mean-value bound and (1) yield
\[
            \left|\int F_K(\omega)\,dg(\omega)\right|
                 \le C k\|g\|_{\rm TV}h.                                \tag{2}
\]
Fubini gives the left-hand side as \(|\int_{\partial K}\psi_g q_K|\). Thus a nonzero measured moment excludes all rivals trapped in sufficiently thin neighborhoods of the specified carrier. It excludes those topologies even if the physical shell between the trial rival and the true wall could support a repeated Dirichlet eigenvalue.

For an affine hyperplane \(\Pi=\{y:n\cdot y=b\}\) use \(s(y)=Ay+t\), \(A=I-2nn^\top,\ t=2bn\), and subtract \(e^{-ik\omega\cdot s(y)}\) from the test plane wave. If \(K\) lies within \(h\) of \(\Pi\), this gives
\[
       \|F_K(\omega)-e^{-ik\omega\cdot t}F_K(A\omega)\|_{C(S^{N-1})}
                            \le C_{L,k}\,h.                              \tag{3}
\]
In fact the test vanishes on the entire plane, and its value on the wall is at most \(2kh\). Truncated affine planes have zero volume and connected complement. Normals lie on a compact sphere, and the offsets of relevant planes satisfy \(|b|\le L+1\) for \(h<1\); taking subsequences in these parameters gives the uniformity in (1). Consequently if the measured column has no exact such affine symmetry then minimizing its defect over the compact parameter set gives a strictly positive lower bound. All obstacles in the enclosure with sufficiently close far fields then have a strictly positive minimum width. This is stable under small uniform errors in the complex far field.

For a finite orthogonal reflection group based at \(c\), write \(s(y)=A_s y+t_s\) for its affine action. The function
\[
             \psi(y)=\sum_{s}\det(A_s)e^{-ik\omega\cdot s(y)}
\]
vanishes on every reflecting hyperplane, by pairing group elements via right multiplication by its reflection. Their union truncated to a closed ball has zero volume and connected complement: each chamber of the full central arrangement reaches infinity along a ray from \(c\); points of planes outside the truncation already lie in the unbounded component, by a short generic displacement. Thus for every \(K\) in the \(h\)-neighborhood of this union in \(B_L\),
\[
    \sup_\omega\left|\sum_s\det(A_s)e^{-ik\omega\cdot t_s}
           F_K(A_s^\top\omega)\right|\le C h.
\]
One may use a larger truncation \(B_{L+1}\) to contain the closest point on a mirror. Compact variations of the center and orientation of a fixed arrangement retain a uniform constant. In particular a planar crossed screen can have large projection in every direction and positive logarithmic capacity. The test still uses the one physical incidence.

**What worked.** Reflections in these estimates act on observation variables via source moments. No symmetry of either physical obstacle or its incident field is assumed.

**Where it stops.** Vanishing of an alternating sum or reflection defect is a necessary condition only. Many closed scatterers have symmetric far fields.

## Experiment 3. A sheet supporting nonzero data must be unique

Suppose \(K_j\subset B_L\) has distance at most \(h_j\downarrow0\) from an affine hyperplane \(\Pi_j\) and \(F_{K_j}\to F\) uniformly. Along a convergent subsequence of planes with limit \(\Pi\), (1) gives a compactly supported weak-* measure limit \(\mu\) of \(q_{K_j}\,ds\). It is supported on \(\Pi\) and belongs to \(H^{-1}_{\mathrm{loc}}\), because it equals \((\Delta+k^2)U\) for a weak local \(H^1\) limit \(U\) of the zero-extended total fields. The sign in this identity corresponds to the normal pointing out of the solid. Its restricted Fourier transform is exactly \(F\) by testing the bounded-support measures. Outside the support \(U=I-S\mu\), first by the limiting outgoing representations, globally as distributions by the same representations or outgoing uniqueness.

Two distinct compact sources of this regularity, each supported on one affine plane and with the same restricted Fourier transform, must be equal. Their difference has a locally \(H^1\) outgoing potential vanishing near infinity by Rellich. The complement of the union of two bounded planar carriers is connected: the open cells of two complete hyperplanes are all unbounded, and a bounded truncation cannot trap any component. Thus the potential vanishes almost everywhere and its source is zero. (For two arbitrary bounded subsets, one may first use truncated full planes.) Two distinct affine hyperplanes are either disjoint or meet in codimension two. A compact subset of an affine codimension-two space has zero local \(H^1\) capacity, by a transverse logarithmic cutoff multiplied by a fixed tangential cutoff. No nonzero \(H^{-1}\) distribution can be supported there: multiply a fixed smooth test by one minus those cutoffs and pass in \(H^1\). Consequently a nonzero column admits **at most one** such supporting affine hyperplane, regardless of how many symmetries (3) allows.

For a specified \(\Pi=b n+n^\perp\), the tangential Fourier transform of its source satisfies
\[
       \widehat\mu_\Pi(kP_{n^\perp}\omega)
                     =e^{ikb\,n\cdot\omega}F(\omega).
\]
This fixes it on an open ball in \(\mathbb R^{N-1}\), hence on all frequencies by compact support and analyticity. It uniquely specifies the candidate density even if weak limits of fragmented obstacles have effective partial transmission. Incompatible signs for the two preimages of any tangential frequency, failure of a compactly supported finite-measure inverse, or failure of \(H^{-1}\) regularity of the resulting ambient source all rule out that plane. Testing all possible planes in the prescribed enclosure gives a stable exclusion if no plane works, by the subsequential compactness argument.

**What worked.** Uniqueness of the ambient monopole sheet uses the connected complement of just two bounded planes and the zero capacity of their intersection. It does not require traces on an unknown screen.

**Where it stops.** Analytic continuation of the exact tangential Fourier data is generally ill-conditioned. An \(H^{-1}\) sheet source with compatible phases need not be realizable by soft obstacles.

## Experiment 4. A local two-phase consistency test on a limiting perforated sheet

For the uniquely reconstructed possible \(\mu\), set \(v_1=\Re U,\ v_2=\Im U\) and \(\mu_1=\Re\mu,\ \mu_2=\Im\mu\). Every real nonnegative compactly supported smooth \(\chi\) must give a **real symmetric positive semidefinite** matrix
\[
                         L_{ab}(\chi)=\langle\mu_a,\chi v_b\rangle,
                         \qquad a,b\in\{1,2\}.                            \tag{4}
\]
The expression uses \(H^{-1},H^1\) duality rather than a pointwise product of possibly singular traces.

Let \(v_{a,j}\) denote the zero-extended physical phases. They converge (along the subsequence) strongly in local \(L^2\), weakly in local \(H^1\). In the exterior equation test phase \(a\) with the admissible test \(\chi v_{b,j}\), which vanishes on \(K_j\). This gives
\[
 \int\chi(\nabla v_{a,j}\cdot\nabla v_{b,j}-k^2v_{a,j}v_{b,j})
        =-\int v_{b,j}\nabla v_{a,j}\cdot\nabla\chi .
\]
The right side converges by the weak-strong pairing. Subtract the same integral of the limit and use the definition of \(\mu_a\). One obtains
\[
 L_{ab}(\chi)=
 \lim_j\int\chi\nabla v_{a,j}\cdot\nabla v_{b,j}
                      -\int\chi\nabla v_a\cdot\nabla v_b .
\]
Symmetry is immediate, and weak lower semicontinuity on every real linear combination gives nonnegativity. On a smooth patch with ordinary continuous densities and traces, positivity for all localized \(\chi\) says that the pointwise real matrix \((\mu_a v_b)_{ab}\) is symmetric positive semidefinite. Wherever \(U\ne0\), this is precisely \(\mu=\rho U\) with real \(\rho\ge0\). At a trace zero, (4) alone gives no sign or size restriction on the density.

**What worked.** The defect is exactly an interior gradient-energy defect matrix. One measured complex field provides its two real phases, and the conclusion survives an unbounded component count in the approximating obstacles.

**Where it stops.** Equations (3) and (4) are necessary even when limiting wall charges concentrate. They do not by themselves establish sufficiency of an effective screen law.

## Experiment 5. Actual connected three-dimensional examples with a strict reflection gap

Fix any \(k,d\) and any prescribed radii \(a_1,\ldots,a_4>0\). Take four three-dimensional balls centered at \(\lambda p_i\), where \(p_i\) are \((0,0,0),(1,0,0),(0,2,0),(0,0,3)\). Their six edge lengths are distinct, so the tetrahedron has no nonidentity Euclidean isometry preserving its vertex set. For all sufficiently large \(\lambda\), the physical single column of the array has **no** affine plane-reflection symmetry of the form (3) with zero defect.

To check this, decompose the scattered field as the sum of the four outgoing single layers \(w_i\) of the actual boundary charges on each ball. Every \(w_i\) is nonzero in the exterior of its own ball. If one vanished there, the field \(I-\sum_{j\ne i}Sq_j\), with signs chosen as in the total-field representation above, would be regular through this ball and zero on its entire sphere. Its regular spherical expansion about that center then has only finitely many degrees: all sufficiently high regular radial Bessel factors at the sphere are nonzero, by the convergent Bessel power series at fixed argument and increasing order. The resulting finite sum extends to all of space and decays uniformly at infinity. Continuing the identity in the connected exterior of the other disjoint balls contradicts the unit incident plane wave and decaying scattered corrections there.

If the scattered column were reflection-invariant, Rellich would identify its outgoing field with its reflected outgoing field in their joint unbounded exterior. For large \(\lambda\) each original ball can meet at most one reflected ball and conversely, because the centers in each family are separated by more than \(4\max_i a_i\). The union of the two families splits into disjoint singleton balls or touching or overlapping pairs. Its complement is connected. For example, slightly enlarge all radii without joining distinct clusters, and bypass each cluster met by a straight path along its connected exterior boundary. Thus if an original ball missed every reflected ball, subtracting the other three original outgoing fields from the reflected field would extend its own \(w_i\) through its ball. The resulting entire outgoing solution would vanish, a contradiction. There must therefore be a permutation matching original to reflected centers at distances bounded by \(2\max_i a_i\). If such reflections existed along \(\lambda\to\infty\), dividing by \(\lambda\) and passing to a subsequence would give an exact affine plane reflection of the tetrahedron. Its offsets after rescaling are bounded because one center matches a bounded rescaled center. We have excluded this symmetry by construction.

These arrays can be made connected while keeping the strict gap. At any one of the finite configurations above, join the four disjoint balls by disjoint smooth thin tubes along the edges of an embedded tree and round the junctions, keeping the original balls and confining the excess to shrinking neighborhoods of the edges and the junctions. Their connected exteriors can be chosen smooth, since a regular neighborhood of an embedded tree of balls has connected boundary. The finite smooth curve skeleton has zero \(H^1\) capacity in three dimensions, by transverse logarithmic cutoffs, including endpoints by small ball cutoffs. The zero-trace spaces outside the connected approximants converge in the Dirichlet variational sense to the one outside the original balls. Indeed every weak limit vanishes in the original balls, and any smooth test supported away from the original closed balls can be multiplied by one minus a cutoff for a shrinking neighborhood of the polar skeleton, at vanishing \(H^1\) cost. Such tests are dense for the fixed smooth array. The fixed outer-sphere variational equation and its Gårding inequality now give bounded physical fields by the normalized contradiction from Experiment 1, replacing continuation across a carrier by uniqueness of the limiting exterior Dirichlet problem for the array. Passing to the limit identifies the fields. A free exterior collar gives convergence in \(C^1\) on a slightly larger measuring sphere and hence uniform convergence of the far columns. For the fixed bound on the true shape and rival enclosure, the minimum reflection defect over the compact relevant normals and offsets was strictly positive. It stays positive for all sufficiently thin connecting tubes. These connected examples can contain balls of arbitrarily large electrical radius, and (3) supplies an all-frequency width gap for arbitrary bounded candidates with data near theirs.

**What worked.** Nonvanishing of each local outgoing part follows even at a ball's own interior resonance, since a finite regular multipole sum could not carry the incident plane wave at infinity. The tetrahedral geometry then rules out all reflections, and a polar connecting tree preserves the strict observed gap.

**Where it stops.** The argument excludes thin plates with data near these examples. It does not identify these connected tube-and-ball solids among all unrestricted shapes.
