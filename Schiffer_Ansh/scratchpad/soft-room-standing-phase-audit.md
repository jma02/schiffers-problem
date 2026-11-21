# A recovered real eigensolution and physical obstructions to a rank-one room

Fix one positive real \(k\), a traveling plane wave \(I_d=e^{ikd\cdot x}\), and exact complex far-field data. Use the recovered exterior \(R\), a room \(G\) of \(\operatorname{int}(\mathbb R^n\setminus R)\), the other closed rooms, their capacity-zero junction \(J\), and \(N=\mathbb R^n\setminus\bigcup_{G_i\ne G}\bar G_i\). Write \(S_G\) for this room's boundary measure in \(S=(\Delta+k^2)U_R^0\), \(Q=T S_G\) for its angular Fourier restriction, and \(Q^\#(\theta)=\overline{Q(-\theta)}\). For real sources the restriction is fixed by this conjugation. [Recovered measures and removability](recovered-room-product-audit.md).

## 1. Audit of the missing real quadrature on a rough room

Suppose \(T\Re(\alpha S_G)=0\) for a unit complex \(\alpha\). Set \(L=\Delta+k^2\), choose outgoing \(L\Phi=-\delta\), and write

\[
 w=\Phi*\Re(\alpha S_G),\qquad V=(\Re(\alpha U_R))^0+w .
\]

The compactly sourced \(H^1_{\rm loc}\) field \(w\) has zero far field. Rellich and connectedness of \(\mathbb R^n\setminus\bar G\) give \(w=0\) there. It is real: \(\Im w\) is a compactly supported global homogeneous Helmholtz distribution, so vanishes. The distributional source cancellation gives \(LV=0\) on connected \(N\), since other room measures are supported off \(N\). Hence \(V\) is real analytic there, equals the recovered exterior phase on \(R\), and equals \(v=w|_G\) in \(G\). It cannot vanish on \(G\) since that would annihilate the oscillating incident real phase at infinity. Off \(J\) its trace on \(\partial G\) is zero by approach from \(R\).

The claimed \(v\in H^1_0(G)\) needs a reason for an irregular room; support of a zero extension alone would not suffice in an open set with slits. Here \(w\in H^1\) is compactly supported. Away from \(J\), \(v\) extends as the analytic \(V\) to its frontier with zero values there. Remove \(J\) using capacity cutoffs. More explicitly truncate \(v\) first to \(|v|\le M\), cutting it off near \(J\) with total \(H^1\) error tending to zero as the support of the cutoff shrinks, because the truncated function is bounded and its gradient is square-integrable. The local positive and negative level truncations above \(\epsilon>0\) on the remaining compact set have support a positive distance from the frontier and converge in \(H^1\). Now let \(M\to\infty\). This proves the Dirichlet claim and \(k^2\) is an eigenvalue of the intrinsic room.

Let \(D\) be any physical generator. The function \(V\) equals \(\Re(\alpha U_D)\) on each free part of \(G\), including pockets not connected to infinity inside \(G\) itself. From any free point take a path in \(E_D\) to infinity avoiding \(J\), which is possible by the capacity-zero path argument for these junctions. Its first exit from \(G\) has a free ball in \(N\) meeting \(R\), so analytic continuation from \(R\) proves the equality. Consequently all true wall points interior to \(G\) are zeros of \(v\). A connected component of \(\{v\ne0\}\) is wholly physical material or wholly fluid. The local material \(D\cap G\) is regular open, and the nonzero set of \(v\) is dense in \(G\). Therefore

\[
 D\cap G=\operatorname{int}\overline{\bigcup_{\text{material nodal domains }C}C}.
\]

The number \(r\) of nodal domains of \(v\) is at most \(N_G(k^2)\), the Dirichlet count with multiplicity up to \(k^2\). Indeed the restrictions of \(v\) to the nodal domains, extended by zero, lie in \(H^1_0(G)\) by the same cutoff argument and give disjoint test functions of Rayleigh quotient \(k^2\). The min-max principle on the bounded open room gives the finite bound. Enumerating at most \(2^r\) subsets and regularizing them yields a list containing all true local fillings. Smoothness, exterior connectivity and the second measured quadrature can reject entries of that list.

Each physical material component lying in \(G\) itself supports a nontrivial Dirichlet eigenfunction \(v\) at \(k^2\): the phase vanishes on its wall by the equality from its fluid side, with \(J\) removable, and \(v\) is nontrivial inside by continuation. Equivalently the physical-source argument of experiment 3 gives an analytic extension across the whole component. Thus each such solid has volume at least \(\omega_n(j_{n/2-1,1}/k)^n\). Each nonempty connected fluid component of \(G\setminus\bar D\) carries the two independent real phases of the physical total with zero trace on its room and physical frontier, by the usual signed truncation; thus \(v\) must have both signs on each such component. Independence comes from continuation throughout the connected true exterior.

**What worked.** The real solution is unambiguously determined throughout the room, including through its actual material. Paths avoiding junctions ensure it also matches the physical phase in every fluid pocket. **Limit.** Subsets of nodal domains are candidate fillings. The eigenfunction alone does not establish that the complex field fits each proposed physical wall.

## 2. Proper fillings of a smooth room have positive clearance

Suppose \(G\) has ordinary compact \(C^2\) one-sided boundary. Starting from any generator, replace its solids in \(G\) by the whole \(G\), keeping all other solids. A retained smooth solid from another room cannot touch this smooth \(\bar G\). Their disjoint interiors would give opposite tangent half-spaces and squeeze the accessible exterior between \(C^2\) graphs, contradicting the exterior corkscrew at their proposed contact. The retained solids and \(\bar G\) are therefore disjoint compact solids. Each has connected exterior, and the complement of this finite disjoint family is connected by rerouting paths in outer collars. The original physical field restricted to the new smaller exterior obeys the zero condition on \(\partial G\) through its equality with the measured field near \(\partial G\setminus J\); the trace condition holds on all the smooth wall by capacity removal. Thus full \(G\) is always an available local choice.

The original generator and this enlarged one are nested. Any original material contact with \(\partial G\), even at \(J\), identifies the whole boundary component by the smooth soft contact theorem. Since \(G\) is connected with connected exterior, its wall is connected and its entire filling follows. Thus every proper local filling has positive distance from \(\partial G\). It can select only nodal domains whose closures are compactly inside \(G\). In particular, if no such domain exists and \(Q\ne0\), the full smooth room is the sole local option. If \(Q=0\), emptiness is already possible by the room theorem, and this same nodal test leaves the two options full and empty. [Contact theorem](cusp.md).

**What worked.** Constructing the full-room generator first makes the contact comparison legitimate at possibly irregular inter-room junctions. **Limit.** Nonzero \(Q\) distinguishes exactly one nonradiating real direction from the case in which both quadratures are nonradiating.

## 3. A deterministic finite bound on actual exceptional incidence axes

Fix the *physical* obstacle, with smooth filled connected solid components \(D_1,\dots,D_m\), and fix \(k\). Let \(s_b=\dim_{\mathbb R}\ker(-\Delta^D_{D_b}-k^2)\). As the incident direction varies, there are at most \(\sum_b s_b\) distinct unoriented axes \(\{\pm d\}\) on which any **physically occupied** recovered room has a nonradiating real quadrature. More specifically, at most \(s_b\) such axes can involve a room containing the fixed \(D_b\). No room topology or stability in the incident direction is assumed.

For a given \(d\), group the physical soft wall sources \(t_h=q_h\,dS\) from the zero extension of \(U_D\) by the room containing each open component \(D_h\), using consistent outward signs. Their angular patterns equal the measured room patterns separately. To see this, the difference of the two group source sums has zero far field and each grouped difference is \(H^{-1}\) supported on its closed room. The radiation direct-sum theorem makes each difference nonradiating. Equivalently subtract the two zero-filled field equations separately in the rooms. Equality of the complex restrictions also gives equality after real projection, since

\[
 T\Re(\alpha t)=\tfrac12\left(\alpha\,Tt+\bar\alpha\,(Tt)^\#\right).
\]

If the occupied room is blind in this real direction, write \(I\) for its actual solid indices. The real outgoing potential of \(\Re(\alpha\sum_{h\in I}t_h)\) vanishes off the physical closed solids of \(I\), since their disjoint union has connected exterior. Adding it to the zero-extended physical real phase cancels those sources. For each selected \(b\in I\) there is consequently a real analytic homogeneous solution on the **fixed connected domain**

\[
 \mathcal O_b=\mathbb R^n\setminus\bigcup_{h\ne b}\overline D_h
\]

that equals the physical real phase on the true exterior and is a nonzero Dirichlet eigenfunction inside \(D_b\). Its wall value is zero from the global \(H^1_{\rm loc}\) continuation and the exterior trace. This domain and eigenspace do not depend on which other components happen to share the recovered room at that incidence.

Pick one phase at each exceptional unoriented axis involving \(b\). A real linear dependence among the resulting eigenfunctions on \(D_b\) would continue throughout \(\mathcal O_b\); in the far exterior the corresponding linear combination of \(\Re(\alpha_de^{ikd\cdot x})\) would tend to zero. Its squared spatial average on expanding balls tends to half the sum of squared coefficients, since all the signed wavevectors from distinct axes differ and the cross averages vanish. This proves independence and the stated count. Thus for any individually nonresonant true component, every occupied room containing it has both real radiation quadratures independent at every direction. For a fixed configuration only the union of the individual interior Dirichlet spectra can support exceptions as \(k\) varies.

A symmetry consequence applies at the prescribed direction itself. If a symmetry group of the true configuration moves \(d\) through infinitely many unoriented axes, a rank-deficient occupied room at \(d\) would rotate into infinitely many exceptions; this is impossible. Bodies of revolution at nonaxial incidence are an example. A finite symmetry orbit of more than \(\sum_b s_b\) axes also suffices. The full-column version is stronger still: a blind projection of the sum implies the same projected radiation vanishes in *every* room by independence, so every actual component must carry the specified eigenfrequency.

Opposite incidences involving the same \(D_b\) also yield independent eigenfunctions. If the two real extensions were proportional, subtracting the corresponding physical phases would give zero throughout the common exterior. Their two standing incident terms must then cancel identically, by decay of the scattered parts at infinity and their single shared frequency on the incident axis. The outgoing complex linear combination of the scattered fields has zero real part in the exterior, so it vanishes by its outgoing asymptotics and Rellich. Consequently the corresponding nonzero linear combination of \(e^{ikd\cdot x}\) and \(e^{-ikd\cdot x}\) must itself vanish on every physical soft wall. Its zero set consists of parallel planes because its real part is identically zero. Such planes cannot contain a compact embedded wall component: equal-dimensional local inclusion would make the component open and closed in one plane. This is a contradiction. More precisely the number of exceptional unoriented axes for \(b\) increases by at least one in the dimension bound whenever at least one axis has *both* orientations exceptional. If the two leading standing waves are independent on that axis, include both in the initial far-field linear-independence proof. Otherwise subtract them so their leading terms cancel; this gives a nonzero decaying linear combination by the antipodal argument, which is independent of one selected standing extension per axis. Thus a fixed component of simple eigenvalue cannot be involved at both antipodes. In particular a centrally symmetric connected physical obstacle has no occupied rank-deficient room in any direction at a simple Dirichlet eigenvalue, since inversion transports each putative exception to the opposite direction.

**What worked.** Localized physical sources extend the phase through any one selected component in a domain independent of illumination. This turns angular atoms at infinity into a finite-dimensional deterministic obstruction. **Limit.** A fixed resonant asymmetric solid and a specified direction within the exceptional count are not excluded by counting.

## 4. An ellipsoid room never has a missing real quadrature

The assertion holds in every dimension, for arbitrary orientation, center, unequal axes, and regardless of other occupied or optional rooms. It does not require a theorem on extending individual ellipsoidal special functions.

Center and rotate the proposed ellipsoid; its wall is \(x=D\omega\), \(D_{ii}^2=s+a_i\), \(s>0\), \(\omega\in\mathbb S^{n-1}\). Introduce

\[
 P=-\sum_{i<j}(x_i\partial_j-x_j\partial_i)^2-\sum_i a_i\partial_i^2,
 \qquad A=-\Delta_{\mathbb S^{n-1}}+k^2\sum_i a_i\omega_i^2 .
\]

The physical operator \(P\) commutes with \(L\). The usual Cartesian expression for the spherical Laplacian gives the exact identity

\[
 (Pf)(D\omega)-A[f(D\,\cdot)](\omega)
       =-(|D\omega|^2-s)(Lf)(D\omega).
\]

Indeed the difference of the two principal parts is \(-(|D\omega|^2-s)\Delta f\); the first-order terms cancel and \(|D\omega|^2-s=\sum a_i\omega_i^2\). Therefore \(P\) maps the finite-dimensional Dirichlet eigenspace of this solid ellipsoid into itself. Eigenfunctions are smooth up to its smooth boundary. Its characteristic polynomial \(p\) on that eigenspace gives \(p(P)v=0\) inside \(G\). In case of zero eigenspace the claimed missing phase already fails experiment 1. Otherwise \(p\) is monic of some degree \(s_0\ge1\).

A blind phase would give the analytic \(V\) on \(N\) constructed above, hence \(p(P)V=0\) throughout \(N\) by continuation. On the far exterior each fixed composition of rotations and Cartesian derivatives preserves \(O(r^{-(n-1)/2})\) decay of the radiating field and its complex conjugate, by differentiating a free enclosing-sphere Green representation or the angular far expansion. On the incident term,

\[
 p(P)e^{ikd\cdot x}=e^{ikd\cdot x}
 \left(k^{2s_0}\big(|x|^2-(d\cdot x)^2\big)^{s_0}
                  +O(|x|^{2s_0-1})\right).
\]

This follows by induction, since derivatives falling on the polynomial factors cannot yield the top two new powers from each application of \(P\). On a ray \(x=r\omega\) with \(0<|d\cdot\omega|<1\), take radii at which the real standing phase attained after multiplication by the fixed incident phase is maximal. The leading term grows like \(r^{2s_0}\). The scattered part decays, which contradicts the equation. [Confocal angular operator background](soft-confocal-ellipsoid-all-k.md).

The same argument excludes a **single relatively open ellipsoidal patch** of any true wall whenever the *full* measured column has a blind phase. In that case all room sources in that real projection have zero radiation, and \(V=(\Re(\alpha U_R))^0+\Phi*\Re(\alpha S)\) is an entire real Helmholtz solution. It matches the measured phase on \(R\), and hence the phase of each true generator on its whole connected physical exterior. A patch of zero trace on the connected analytic ellipsoid forces vanishing on that whole ellipsoid, even if it lies partly inside the actual obstacle. Applying the same Dirichlet-invariance argument in its solid interior gives the contradiction. With only a local room blind phase the same patch argument applies if the complete ellipsoid and its filled interior lie in the continuation domain \(N\).

There is also a flat-patch check. A blind real phase vanishing on an open planar patch vanishes by analytic continuation along that plane's entire connected slice in its continuation domain. If that slice reaches infinity, it contains the whole sufficiently distant plane region for tangential dimension at least two, or a full ray in tangential dimension one, since the excluded rooms are bounded. Sampling the incident wave there forces \(d\) to be normal to the plane and the standing incident phase to vanish on that plane. Two differently oriented such planar patches are impossible. For a full-column blind phase there are no obstructions to continuation along the plane.

**What worked.** A degree-two Euclidean differential operator preserves both the Helmholtz equation and the ellipsoidal Dirichlet eigenspace, while repeated application to a standing incident wave produces polynomial growth. This rules out actual spherical and triaxial-ellipsoidal rooms even at their many resonances. **Limit.** A general smooth wall need not admit a nontrivial differential operator preserving its interior eigenspace and growing on the incident wave.

## 5. An entire standing eigenfunction is not sufficient

An exact three-dimensional test shows why merely extending a room eigenfunction with the correct two opposite angular atoms is insufficient. Choose a positive \(C\) large and set \(v(x)=\cos(kz)+C j_0(k|x|)\), where \(j_0(t)=\sin(t)/t\). Its nodal component near \(k|x|=\pi\) is a smooth analytic strictly convex closed wall for large \(C\), by radial implicit solution and \(C^2\) closeness to that sphere as \(C^{-1}\to0\). The origin-side field is positive: on compact inner subballs the positive \(j_0\) dominates, and in the remaining neighborhood the radial derivative is uniformly negative and its first zero is the constructed wall. Thus \(v\) is its positive first Dirichlet eigenfunction, whose full eigenspace has real dimension one. This wall is not a sphere centered at zero since \(\cos(kz)\) is nonconstant on every such sphere.

Take this solid as an actual physical sound-soft obstacle illuminated by \(e^{ikz}\). Its full column has no blind real phase. If it did, the entire extension in experiment 4 would agree with a multiple of \(v\) in the true solid and hence everywhere by uniqueness. Comparing the far plane-wave part forces this multiple, after normalization of the real quadrature, to correspond to the cosine phase. Thus the real part of the outgoing scattered field would be \(Cj_0(k|x|)\) in the true exterior. The unique outgoing field with that real part is \(C h^{(1)}_0(k|x|)\): the difference has zero real part and is outgoing, and a constant-phase outgoing homogeneous field must vanish by its radial large-distance oscillations and Rellich. A total zero would require \(|C h^{(1)}_0(k|x|)|=1\), forcing \(k|x|=C\). This cannot hold on the constructed wall. Thus even at a simple prescribed resonance with a positive entire standing eigenfunction and precisely the required plane-wave asymptotic, the missing outgoing quadrature can rule out rank one.

**What worked.** The outgoing completion of an entire real phase is unique in the exterior. Here its amplitude immediately rules out the necessary physical wall. **Limit.** The results above supply obstructions and exact enumeration when rank one is observed. They do not construct an exactly rank-one physical room.

## 6. Actual spherical columns can approach rank one sharply

For any nonzero room pattern define \(M=\|Q\|_2^2\) and \(B=\int_{\mathbb S^{n-1}}Q(\theta)Q(-\theta)\,d\theta\), using normalized area. The two eigenvalues of the real Gram matrix of \(T\Re S_G,T\Im S_G\) are \((M\pm|B|)/2\). This follows by optimizing the squared norm of \((\alpha Q+\bar\alpha Q^\#)/2\) over unit \(\alpha\). In particular exact rank one is the antipodal-conjugation equality \(|B|=M\).

In three dimensions take an actual small ball of radius \(a\), \(z=ka\). Its entire free exterior is nonzero at small \(z\) by the static-conductor wall collar and far estimate, so it is the single recovered room. Up to a common factor its partial pattern is \(\sum_\ell(2\ell+1)c_\ell P_\ell(d\cdot\theta)\), \(c_\ell=j_\ell(z)/h_\ell^{(1)}(z)\). Divide by its nonzero mean \(c_0\). The spherical expansions give \(c_0=iz+z^2+O(z^3)\), \(c_1=iz^3/3+O(z^5)\). The degree \(\ell\ge2\) tail after this normalization is uniformly \(O(z^4)\): \(j_\ell\) is bounded by \(z^\ell/(2\ell+1)!!\), while \(|h_\ell|\ge(2\ell-1)!!/z^{\ell+1}\) by the positive squares formula. Thus the normalized pattern is \(1+\beta(d\cdot\theta)+O(z^4)\), \(\beta=z^2+O(z^3)\). Its first real source quadrature is \(1+O(z^3)\) and the second is \(-i\Re(\beta)(d\cdot\theta)+O(z^4)\) with exactly zero mean. Since \(\|d\cdot\theta\|_2=1/\sqrt3\), the smaller real Gram eigenvalue divided by \(M\) is \(z^4/3+o(z^4)\). The off-diagonal entry after the mean normalization is \(O(z^5)\). Multiplying by a common scalar rotates and scales the two quadratures, leaving the normalized eigenvalues invariant. [Spherical Hankel squares](https://dlmf.nist.gov/10.49.E18).

**What worked.** Even an exactly rank-two physical smooth room can have a very small second real singular value; its first dipole gives the coefficient. **Limit.** Such sequences rule out a uniform margin and do not establish an exact physical rank-one realization.
