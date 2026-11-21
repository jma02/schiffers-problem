# Bilinear flux of rigidly moved shell fields and the one residual Herglotz wave

Let \(K\Subset D\) be strictly nested bounded sound-soft obstacles in \(\mathbb R^3\), with connected shell \(C=D\setminus\bar K\) and connected exteriors. Fix \(k>0\) and let \(E_{\mathbb C}\) be the complex Dirichlet eigenspace at \(k^2\) on \(C\). No bound on its multiplicity is used. A physical plane-wave collision at incidence \(d\) would give \(V\in E_{\mathbb C}\) equal on the shell to the smaller obstacle's total field. This note tests its possible rigid-motion fluxes and identifies their precise ambiguity on a round *separating surface*. Neither physical wall need be round.

## 1. Rotations recover the complex column, even at zero backscatter

Fix a smooth closed surface \(\Sigma\) in the shell homologous to its outer wall, for instance a smooth slight interior approximation of that wall. For local fields define the complex **bilinear** Green flux, with the normal pointing out of its bounded side,
\[
 b(f,g)=\int_\Sigma \big(f\,\partial_\nu g-g\,\partial_\nu f\big)\,dS .
\]
It is invariant under motion of \(\Sigma\) within a free collar where both fields solve the Helmholtz equation. Let \(T_{R,a}f(x)=f(Rx+a)\) for proper rotations \(R\) and translations \(a\) near the identity. The integrated derivative is the normal derivative of this composite in \(x\). Put \(B_V(R,a)=b(V,T_{R,a}V)\). All these germs are real analytic and use only interior field values and derivatives.

Write \(U=e^{ikd\cdot x}+w\) and \(w=e^{ikr}F(\omega,d)/r+O(r^{-2})\). For a true collision one has
\[
 B_V(R,a)=4\pi\big[
   e^{ikd\cdot a} F(-R^\top d,d)
   -e^{-ik(Rd)\cdot a}F(-Rd,d)\big]. \tag{1}
\]
To verify the signs, an incident plane \(I_e\) and any outgoing solution \(w_1\) with sources enclosed by \(\Sigma\) satisfy \(b(I_e,w_1)=-4\pi F_1(-e)\), by Green representation (it gives \(-I_e(y)\) for the outgoing fundamental source at \(y\)). Two entire planes and two outgoing fields each pair to zero, by regularity in the enclosed volume and by radiation at infinity respectively. The shifted plane is \(e^{ikd\cdot a}I_{R^\top d}\), while the shifted outgoing far coefficient is \(e^{ik(R\omega)\cdot a}F(R\omega,d)\). These yield (1) since for small motions the original and translated inner obstacles stay inside \(\Sigma\).

Consequently \(a\mapsto B_V(R,a)\) is a sum of at most two exponentials for every such \(R\), a shell-only test independent of the old force and torque forms. Derivatives requiring more than two distinct translation exponentials would contradict any incidence, at any shell multiplicity. If the physical direction is prescribed, the entire measured *complex* column on an open angular cap can be extracted as
\[
 F(-Rd,d)=
  \frac{(d+Rd)\cdot(\nabla_a-ikd) B_V(R,0)}
       {4\pi ik\,|d+Rd|^2}. \tag{2}
\]
It must be independent of changing \(R\) by right multiplication by a rotation fixing \(d\). Since \(R\mapsto-Rd\) covers a neighborhood of \(-d\), analyticity determines \(F\) on the entire sphere from this formula. This remains valid when \(F(-d,d)=0\); no division by the backscatter is involved. For a nonempty soft obstacle \(F\) is nonzero, since an outgoing scattered field with zero pattern would vanish identically while an incident plane has no zeros on the wall.

For real shell basis \(v_i\), \(B_V\) depends linearly on the complex symmetric tensor with entries \(c_ic_j\) when \(V=\sum c_iv_i\). Thus the measured right side of (1) must lie in the span of at most \(\dim E(\dim E+1)/2\) explicit shell germs \( [b(v_i,T_gv_j)+b(v_j,T_gv_i)]/2\). Orthogonal projection over any bounded open neighborhood of the identity gives a finite Gram test. One must also enforce the symmetric rank-one coefficient condition. A positive projection residual already excludes the given pair. If the span contains the measured germ, it supplies necessary constraints, and sufficiency requires controlling the regular field defect below.

## 2. Classifying the zero-flux ambiguity on any separating spherical collar

Assume there is a sphere \(S_\rho(o)\) with \(\bar K\subset B_\rho(o)\Subset D\). Write coordinates centered at \(o\), and let \(\rho-\epsilon<|x|<\rho+\epsilon\) be a closed-free collar. For a putative shell mode and an incident direction put
\[
 Z=V-e^{ikd\cdot x}
\]
in the physical coordinates (or include the constant phase upon recentering). If \(V\) is physical, \(Z\) is outgoing and \(b(Z,T_gZ)=0\) for all small Euclidean motions \(g\). We now classify *every* local Helmholtz solution in such an annular collar satisfying that identity. Expand in orthonormal real spherical harmonics:
\[
 Z(r,\omega)=\sum_{\ell,m}
   \left[a_{\ell m}j_\ell(kr)+b_{\ell m}h_\ell^{(1)}(kr)\right]Y_{\ell m}(\omega).
\]

**Rigidity of the flux test.** Either every \(b_{\ell m}=0\), so the field extends regularly through the enclosed ball, or there is a single complex constant \(c\) such that \(a_{\ell m}=c\,b_{\ell m}\) for *every* \(\ell,m\). Conversely both alternatives have zero rigid-motion flux in the collar. In the latter case \(Z=w+c\mathcal Rw\), where \(w\) is outgoing and
\[
 \mathcal Rw(x)=\sum_{\ell,m}b_{\ell m}j_\ell(kr)Y_{\ell m}(\hat x)
       =\frac{ik}{4\pi}\int_{S^2} e^{ik\omega\cdot x} F_w(\omega)\,d\omega . \tag{3}
\]
Here \(F_w\) uses the coordinates centered at \(o\). Thus the ambiguous regular wave is an explicit smooth Herglotz wave determined by the outgoing multipoles alone.

First, for translations of norm \(<\epsilon/5\), every rotation is allowed since the collar is spherical. Analytic continuation in \(SO(3)\) extends the initial identities to this full rotation group. The rotated and slightly translated fields have pairwise zero flux: change variables by the first motion, return the moved integration sphere to \(S_\rho\) in the common collar by Green's identity, and apply the identity for the relative motion. Therefore all linear combinations of these fields, their rotation averages, and their infinitesimal translation derivatives are mutually isotropic for \(b\). Iterating finitely many derivatives costs only an arbitrarily small collar restriction. Equivalently differentiate the pairwise identity in two independent motion parameters and then average over rotations. The same argument allows any fixed finite product of translation derivatives and rotation operations.

Fix one \(b_{\ell j}\ne0\), if any. Orthogonality of the matrix coefficients of the sphere rotation representation projects its orbit to the pure waves
\[
 Y_{\ell m}(\omega)[a_{\ell j}j_\ell(kr)+b_{\ell j}h_\ell^{(1)}(kr)]
\]
for every \(m\). Indeed rotation acts by the irreducible degree-\(\ell\) matrix on the angular basis, and integrating against one conjugate matrix entry selects the indicated input index \(j\) and output index \(m\), annihilating all other degrees. Normalize \(b_{\ell j}\) to one and set \(c=a_{\ell j}/b_{\ell j}\). From the zonal harmonic at this degree, a vertical translation derivative obeys
\[
 \partial_z[z_\ell(kr)P_\ell(\cos\theta)]
 =\frac{k}{2\ell+1}\big[\ell z_{\ell-1}(kr)P_{\ell-1}(\cos\theta)
    -(\ell+1)z_{\ell+1}(kr)P_{\ell+1}(\cos\theta)\big],
\]
for \(z_\ell=j_\ell\) or \(h_\ell^{(1)}\), with the first term omitted at zero. This follows from the Legendre derivative and the two spherical Bessel recurrences. Rotation projection now isolates both neighboring degrees and then every angular harmonic in each degree, with the *same* radial ratio \(c\). Iterating up and down produces all waves \(Y_{Lm}(h_L^{(1)}+c j_L)\) in the isotropic span. Pair \(Z\) with each of them on the sphere. Orthogonality of the real harmonics and the nonzero radial Wronskian of \(j_L,h_L^{(1)}\) force \(a_{Lm}=c b_{Lm}\) for all \(L,m\).

If all \(b_{\ell m}=0\), the regular expansion converges inside the enclosed ball, as follows by bounding its coefficients on a slightly larger radius in the collar and using the regular radial large-order asymptotics. If some \(b_{\ell m}\ne0\) and the common-ratio identity holds, \(h_\ell^{(1)}\) dominates \(j_\ell\) for large \(\ell\) on any fixed radius in the collar. The smooth \(L^2\) angular coefficients of \(Z\) therefore imply that \(b_{\ell m}\) decay factorially there, with the usual bound from \(|h_\ell^{(1)}(kr)|\sim(2\ell-1)!!/(kr)^{\ell+1}\). The corresponding outgoing series converges at all larger radii. The regular \(j_\ell\) series converges everywhere and (3) follows by the plane-wave expansion and \(F_w=\sum b_{\ell m}(-i)^{\ell+1}Y_{\ell m}/k\). In centered coordinates both \(w\) and \(\mathcal R w\) transform equivariantly under rotations. The same holds under translations defined on an overlapping exterior ball: the far pattern of \(T_{I,a}w\) is \(e^{ik\omega\cdot a}F_w\), exactly the density multiplier under translation of its Herglotz wave. Thus each slightly moved \(w+c\mathcal Rw\) has the same ratio on the fixed sphere. Pairing two such expansions gives zero term by term from the radial Wronskian, proving the converse. Two regular fields similarly give zero by interior Green's identity.

## 3. Remove the last regular wave with a single point-source probe

For a field satisfying the rigid-motion condition, the all-regular case cannot be a physical scattered field of a nonempty sound-soft obstacle: a regular extension joined to the outgoing physical exterior would be entire and radiating, hence zero, which cannot cancel the incident plane on the wall. In the common-ratio case, let \(y\) be any point in the enclosed ball with \(\mathcal R w(y)\ne0\), using (3) or the regular spherical coefficient series. Such points form a nonempty open dense subset since some \(b_{\ell m}\ne0\). For the outgoing fundamental solution \(\Phi_y=e^{ik|x-y|}/(4\pi|x-y|)\),
\[
 b(Z,\Phi_y)=-c\,\mathcal R w(y).
\]
The outgoing-outgoing pairing is zero and Green's formula for the entire regular part gives the evaluation and sign. This one linear probe separates the genuine outgoing choice \(c=0\) from every remaining choice with the same vanishing self-correlation. If \(c=0\), \(V\) joins the plane plus an outgoing field globally beyond the sphere, agrees with it in the outer shell by continuation, and satisfies both wall conditions. Removing a compact ball with a free collar from connected \(D\) keeps its outside portion connected by detouring paths in that collar. Exterior uniqueness then proves an actual physical coincidence of \(K,D\). This makes the test necessary and sufficient for this geometry even at arbitrary shell multiplicity and either solid's interior resonance.

For prescribed \(d\), the zero self-correlations of \(Z=V-I_d\) are quadratic equations in the finite set of shell coefficients and a constant. Consequently their whole family uses a finite-dimensional space of coefficient rows of dimension at most \((r+1)(r+2)/2\) for \(r=\dim E\); a spanning finite selection or an exact local Gram system imposes them all. This bound counts independent *quadratic constraints*. It does not assert that an arbitrary prespecified finite motion stencil realizes their rank, or eliminate the need to solve the coefficient equations.

**What worked.** Allowing translations *and* rotations probes the backscatter neighborhood of the full complex column. On a separating spherical collar the rotation projections and translation recurrences identify the exact single Herglotz defect that these bilinear self-correlations can miss. Its one-point test closes that gap for any shell multiplicity.

**Where it stops.** The exact classification uses all rotations about a center with a free spherical collar, even though initial measurements were only local motion germs. The first necessary identities hold for arbitrary nested shells, while the common-ratio proof does not establish the same for a shell that has no separating sphere. An arbitrary pair may satisfy the finite motion constraints until its particular eigenspace and the remaining scalar test are evaluated.
## 4. Why a uniform translation derivative cutoff fails on annular Helmholtz germs

Take an odd positive integer \(L\), and on a spherical annulus take the explicit two-degree field
\[
 Z=(h_0^{(1)}+c_0j_0)(kr)
       +(h_L^{(1)}+c_Lj_L)(kr)\,P_L(\cos\theta),\qquad c_0\ne c_L .
\]
Each summand and every rotated or translated copy of itself gives zero bilinear autocorrelation by Section 2. The remaining cross terms require coupling degrees zero and \(L\). A spatial derivative changes angular degree by at most one, by rotation of the displayed zonal derivative recurrence and decomposition into harmonic polynomials. Therefore every translation derivative of \(B_Z(R,a)\) of order less than \(L\) at \(a=0\) vanishes for *all* rotations \(R\). At order \(L\), \(\partial_z^L\) applied to the degree-zero summand has a degree-\(L\) zonal part with nonzero coefficient: at each of the \(L\) steps select the raising term in the recurrence; no other path reaches degree \(L\). Its radial ratio remains \(c_0\). Pairing against the other summand gives a nonzero radial Wronskian proportional to \(c_L-c_0\). The reciprocal cross term adds to it since \(L\) is odd: moving a translation derivative from one slot of \(b\) to the other changes its sign, by differentiating a simultaneous translation, and interchanging the slots changes sign as well. In particular for \(L=1\) direct integration gives \(b(Z,\partial_z Z)=8\pi i(c_0-c_1)/3\).

This tests the scope of finite-dimensionality in Section 3. An arbitrarily high translation jet can be the first informative one on local annular Helmholtz fields even with only two angular degrees populated. This construction prescribes a local solution; it does not manufacture a pair of scattering obstacles with equal physical columns or an arbitrarily delayed finite-jet test for actual shell Dirichlet eigenmodes.
## 5. Circular separators and arbitrary dimension

The classification and the one-point test apply in every dimension \(n\ge2\). For \(n=2\) expand on the circular collar using signed integer order:
\[
 (a_m J_m(kr)+b_m H_m^{(1)}(kr))e^{im\theta},\qquad m\in\mathbb Z.
\]
Circle averaging against \(e^{-im\alpha}\) isolates any one mode of the rotation orbit. If \(b_m\ne0\), set \(c=a_m/b_m\) for that mode. The two complex translation derivatives satisfy
\[
 (\partial_x+i\partial_y)(Z_m(kr)e^{im\theta})=-k Z_{m+1}(kr)e^{i(m+1)\theta},\qquad
 (\partial_x-i\partial_y)(Z_m(kr)e^{im\theta})= k Z_{m-1}(kr)e^{i(m-1)\theta}
\]
for both \(Z=J\) and \(Z=H^{(1)}\). Thus the isotropic span contains every signed integer order with the same ratio \(c\). Bilinear integration on the circle pairs mode \(m\) with mode \(-m\); both radial families pick up the same factor \((-1)^m\) on reversing order, so the Wronskian forces \(a_m=c b_m\) for all \(m\).

For \(n\ge3\), let \(\nu=(n-2)/2\), \(y=kx\), and write a degree-\(\ell\) separated solution as \(r^{-\alpha}Z_\alpha(r)P_\ell(y)\) where \(r=|y|\), \(\alpha=\nu+\ell\), and \(P_\ell\) is a homogeneous harmonic polynomial. The degree-\(\ell\) spherical harmonics are irreducible under \(SO(n)\); averaging matrix coefficients again selects any angular component with its radial ratio. Define the harmonic raising term \(P_{\ell+1,i}=y_iP_\ell-r^2\partial_iP_\ell/(2\alpha)\). The Bessel recurrences give
\[
 \partial_{y_i}\big[r^{-\alpha} Z_\alpha(r)P_\ell(y)\big]
 =-r^{-\alpha-1}Z_{\alpha+1}(r)P_{\ell+1,i}(y)
  +\frac{r^{1-\alpha}Z_{\alpha-1}(r)}{2\alpha}\partial_iP_\ell(y).
\]
This formula is identical for the two radial families. For \(\ell>0\) some \(\partial_iP_\ell\) is nonzero. Also some raising term is nonzero: if all vanished, summing against \(y_i\) would give \(1=\ell/(2\ell+n-2)\) for nonzero \(P_\ell\), impossible in this range. At degree zero the lowering term simply vanishes. Hence averaging and iterating connects every degree, proving the same radial mixing classification. [Bessel recurrence formulas](https://dlmf.nist.gov/10.6)

Normalize far fields by \(w=r^{-(n-1)/2}e^{ikr}F_w+O(r^{-(n+1)/2})\). The regularized outgoing wave in (3) becomes
\[
 \mathcal Rw(x)=\frac12\left(\frac{k}{2\pi}\right)^{(n-1)/2} e^{i\pi(n-1)/4}
       \int_{S^{n-1}} e^{ik\omega\cdot x}F_w(\omega)\,d\omega .
\]
Indeed the plane-wave spherical coefficient is \((2\pi)^{n/2}i^\ell(kr)^{-\nu}J_{\ell+\nu}(kr)\), and the outgoing coefficient per \((kr)^{-\nu}H_{\ell+\nu}^{(1)}(kr)\) is \(\sqrt{2/\pi}\,k^{-(n-1)/2}(-i)^\ell e^{-i\pi(n-1)/4}\). The fundamental-solution far constant is \(\gamma_n=e^{i\pi(3-n)/4}(k/(2\pi))^{(n-1)/2}/(2k)\); accordingly \(1/\gamma_n\) replaces \(4\pi\) in (1). The one-point Green probe is unchanged because the fundamental solution is normalized by \((-\Delta-k^2)\Phi_y=\delta_y\).
The direct quadrature experiment soft-shell-rigid-flux-check.py integrates the Green form itself on a sphere, using elementary degree-zero and degree-one radial functions. Its common-ratio rigid flux and unequal-ratio pure-rotation flux both had magnitude below \(2.1\times10^{-15}\); the unequal-ratio translation derivative agreed with \(8\pi i(c_0-c_1)/3\) to \(3.1\times10^{-8}\) at central step \(10^{-4}\). For an incident plane plus outgoing monopole and dipole with exactly zero backscatter, its translated-rotated flux agreed with (1) to \(1.4\times10^{-14}\). These fields test the analytic identities directly; the experiment does not assign Dirichlet walls to the elementary waves.
## 6. With the full complex column, unitarity removes the residual scalar

There is a measured version requiring no additional fundamental-source pairing. Take the known column \(F_D(\cdot,d)\) of the larger obstacle. A collision is equivalent, under the same spherical-separator hypothesis, to the existence of one \(V\in E_{\mathbb C}\) satisfying both bilinear germ conditions
\[
 b(V-I_d,T_g(V-I_d))=0,\qquad
 b(V,T_gV)=\gamma_n^{-1}
 \big[e^{ikd\cdot a}F_D(-R^\top d,d)-e^{-ik(Rd)\cdot a}F_D(-Rd,d)\big].
\]
Necessity was established above. For sufficiency first apply Section 2 or 5 to \(Z=V-I_d\). In the all-regular case \(V\) is regular through the sphere, so \(b(V,T_gV)=0\) identically. The second condition and the extraction (2) would force the nonempty soft obstacle's measured column to vanish, a contradiction. In the other case write \(Z=w+c\mathcal Rw\). All its self-correlations are zero. The real-space regularity of \(\mathcal Rw\) gives \(b(I_d,T_g\mathcal Rw)=b(\mathcal Rw,T_g I_d)=0\), so the only terms contributing to \(b(V,T_gV)\) are the cross-pairings of \(I_d\) and \(w\). Their formula is (1), with \(F_w\) as the far pattern. Equation (2) and angular continuation show \(F_w=F_D(\cdot,d)\).

The following last step is due to inner_variation's independent audit. Let \(A_D\) denote the usual full far-field operator acting on Herglotz incidence densities, with the same outgoing normalization as this note. It is a nonzero scalar multiple of the scattering operator minus the identity, and hence normal by unitarity for a real sound-soft wall. We may work in coordinates centered at the separating sphere to use the fixed constant multiplier \(\alpha_n=\tfrac12(k/(2\pi))^{(n-1)/2}e^{i\pi(n-1)/4}\) in (3). An origin shift only changes the known plane amplitude by a nonzero phase and unitarily conjugates the corresponding far operator. The extension \(V=I_d+w+c\mathcal Rw\) vanishes on \(\partial D\), so its outgoing far field \(F_w\) is the response to the incident distribution \(\delta_d+c\alpha_n F_w\), with the fixed plane-amplitude phase included if needed. The first summand already produces \(F_D(\cdot,d)=F_w\). Thus \(c A_DF_w=0\). Angular approximate identities at \(d\) lie in \(L^2\), and their images converge in \(L^2\) to the column by continuity of the kernel. Consequently the nonzero \(F_w\) lies in \(\overline{\operatorname{Ran}A_D}=(\ker A_D^*)^\perp=(\ker A_D)^\perp\). This forces \(c=0\). The resulting physical extension across the outer sphere satisfies both walls, finishing the equivalence.

This explicitly separates two roles of the data. The outgoing-outgoing null test controls the entire shape of the missed incoming profile. The measured phase-sensitive bilinear correlation identifies its accompanying outgoing far field; unitarity then forces the missed incoming coefficient to vanish. Both germ equations are polynomial of degree at most two in the shell coefficients and admit the finite coefficient-row reduction of Section 3. No approximate reconstruction from noisy shell eigenspaces is asserted here.
## 7. Distinct radiating inner components remove each other's regular ambiguity

A single sphere enclosing all of \(K\) is unnecessary in an important multicore case. Suppose \(K\) has finitely many components. For a candidate \(V\in E_{\mathbb C}\), let \(q_j\) be its conormal on inner component \(K_j\), with normal out of that solid, and let \(w_j=-S_{\partial K_j}q_j\) be the outgoing single layer. Green's identity on the shell writes
\[
 V=P_V+\sum_j w_j,\qquad P_V=S_{\partial D}(\partial_\nu V)
\]
there; \(P_V\) is regular on the full inside of \(D\). Signs agree with the negative outgoing layer of an actual soft obstacle. Write \(H=P_V-I_d\).

Suppose two disjoint inner groups \(G_1,G_2\) have free enclosing spherical collars inside \(D\), each collar enclosing precisely that group, with disjoint enclosed balls. No further restriction applies to the remaining components. On a collar around \(G\) form from the shell mode
\[
 Z_G=V-I_d-\sum_{j\notin G} w_j=H+w_G,\qquad w_G=\sum_{j\in G} w_j.
\]
If the plane-wave collision is physical, both \(Z_G\) pass their bilinear null tests independently. Conversely, suppose both tests pass and both outgoing \(w_{G_1},w_{G_2}\) are nonzero in their exteriors. The regular/irregular spherical coefficients of \(H+w_G\) separate here: \(H\) is regular through the ball and the outgoing field \(w_G\) supplies precisely the outgoing radial coefficients. Sections 2 and 5 yield \(H=c_G\mathcal Rw_G\) on each collar, hence throughout connected \(D\) by analytic continuation. In physical coordinates the Herglotz density of \(\mathcal Rw_G\) is the same common dimensional constant times the globally based \(F_{w_G}\), irrespective of the collar center: translating the center multiplies its angular profile and the Herglotz plane by inverse phases.

The two outgoing far patterns are linearly independent. If two nonzero fields from sources in disjoint balls had proportional patterns, Rellich would give proportionality throughout the common connected exterior of the balls. Each field would then extend regularly through its own source ball by the other field, using their agreement on an outside collar; the resulting entire radiating field would vanish. Thus the two spaces of possible \(H\) have zero intersection, giving \(H=0\). The original \(V\) is precisely the smaller obstacle's physical plane-wave total, and it vanishes on the outer wall as well. This is an exact test without a measured far pattern or separate point pairing once the two nonzero group conditions are verified. A sufficient geometric condition for \(w_G\ne0\) for each of two singleton groups is that \(k^2\) does not belong to the interior Dirichlet spectrum of that component: a zero exterior layer would have zero boundary trace, then zero interior solution, and its density would vanish by the normal jump, contradicting Cauchy uniqueness of the shell mode.

For a single such nonzero group the same proof gives the one residual \(c_G\mathcal Rw_G\) throughout \(D\). One outgoing point-source probe on its collar where \(\mathcal Rw_G\) is nonzero still determines whether it vanishes. Thus just **one** identifiable inner group with a separating spherical collar and nonzero own outgoing field already yields an exact geometric test for a nonspherical overall arrangement.
