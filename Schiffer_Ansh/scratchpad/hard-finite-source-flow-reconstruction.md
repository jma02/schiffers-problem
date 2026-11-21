# Reconstructing hard or mixed solids from a finite real point-source signature

Assume one real angular source projection of the single complex measured column equals a finite sum of real monopole exponentials, with either sign of strength. The [scalar reconstruction formula](soft-room-real-phase-reconstruction.md) then gives a fixed real analytic Helmholtz phase \(v\) on \(\mathbb R^n\setminus P\), equal to the same real projection of every candidate's physical total field. The finite pole set \(P\) may be empty. The known scalar includes the regular Herglotz correction supplied by the perpendicular measured angular projection. The following results apply to all \(n\ge2\), to disconnected candidates with connected fluid exteriors, and to any unknown assignment of homogeneous hard or soft boundary conditions to their separate components.

## 1. Sign-domain gradient transport including Lipschitz walls

Every pole lies strictly inside every candidate. Near it the leading radial monopole dominates bounded regular terms; a pole in the physical exterior is impossible. A pole on an admissible Lipschitz wall is also impossible even without assuming pointwise boundedness of the physical field at corners: every exterior Lipschitz cone there would have divergent \(\int|\nabla v|^2\) for the radial monopole, while the physical scattering field is locally of finite energy. The assertion in two dimensions uses the logarithm, with gradient of order \(1/r\). Fix a known larger enclosing ball \(B\) with clearance for all candidates, by the support-normal argument using the original full one-wave far field. A thin annulus just inside its boundary is therefore forced fluid.

On each nonzero sign domain follow the smooth vector field

\[
                  X=\operatorname{sgn}(v)\,\nabla v.
\]

Both solid and fluid are invariant along an orbit as long as it stays in the sign domain and avoids the poles. Soft walls cannot enter a nonzero domain. On a hard Lipschitz wall the smooth known scalar has zero weak normal derivative, hence \(X\cdot\nu=0\) almost everywhere. In a local sign-domain box this gives \(X\cdot D\chi_K=0\) distributionally by Gauss–Green. The smooth local flow preserves \(\chi_K\) along its characteristics, for example by applying the weak identity to a test density transported backwards by the smooth flow Jacobian. In particular the image of the regular open solid agrees with it almost everywhere in flow boxes and thus exactly as a regular open set; the same holds for its exterior. This avoids assuming a classical normal at a possible Lipschitz corner. For hard candidates of known uniform type the full \(\nabla v\) flow may also be followed across \(v=0\).

Any orbit in a nonzero domain which enters the known exterior annulus is fluid. Any orbit which approaches a pole enters a neighborhood filled by each individual candidate, hence is solid. No uniform radius of the latter neighborhoods across candidates is required. Increasing signed time makes \(|v|\) nondecreasing. At a real pole this points towards the pole regardless of the sign of its strength. These two saturated classes are computable from the single scalar, and dense coverage of physical space by them is already a sufficient uniqueness and reconstruction criterion even for Lipschitz rivals, without nondegeneracy assumptions. If two opposite forced assignments meet there is no generator in the tested class.

## 2. Finite reconstruction using the extrema of the scalar

Assume the critical points of \(v\) in the enclosing ball off its poles are Morse. There are only finitely many: the gradient has no zeros sufficiently near a monopole, and all critical points in a compact neighborhood of the remaining closed ball are isolated (one may choose the enclosing sphere away from critical points). Except for a closed nodal set and a nowhere dense or measure-zero exceptional family, each starting point is classified by a pole, by the outside, or by one of finitely many attracting extrema: a positive maximum of \(v\) or a negative minimum of \(v\). Indeed a forward signed trajectory has \(|v|\ge|v(x)|>0\). If it does not approach a pole or the outside, it lies in a compact puncture-free set. Its omega-limit is connected and consists of critical points, since the bounded increasing \(|v|\) has derivative \(|\nabla v|^2\) and no noncritical point can recur. The finite critical list makes the limit one point. The stable sets of the nonattracting Morse critical points have lower dimension by the stable manifold theorem, and countably many finite-time flow images of the local stable disks have zero volume. Thus these exceptions cannot hide a portion of an admissible regular open solid. This argument also proves the weaker required density of handled starting points.

At an attracting extremum \(p\) of nonzero value, choose an all-solid or all-fluid state if \(p\) is respectively interior to the candidate or its exterior. In that case the whole basin inherits that state. To give a finite list covering also a hard candidate wall *through* \(p\), impose the following **measured Hessian test**: the symmetric matrix \(DX(p)\) has simple negative eigenvalues, with their absolute values between \(a>0\) and \(b<2a\). This need only be imposed at as yet undecided extrema. For each such \(p\) there are at most \(n\) possible invariant \(C^2\) hypersurface germs through it, with two possible choices for the solid side.

Here is a direct analytic linearization for this precise eigenvalue range. Translate \(p\) to zero, write \(X(x)=Ax+R(x)\) with \(R=O(|x|^2)\), and let \(\Phi_t\) be its flow. In a sufficiently small complex ball the decay estimate \(|\Phi_t(z)|\le e^{-(a-\epsilon)t}|z|\) holds for \(t\ge0\): take the real part of the Hermitian product with \(Az+R(z)\) and use symmetry of \(A\). Choose \(2(a-\epsilon)>b\). The uniform limit

\[
 L(z)=\lim_{t\to\infty}e^{-tA}\Phi_t(z)
     =z+\int_0^\infty e^{-tA}R(\Phi_t(z))\,dt
\]

is holomorphic, has derivative identity at zero, and satisfies \(L(\Phi_t z)=e^{tA}L(z)\). In these coordinates the tangent hyperplane of any invariant \(C^2\) wall at zero is \(A\)-invariant, hence is the orthogonal complement of one of the \(n\) simple eigendirections. Write its graph as \(y_j=h(y_{\widehat j})\) with \(h=O(|y_{\widehat j}|^2)\). Invariance under the linear contraction implies

\[
 |h(y)|=e^{|\lambda_j|t}|h(e^{tA_{\widehat j}}y)|
       \le C e^{(b-2a)t}|y|^2 .
\]

Let \(t\to\infty\): the graph is identically its tangent hyperplane. Its germ and both sides are therefore explicitly determined by \(L\) and the Hessian.

Enumerate the \(2+2n\) states at each undecided extremum. Inside its basin continue each orbit until it enters the linearization chart. For a side state read the sign of the corresponding \(L\)-coordinate there; a zero lies on the selected invariant hypersurface. Those hypersurface trajectories form another null family. Thus for every state tuple the solid/fluid membership has been assigned on a dense full-measure subset of its complement of poles and nodal set. Recover the closed occupied set as the closure of the union of the sets assigned solid, including the forced pole basins; take its regular interior and reject inconsistent or inadmissible assignments. More formally one may use the closure of density-one points of the assigned solid set before taking interior, to disregard any artificial lower-dimensional choices. For any actual candidate this exactly recovers its footprint. Finally try the finitely many componentwise label assignments on each admissible configuration and compare the full forward column to the data. This gives its entire true \(C^2\) fiber. If \(M\) ordinary extrema require choices, the candidate geometry count is at most \((2n+2)^M\). Distinct labels on the same geometry cannot give the same incident-wave datum by Cauchy uniqueness. The rule constructs an exact-data list; it does not give finite computational working precision for arbitrary angular input.

If there are *no* ordinary attracting extrema left in the unclassified region, the pole and exterior flows instead reconstruct the unique admissible footprint even among Lipschitz rivals. This case needs neither simple Hessian eigenvalues nor local tangent-plane information at a wall. Necessary saddles along potential basin separators cause no problem, as their stable sets are disposed of by the density argument.

## 3. Binary reconstruction for Lipschitz walls when both phases continue

Suppose additionally that the perpendicular real projection \(w\) is globally known with the same common-exterior property, for example by a second finite real point-source signature of the **same** measured wave. Add its known poles to the forced solid list. Compute the preceding signed \(v\)-orbits; one may already declare an attracting extremum coinciding with a \(w\)-pole solid. At each remaining undecided attracting extremum require

\[
  \operatorname{span}\{\nabla w(p),A\nabla w(p),\ldots,A^{n-1}\nabla w(p)\}=\mathbb R^n,
       \qquad A=D(\nabla v)(p).
\]

For a simple Hessian this says that the other measured gradient has a nonzero projection in every eigendirection; no eigenvalue pinching is needed. Both smooth fields preserve each true hard Lipschitz wall in its open sign-domain neighborhood by the transport argument. Their joint orbit stays on the wall. At \(p\), because \(\nabla v(p)=0\), the iterated brackets \(\operatorname{ad}_{\nabla v}^j\nabla w(p)=(-A)^j\nabla w(p)\) span all of ambient space. The orbit is open by the smooth orbit theorem, contradicting containment in a Lipschitz hypersurface. Thus a hard wall cannot pass through \(p\), and its nonzero \(v\) value already rules out a soft wall. Only the two uniform states per basin remain. This gives an exact \(2^M\)-size geometry list for Lipschitz mixed candidates followed by the same forward comparison. The formula covers a \(w\)-pole reached in the interior of a \(v\)-trajectory because it is independently forced into every solid.

## 4. Why the local Morse and regularity qualifications matter

A smooth local Helmholtz field with a strict nondegenerate maximum can admit a continuum of tangent hard wall germs. For instance take \(v(x)=\sum a_j\cos(kx_j)\), \(a_j>0\). Coordinates \(y_j=\tan(kx_j/2)\) turn its gradient flow into \(\dot y_j=-k^2 a_j y_j\). Thus every \(y_n=C|y_1|^{a_n/a_1}\) is a Lipschitz invariant graph for \(a_n/a_1>1\), and they are all \(C^2\) for \(a_n/a_1>2\). At an isotropic maximum a linear model also allows arbitrary hyperplane tangents. Thus Morse regularity alone does not give the finite local list for the stated rival regularities.

The local obstruction can even occur in a *formal outgoing field with the prescribed incident plane*, without a claim that a passive solid generates it. Take the incident direction \(e_1\) and let \(f(r)=\Im\Phi_k(r)\), an entire radial real Helmholtz solution with \(f(0)\ne0\) and nonzero quadratic and quartic Taylor coefficients. Add to the complex total field pairs of purely imaginary-strength outgoing monopoles at \(\pm r e_j\) so that its real projection is \(\cos(kx_1)+\sum t_j(f(|x-r e_j|)+f(|x+r e_j|))\). This has zero real source signature, and is analytic near the origin. Its Hessian there is diagonal. The \(j\)th pair adds \(2t_j(aI+b e_j e_j^{\mathsf T})\), with \(a=f'(r)/r\), \(b=f''(r)-a\). For small \(r>0\), \(b\ne0\) by the quartic term and \(na+b=-k^2 f(r)\ne0\). Hence the real strengths can realize any desired diagonal Hessian at that critical point. For a strict negative Hessian the actual value is positive by the Helmholtz equation.

For example choose the smallest eigenvalue magnitude one, all other small ones distinct between one and \(1.1\), and the largest \(2.5\). There are no quadratic resonances \(\lambda_i=\lambda_j+\lambda_l\). Remove the quadratic vector-field terms by a near-identity quadratic coordinate substitution, dividing each monomial coefficient by its nonzero quadratic resonance denominator. The residual is cubic, and the linearization integral above then converges since \(2.5<3\). Thus this formal traveling-plus-outgoing field really has a continuum of local \(C^2\) wall graphs through its ordinary maximum. It verifies that the radiation behavior and single-wave angular illumination alone do not prove a finite local tangent-domain list; the other phase, extra spectral hypotheses, or global candidate geometry must enter.

**What worked.** Ascent of the absolute recovered field keeps every trajectory away from unknown soft walls and reduces its unresolved occupancy to finitely many attracting equilibria under the Morse hypothesis. The small spectral spread makes each \(C^2\) invariant germ through an extremum explicit; a second continued phase can remove those wall-through-extremum branches even at Lipschitz regularity. **What remains.** A general finite real source signature need not satisfy the Morse, pinching, coverage, or second-gradient tests. The one-scalar flow alone can have continuously many local invariant wall germs, even with a formally correct traveling-plus-outgoing asymptotic, and the local examples are not equal-data passive obstacles.

## 5. Filling a fixed pole ball and enumerating complete finite-source columns

Near every real monopole the radial derivative of \(|v|\) is at most \(-c r^{1-n}\) (including \(-c/r\) in the plane). The complete nonsingular remainder and the lower-order radial Helmholtz terms do not affect this strict uniform inequality after shrinking the ball. Thus **all** points of a sufficiently small fixed punctured pole ball are carried to the pole by \(X\). Section 1 forces this entire ball into every admissible candidate, with the available radius determined by the known formula alone. This strengthens the existence of some individual solid neighborhood at each pole.

When both real angular signatures are finite monopole sums, the full complex field is known and analytic throughout the punctured space. Force small balls around all poles, choosing for each a real phase for which its monopole coefficient is nonzero. Keep their radii strictly below the available forced bounds. The common measured outer enclosure minus the union of their inner open balls is compact and stays away from every singularity. In dimension two use the analytic scalar \(P=\det(\nabla v,\nabla w)\) for hard walls. It is not identically zero for a nonempty scattering datum, by the far-plane/outgoing gradient calculation. In dimension three use the [nontrivial Frobenius/real-zonal alternative](hard-analytic-collar-finiteness.md); in any dimension a measured nonzero ambient full-bracket determinant or real-zonal data supplies such a scalar. The gradient flows and brackets are tangent on a hard wall, or in the real-zonal case its two meridional gradients have to be collinear by measured symmetry. The product \(P|U|^2\) then vanishes on every hard or soft wall. Intersect its zero set with the compact puncture-free shell. This produces a compact real-subanalytic set of empty interior with finitely many complementary cells in physical space. Enumerate their solid/fluid occupancy (forcing known pole balls and outer fluid), recover the regular open solids and check their admissibility and full forward patterns. This gives an exact finite reconstruction for **every complete finite-monopole datum in the plane and in three dimensions among mixed \(C^2\) candidates**, and for the indicated measured classes in higher dimensions. No Morse or eigenvalue-spread assumption is needed. An empty pole set in this full-column case is an unscattered datum, impossible for a nonempty mixed passive solid by its soft trace or exposed hard support normal.

For a nonzero full-bracket scalar the same compact cell construction applies to Lipschitz walls: the invariant-set transport argument on each homogeneously hard component implies every joint orbit through it remains in the wall. A full-rank bracket there would make that orbit open. This includes the two-dimensional nonzero determinant. The real-zonal dimension-three fallback for hard *Lipschitz* components is a separate question, since the continuous-normal argument for excluding angular faces need not pass through a corner where the normal changes discontinuously. The \(C^2\) statement uses precisely the smooth-normal symmetry theorem cited above.

## 6. Sign-separated charge and measured nodal flux for each hard component

Use the distribution convention \((\Delta+k^2)v=\sum_{p\in P}q_p\delta_p\), so the divergent sign of \(v\) at \(p\) is minus the sign of the real charge \(q_p\). Let \(H\) be any proposed filled solid component carrying Neumann data on its wall; its neighboring candidate components need not have the same label. All integrals below involve the known scalar continued **inside** the filled component away from the finite poles. For any fixed smooth real test \(f\), excision of small pole balls and integration by parts give

\[
   k^2\int_H vf-\int_H\nabla v\cdot\nabla f
       =\sum_{p\in H}q_pf(p).
\]

Both \(v\) and \(\nabla v\) are locally integrable at a monopole. With \(f=1\) this is the signed-volume identity. For a trial subset of poles assigned to \(H\), its entire \(\nabla v\) flow preserves the component even across \(v=0\), because its own entire boundary is hard. Use flows to mark mandatory and forbidden points, and compare each measured source moment to the minimum and maximum possible integrals of its known integrand over the remaining occupancy region. This produces linear inequalities at arbitrarily many test functions; one need not assume the signs of all charges agree.

A cancellation-free version uses the measured strength of a real level surface. At any regular level \(t\) put \(F_H(t)=\int_{H\cap\{v=t\}}|\nabla v|\,dS\). Test with smooth approximations to the indicator of \(v>t\) or \(v<t\), constant near each pole. Coarea and the hard flux on the outer wall give

\[
 \begin{aligned}
 F_H(t)&= k^2\int_{H\cap\{v>t\}}v\,dx+\sum_{p\in H,\ q_p<0}|q_p|,\\
       &=-k^2\int_{H\cap\{v<t\}}v\,dx+\sum_{p\in H,\ q_p>0}|q_p|.
 \end{aligned}
\]

In particular the zero-level identity, including its singular nodal points interpreted by the regular-part nodal flux, is

\[
     2F_H(0)= k^2\int_H|v|\,dx+\sum_{p\in H}|q_p|.
\]

To justify the zero-level limit, the smooth sign approximations yield locally away from the poles the positive measure \((\Delta+k^2)|v|\). At regular nodal points ordinary graph coordinates give density \(2|\nabla v|\) relative to the nodal surface. Singular zeros have dimension at most \(n-2\): otherwise a codimension-one analytic stratum has zero Cauchy data for the analytic scalar. This critical part carries no mass: a cutoff on any small ball bounds the positive measure there by \(C r^{n-1}\) from local boundedness of \(\nabla v\), and covers of negligible \(\mathcal H^{n-1}\) measure finish. The hard wall intersects the regular zero set in surface measure zero even for a Lipschitz wall. At almost every density point of a positive-measure intersection the tangential derivative of the zero trace on that set is zero, and the hard normal derivative also vanishes, contradicting regularity of the zero. Thus weak convergence of the sign-approximation measures also gives their integrals over \(H\); at poles the sign is fixed and the original source contributes \(-|q_p|\). The same argument with \(v-t\) at any regular nonzero level gives the preceding cut formulas.

Consequently for any measured possible region \(H\subseteq W\) the nodal flux \(F_W(0)\) must exceed **each** total same-sign pole magnitude carried by \(H\), since both volume terms at zero have the favorable sign (use a weak inequality if the corresponding sign region is empty). Forced pole basins give positive known lower bounds on those volume terms. An uncharged hard component still needs positive nodal flux and hence must meet a regular real nodal sheet in its interior; confinement to one sign domain excludes it. These tests can rule out a hard label while leaving the same signed source subset allowed for a possible soft wall.

For an exact cancellation experiment in three dimensions let \(kR=1/10\), \(a=R/2\), \(q=R\). Use the real phase

\[
 v=\sin(kx_1)+q\bigl[\Re\Phi_k(x-ae_1)-\Re\Phi_k(x+ae_1)\bigr],
 \qquad \Phi_k(y)=e^{ik|y|}/(4\pi|y|).
\]

The zero sheet in \(B_R\) is exactly \(x_1=0\), with positive transverse derivative, since \(r\mapsto\cos(kr)/r\) is positive decreasing throughout the distances in question. Direct integration on the disk gives

\[
  F_{B_R}(0)=\pi kR^2+q\biggl[\cos(ka)-\frac{a}{\sqrt{a^2+R^2}}\cos(k\sqrt{a^2+R^2})\biggr]<0.88q.
\]

For example the integrand beyond \(k\) on the disk is \(q a[\cos(kr)/r^3+k\sin(kr)/r^2]/(2\pi)\), \(r^2=a^2+|x_\perp|^2\). The inequality follows already from \(\cos z\ge1-z^2/2\) at \(z=\sqrt5/20\) and \(\pi<22/7\). No hard component contained in this enclosure can carry either pole, since it would require flux at least \(q\). In particular an arbitrary reflection-symmetric trial component containing both passes the signed-volume test automatically: its net charge and \(\int_H v\) both vanish. The nodal-flux test rejects it with a strict margin. This is a field-signature and candidate-enclosure experiment at arbitrary prescribed dimensional \(k\) after scaling; no generating passive wall for that test field is being asserted.

**What worked.** The two Heaviside tests separate the charges of opposite signs and replace their possible cancellation by directly integrable scalar flux on a known nodal sheet. The full-source compact-cell argument removes Morse restrictions when both quadratures are globally available. **What remains.** A single recovered real phase may admit uncharged hard components straddling its nodal sheet; the nodal budget and flow rules do not automatically exclude every such component in an arbitrary enclosure.

## 7. Critical-point tests for charged and uncharged hard components

An uncharged hard solid component \(H\) satisfies \(\int_Hv=0\). The scalar cannot vanish identically there by analyticity on the punctured space and its traveling asymptotic. Thus the complete compact closure of the component contains points attaining its strictly positive maximum and strictly negative minimum. Both are critical points of the known ambient \(v\), even if the wall is merely Lipschitz: at an extremum on the closed flow-invariant set, \(d(v\circ\Phi_t)/dt=|\nabla v|^2\) at \(t=0\) forces this derivative to vanish. Consequently no uncharged hard component fits inside a measured attainable region containing critical points of only one sign. In the Morse case each component actually contains in its closure an *ambient* positive maximum and an ambient negative minimum. Indeed it contains a nonempty open set of each sign, and almost all points in these sets avoid the stable sets of all saddles and converge under signed ascent to the appropriate ambient extrema. Distinct components cannot share a point of their compact closures. Thus the number of uncharged hard components in any single admissible configuration cannot exceed either of the known counts of positive ambient maxima and negative ambient minima in the enclosure.

There is a strictly positive data-dependent saturation length even without Morse regularity. In a compact enclosing ball remove small pole balls without critical points. The analytic critical set on the remainder has a finite subanalytic stratification; \(v\) is constant on each connected critical stratum. Its positive and negative critical values are therefore separated from zero. The two signed critical sets in this compact region are disjoint compact sets of positive Euclidean separation whenever both occur. Every uncharged hard component must have diameter at least that separation. This requirement holds even when a very small Neumann eigenvalue is geometrically possible in a narrow-necked component.

A hard component carrying only charges \(q_p<0\) has \(v\to+\infty\) at all of its poles, yet \(k^2\int_Hv=\sum q_p<0\). It must attain an ordinary strictly negative critical value in its closure away from the poles. If all its charges are positive it similarly must attain an ordinary positive critical value. With Morse data the open sign set and stability argument again give an ambient extremum of the required opposite sign. This can exclude a hard label at arbitrary \(k\) even when the enclosure is too wide for a uniform small-volume estimate. In the one-sign-pole case it also yields a positive minimum possible distance scale from an assigned pole to a required opposite-sign critical set. Mixed-sign groups may run to both divergent signs without such finite extrema; Section 6 still constrains their total individual charge magnitudes through the nodal flux.

**What worked.** Conservation of the scalar volume moment and flow invariance give a compulsory *pair* of observed critical regions for source-free hard satellites and a compulsory opposite region for a one-sign charged group. **Limit.** A long thin hard component can have diameter above the critical-set separation while fitting in very small volume. The critical tests do not by themselves determine a component spanning the required observed sets.
