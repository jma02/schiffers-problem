# The exact residual of all exterior reporting contours

Let \(W\) be a verified nonempty sound-soft solid with smooth connected interior and connected exterior in dimension \(n\ge2\). Fix one traveling plane at wavenumber \(k>0\) and its physical total \(U\). Suppose the family under test includes \(W\) and seeks additional solids buried in \(W\). For each smooth connected reporting domain \(Q\) with connected exterior and \(W\Subset Q\), take \(k^2\) outside its Dirichlet spectrum. Use the true phase energy on \(Q\setminus W\), divided by \(2\pi\), in the angular boundary-work form \(M_Q\). The family contains its outer wall, so this energy is known. Write \(N_Q^<\) and \(N_W^\le\) for the corresponding empty Dirichlet counts at \(k^2\), including multiplicities. Let \(e_W\) be the dimension of the real linear combinations of \(\Re U,\Im U\) extending to entire Helmholtz solutions. It is at most one and is determined by the single measured far field via its antipodal conjugate. [Angular form and exact energy](../angular-boundary-tests-for-the-buried-list.md) · [Entire-extension test](../nested-spectral-index.md)

For \(P=\operatorname{span}_{\mathbb R}\{\cos,\sin\}\), or the full space of real analytic periodic phase profiles, one has the **attained minimum**
\[
 \min_Q\bigl[N_Q^<-n_{\le0}(M_Q|_P)\bigr]=N_W^\le-e_W.                 \tag{1}
\]
Every sufficiently close outer parallel \(Q\) attains it. On these parallels \(M_Q\) is positive semidefinite even on the full profile space. Its kernel consists precisely of the \(e_W\) extendible first harmonics. Thus the two physical quadratures already achieve the same optimized count as all analytic profiles. The result permits an interior resonance of arbitrary multiplicity. It specifies the exact residual of this exterior test for a verified outer wall and gives no general bound on tests inside that wall.

## Saturation at a thin outer collar

Write \(q(v,w)=\int_Q(\nabla v\cdot\nabla w-k^2vw)\). For a real analytic periodic \(f\), let \(v_f=|U|f(\arg U)\) in the exterior, zero in \(W\), with value zero at physical zeros. The homogeneous profile is Lipschitz on the complex plane. Let \(p_f\) be its empty Helmholtz lift in \(Q\) with the same boundary trace and \(z_f=v_f-p_f\in H^1_0(Q)\). At the specified exact energy,
\[
 M_Q(f,g)=q(z_f,z_g),\qquad q(z_f,H^1_0(W^\circ))=0 .
\]
The first identity is the angular boundary-work representation. The second follows because \(v_f=0\) in the material and \(p_f\) solves the weak empty equation. The lift map \(f\mapsto z_f\) is injective. If \(z_f=0\), its empty lift vanishes on open material and hence everywhere in \(Q\). In an exterior collar ball where \(U\ne0\) and \(\nabla\arg U\ne0\), the profile then vanishes on a phase interval, hence everywhere. Such a ball exists in every open exterior collar: constant phase there would give a globally vanishing real quadrature by continuation, contrary to traveling incidence at infinity.

Let \(E_W\) be the space of all material Dirichlet modes at or below \(k^2\), extended by zero. If \(z_f\in E_W\), then \(p_f=v_f\) in the free collar. In its nonzero fluid the Helmholtz equation for \(p_f\) gives
\[
 0=(\Delta+k^2)v_f=|U|\,|\nabla\arg U|^2(f''+f)(\arg U).
\]
Consequently \(f''+f=0\) on a phase interval and hence on the phase circle. Its physical real quadrature glues to \(p_f\) across the reporting boundary, giving an entire extension. Conversely an extendible quadrature has its entire extension as \(p_f\), so \(z_f\) equals its negative on \(W\) and vanishes in the exterior. It belongs to the material threshold eigenspace and pairs to zero with every \(z_g\). In particular, the intersection of the lifted profiles with \(E_W\) has dimension \(e_W\). Two independent entire extensions would make the complex scattered field entire and outgoing, hence zero. The incident plane itself cannot vanish on the soft wall.

For any guard the sum of \(E_W\) and any nonpositive profile trial space is nonpositive, with intersection of dimension at most \(e_W\). Its dimension is at most \(N_Q^<\) by nonresonance. This is the earlier lower bound in (1). [Earlier exterior-wall bound](../limits-of-all-angular-guard-tests.md)

Now take outer parallels \(Q_\epsilon\) of \(W\). Their Dirichlet eigenvalues converge in each fixed index to those of \(W^\circ\), by a smooth change of domain tending to the identity. Strict domain monotonicity puts all material levels at threshold strictly below it on \(Q_\epsilon\): a threshold equality for an index under strict enlargement contradicts continuation of a zero-extended trial eigenfunction from the spare open collar. The next higher material level stays strictly above. Hence for every sufficiently small positive \(\epsilon\) the outer problem is nonresonant with \(N_{Q_\epsilon}^<=\dim E_W\). These assertions also cover \(\dim E_W=0\). [Strict counts for thin enlargements](../../Schiffer_Ansh/scratchpad/soft-hollow-enclosure-spectral-count.md)

On any such guard, a negative profile lift or an isotropic lift outside \(E_W\) would give a nonpositive space of dimension \(\dim E_W+1\) upon adjoining it to \(E_W\). A negative lift in \(E_W\) is impossible by the orthogonality above. Thus the profile form is positive semidefinite and all its null vectors are exactly the identified entire quadratures. This proves equality and attainment in (1), even when the verified wall itself is resonant. In particular if \(N_W^\le-e_W\ge3\), all these exterior tests, optimized over contour and profiles, leave room for the three-mode charge of one chamber. The sign condition alone cannot settle the remaining buried alternative.

## Pooling measurements from several contours

The same residual survives a joint Gram test using all cross pairings between corrected lifts at **arbitrary overlapping cuts**. Let \(Q_1,\ldots,Q_s\) be any finite collection as above. Extend the corrected lifts \(z_{j,f}\) from each cut by zero into one nonresonant reporting domain \(\Omega\) containing them. A cut containing all the others may itself serve as \(\Omega\). Let \(Z\) be the real span of these vectors, admitting arbitrary analytic profiles. Then
\[
 N_\Omega^<-n_{\le0}(q_\Omega|_Z)\ \ge\ N_W^\le-e_W.                    \tag{1a}
\]
Here the index is taken on the actual lift space to account for vectors repeated at different cuts. The joint test may include every mixed entry, even those with different profiles on the two cuts. The minimum over finite families equals the right hand side, because one thin parallel attains it.

Indeed \(q_\Omega(Z,E_W)=0\). Suppose \(z=\sum_j z_{j,f_j}\) belongs to \(E_W\), with all terms at each cut combined into one profile. The intersection of the finitely many cuts contains a full neighborhood of \(W\). In its exterior collar the sum vanishes, so
\[
   |U|F(\arg U)=p,\qquad F=\sum_j f_j,\quad p=\sum_j p_{j,f_j}.
\]
The right side solves Helmholtz throughout this neighborhood of \(W\). A collar ball with nonzero phase gradient therefore gives \(F''+F=0\) on a phase interval and analyticity gives the identity on the circle. The physical quadrature with profile \(F\) glues across the full collar to \(p\) inside. It has an entire extension and \(z=-p\) in \(W\). In particular if \(F=0\) the material vector is zero by continuation. Thus every material direction in the joint lift space belongs to the same \(e_W\)-dimensional space, regardless of how the cuts meet outside this collar. Adjoining \(E_W\) to an arbitrary nonpositive subspace of \(Z\) proves (1a).

One may also adjoin finitely many tests in \(H^1_0(\Omega)\) which solve the homogeneous Helmholtz equation throughout a neighborhood of \(W\). Each pairs to zero with \(E_W\), and their sum simply changes the regular function \(p\) in the collar proof. This includes tests supported with positive clearance from the material, and synthetic exterior-collar defects whose computed exterior trial vanishes near \(W\) and whose subtracted empty lift is regular there. All their mutual and measured cross pairings may be used in the same Gram matrix. Under these hypotheses adding them cannot reduce the optimized residual below (1).

For a proper nonempty regular closed submatch in \(W\), this pooled inertia is a valid chamber test. Each pooled lift is Helmholtz inside \(W^\circ\), hence form-orthogonal to the Dirichlet trials of every charged chamber there. Any pooled lift in their span vanishes on the submatch's open material ball and consequently throughout the connected \(W^\circ\) by continuation. Because the chamber trials are supported in \(W\), the common vector is zero. Their \(3h\)-dimensional nonpositive space therefore adds directly to every nonpositive joint trial space. The bound \(3h+n_{\le0}(q_\Omega|_Z)\le N_\Omega^<\) follows at nonresonance. Equation (1a) gives its best possible budget over the indicated exterior cuts and controls.

## What an outward motion of the two measured quadratures can detect

For two nested, nonresonant reporting domains \(L\Subset Q\) with a common physical field on the free layer \(T=Q\setminus\overline L\), let \(M_L,M_Q\) be their two-quadrature work matrices. One has the stronger additive estimate
\[
 N_Q^<-n_{\le0}(M_Q)
 \ \ge\ N_L^<-n_{\le0}(M_L)+N_T^\le .                                  \tag{2}
\]
The collar itself may be resonant. For a single clock, split its defect on \(Q\) into its zero-extended defect on \(L\) and a remainder \(h\). The remainder is the inner empty lift minus the outer empty lift in \(L\), and the physical quadrature minus the outer empty lift in \(T\). It is form-orthogonal to both \(H^1_0(L)\) and \(H^1_0(T)\) because each restriction solves Helmholtz. Thus \(M_Q=M_L+B\) with \(B\) the Gram of the remainders. A strictly negative space of remainders adjoins directly to the nonpositive material-free trial spaces of \(L,T\) by orthogonality. Therefore \(n_-(B)\le N_Q^<-N_L^<-N_T^\le\). Intersecting a strictly positive subspace of \(M_L\) with a nonnegative subspace of \(B\) gives \(n_{\le0}(M_Q)\le n_{\le0}(M_L)+n_-(B)\), proving (2). The earlier monotonicity statement holds for all angular profiles. The additional collar count here uses the Helmholtz equation for the two first harmonics. [Existing moving-guard inequality](../limits-of-all-angular-guard-tests.md) · [Synthetic collar optimization](../finite-list-private-material-on-every-path.md)

On a smooth moving contour \(\Gamma_s=\partial Q_s\) with outward normal velocity \(V\), away from empty reporting resonances the two-phase matrix satisfies the measurable derivative identity
\[
 \frac{d}{ds}(M_{Q_s})_{ij}=
 \int_{\Gamma_s}V\,(\partial_\nu u_i-\partial_\nu p_i)
                       (\partial_\nu u_j-\partial_\nu p_j)\,dS .           \tag{3}
\]
Here \(u_i\) are the physical real quadratures and \(p_i\) their empty lifts. It suffices to polarize the one-clock identity. The derivative of the zero-filled physical energy is its smooth energy density times \(V\) on the moving boundary. For the empty lift \(p\), its derivative at fixed spatial points has boundary trace \(V(\partial_\nu u-\partial_\nu p)\) by differentiating the Dirichlet condition in normal coordinates. Differentiating its energy adds \(2\int_{\Gamma_s}\partial_\nu p\, V(\partial_\nu u-\partial_\nu p)\) to its own boundary energy density term. Tangential gradients and boundary values coincide, yielding (3). Smooth identification of the moving domains and invertibility of the shifted Dirichlet problem justify differentiating the lifts. When \(V\ge0\) is positive on a patch, the derivative is positive semidefinite and its kernel is precisely the extendible clocks, provided the free layer between wall and contour is connected. Indeed vanishing conormal discrepancy on the patch gives equality of the two Helmholtz solutions throughout the layer by Cauchy uniqueness, then the entire extension by gluing. Thus local work variation is determined by the exterior field regardless of a proposed buried chamber.

For example, consider planar concentric reporting circles and an empty-disk resonance of radius \(R_*\). Let \(\Pi_*\) be the real orthogonal projection on the unit circle onto all angular orders for which \(J_m(kR_*)=0\), and \(f_{i,*}(\theta)=u_i(R_*,\theta)\). With ordinary angular measure, the singular part is
\[
 (M_R)_{ij}=-\frac{R_*}{R-R_*}
       \int_0^{2\pi}(\Pi_* f_{i,*})(\Pi_* f_{j,*})\,d\theta+O(1).          \tag{4}
\]
Indeed the relevant empty angular multipliers are \(kR J_m'(kR)/J_m(kR)=R_*/(R-R_*)+O(1)\) by the simple Bessel zero. The remaining multipliers are uniformly \(O(1+|m|)\) locally in \(R\), by the fixed-argument large-order series, and the physical traces are smooth on the collar. The diverging negative directions immediately above the pole therefore have rank equal to the rank \(r\le2\) of this measured angular Gram. If the finite limiting block on its kernel is nonsingular, the jump in the residual is exactly \(d-r\), with \(d=\operatorname{rank}\Pi_*\) the empty spectral multiplicity. To see this, split off the divergent invertible \(r\)-block. Its Schur complement has the same finite limit on both sides because its mixed block stays bounded and the inverse divergent block tends to zero. The empty count increases by \(d\) and the nonpositive measured inertia increases by \(r\). A coincident zero in the finite block requires a separate sign check. Formula (4) charges only the projection of the measured trace at an empty reporting resonance; it does not detect a change in any physical chamber.
