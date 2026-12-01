# The two determinations at the exits of a trapped pocket

Fix the prescribed traveling plane, \(t=k^2>0\), and two distinct physical completions at a nonsmooth state where each has only its last nonzero chamber \(C_i\) left. Write \(E_i\) for the native fluid, \(U_i\) for its total pressure and \(T\) for the regularized reached region. The two fresh chambers contain private open balls in \(E_i\cap D_{3-i}^{\circ}\). These come from the two different fluid halfspaces at the exposed switch. Put \(B_i=\operatorname{int}\overline{C_i}\). This is a bounded connected open set contained in \(E_i\), since \(E_i\) is regular open. Everything below applies at arbitrary pressure amplitude and in every dimension of the problem. [Two-branch geometry](106-inward-access.md)

Let \(P\) be any component of \(E_1\cap E_2\) on which the two calibrated native pressures differ. It is bounded and disjoint from \(T\), by physical agreement on the reached open set and continuation. Every nonzero point of determination \(i\) in \(P\) belongs to \(C_i\), so \(P\subset B_1\cap B_2\) by density. Set
\[
 \Gamma_i(P)=\partial P\cap E_i,\qquad
 r_i(P)=\dim_{\mathbb R}\operatorname{span}\{U_i(x):x\in\Gamma_i(P)\},
\]
identifying complex pressure values with real two-vectors. A point of \(\Gamma_i(P)\) is on the opposite sound-soft wall, and in a small wall chart its entire fluid side belongs to \(P\). The two real native quadratures are independent on every ball in \(P\), by continuation in the connected native fluid to the traveling plane at infinity.

## A rank-two continuation cannot change the field in a pocket

Both \(\Gamma_i(P)\) contain relatively open patches with \(|U_i|>0\). Indeed take a nonzero point of \(P\) for determination \(i\), and join it to the private ball by a path in \(C_i\). The first exit from \(P\) lies in \(E_i\), where \(U_i\ne0\). Continuity gives the patch. It follows that the ratio \(|U_1|/|U_2|\) approaches both zero and infinity inside this same pocket, even restricting to points where both are nonzero. More generally the difference of any two positive-definite quadratic forms of the respective pressure pairs takes both strict signs. These are trace tests across *both* walls.

Let \(V_i(P)\) be the real plane of functions generated on \(P\) by the two native quadratures. Then
\[
                  \dim_{\mathbb R}(V_1(P)+V_2(P))\ \ge 3.       \tag{1}
\]
Every shared scalar has zero trace on all of \(\partial P\), since every boundary point is on at least one native wall. If the two planes coincided, both real quadratures of \(U_i\) would consequently vanish on \(\Gamma_i(P)\), contrary to the exit patch. Analyticity makes (1) a test on any single open ball in \(P\). In particular, a continuation assigning the same two-dimensional real phase space on every overlap, even with arbitrary constant changes of basis around loops, forces the *calibrated fields themselves* to agree on every common-fluid component. They then glue as a scalar complex Helmholtz solution on \(E_1\cup E_2\). If a separate enclosure budget requires a mismatched pocket, this rules out the crossing. It requires no choice of phase calibration on the individual trapped pockets. [Spectral budget requiring a mismatched pocket](../finite-list-spectral-budget-review.md)

## A count on all the opposite-wall openings

Exactly \(2-r_i(P)\) dimensions of \(V_i(P)\) are Dirichlet eigenmodes on \(P\) at \(t\). Indeed every phase already vanishes on the part of \(\partial P\) on its own wall. Vanishing on the rest is precisely orthogonality of its coefficient vector to the exit pressures defining \(r_i(P)\). For this implication on irregular \(P\), the continuous phase up to the boundary has compactly supported positive and negative level truncations in \(P\), converging in \(H^1\). Conversely a Dirichlet phase has zero trace on each smooth exit chart, hence vanishes there by continuity. Write
\[
 h(P)=4-r_1(P)-r_2(P)-\dim(V_1(P)\cap V_2(P)).
\]
This is exactly the dimension of the sum of the two native Dirichlet subspaces just identified, because their intersection is the intersection of the original planes. In particular \(r_i(P)\in\{1,2\}\). A shared scalar on \(P\) requires both owners' nonzero exit pressures to lie on fixed real lines, one line per owner, over *all* of their exit patches.

Put \(s(P)=1\) if for some owner a real linear functional of its pressure is nonnegative on its entire \(\Gamma_i(P)\) and strictly positive somewhere there, and \(s(P)=0\) otherwise. Then
\[
 \sum_{P}\left[h(P)+
   {\bf1}_{\,h(P)>0}\,{\bf1}_{\,h(P)\ge2\ \mathrm{or}\ s(P)=1}\right]
 \ \le\ \sum_P N_P^{\le}(t)
 \ \le\ \min_{i=1,2} N_{B_i}^{<}(t).                           \tag{2}
\]
The sums run over the mismatched pockets. For the last inequality, extend any finite collection of low Dirichlet eigenspaces of the pockets by zero into \(B_i\). Their direct sum is nonpositive for the shifted Dirichlet form. Its projection onto the strictly lower eigenspace in \(B_i\) is injective. A vector in the kernel would be a threshold eigenfunction by spectral expansion, and it vanishes on the private ball in the connected \(B_i\). Unique continuation gives zero. This argument also proves the estimate for arbitrarily many pockets.

For the first inequality, \(h(P)>0\) gives an eigenvalue at \(t\), and \(h(P)\ge2\) forces a strictly lower eigenvalue by ground-state simplicity. For the sign improvement, whenever \(\lambda_1(P)=t\), the positive Dirichlet ground state \(\phi\), extended by zero, gives a finite positive boundary measure
\[
 \mu_P=-(-\Delta-t)\phi^0,\qquad
              \int_{\Gamma_i(P)} U_i\,d\mu_P=0\quad(i=1,2).      \tag{3}
\]
To see positivity, use \(\eta\min(1,\phi/\epsilon)\) as a Dirichlet test for smooth \(\eta\ge0\). Its gradient term involving \(\eta|\nabla\phi|^2/\epsilon\) is nonnegative, and the other terms tend to the shifted form paired against \(\eta\). The measure is supported on the compact boundary, and on each exit chart it is the strictly positive density \(-\partial_\nu\phi\) by Hopf's lemma. Extend \(U_i\) by zero on its own obstacle and put a compact cutoff equal to one near \(\overline P\). This continuous \(H^1\) test can be mollified both uniformly and in \(H^1\). Its shifted pairing against \(\phi^0\) vanishes by the native Helmholtz equation, since \(\phi^0\in H^1_0(E_i)\). Outside \(\Gamma_i(P)\) its boundary values are zero, giving (3). A one-sided nonzero functional at an exit cannot integrate to zero. Thus \(s(P)=1\) excludes \(\lambda_1(P)=t\), proving (2).

In particular if one \(B_i\) has only one strictly lower eigenvalue, all but at most one mismatched pocket have \(r_1=r_2=2\). For the possible exception with a one-dimensional exit span, \(t=\lambda_1(P)\), and **each** owner has exit values of both strict signs under every real functional nonzero on its exit span. If both spans are lines in this pocket, the two resulting Dirichlet phases agree up to a real factor, by simplicity. At this first threshold, a single pocket with all exit values of one owner on one closed ray eliminates the proposed pair. This conclusion is per pocket even when there are several trapped components. The earlier four-phase convex-hull test concerns the union of mismatched pockets under a two-sided residual budget. [Joint sign and interface tests](../both-signs-in-the-mismatched-fluid.md)

When all the pockets have two-dimensional exit spans for both owners, their native phase planes are disjoint on each pocket and the wall test in (2) charges no eigenvalue there. When joint fluid is connected, the pocket tests have empty sums. Neither geometry is excluded by this argument. The trace restrictions use freely continued physical pressure on the other wall. They involve no passive-source relaxation or assumption of continuation through material. [Local source test](105-local-wall.md)
