# A single plane wave forces a full Dirichlet screen at the first ball dipole

Let \(n\ge2\), \(B=B_R(c)\), \(Q=B_{2R}(c)\), and \(a_n=j_{n/2,1}\), where \(j_{\nu,1}\) is the first positive zero of \(J_\nu\). Candidates are compact regular closed solids with connected exteriors, with the variational sound-soft condition. They can have arbitrarily many components. All comparisons use the full complex far field at one frequency and one prescribed traveling plane wave.

**Theorem 1.** For every \(\eta>0\) there is \(\epsilon(n,\eta)>0\) with the following property. If the true solid \(K\subset\bar B\) satisfies
\[
             {\rm cap}_Q(K)\le(1-\eta){\rm cap}_Q(\bar B),
\]
then the one wave identifies \(K\) among **all** such solids in \(\bar B\) for \(0<kR\le a_n+\epsilon(n,\eta)\). In \(n\ge3\) the same conclusion holds with ordinary whole-space Newtonian capacity in both places (possibly with a different \(\epsilon\)).

Here \({\rm cap}_Q(F)\) is the infimum of \(\int_Q|\nabla u|^2\) over \(u\in H^1_0(Q)\) with \(u\ge1\) quasi-everywhere on \(F\). The outer radius ratio is fixed, including in dimension two. The rival needs no capacity bound. The interval is existential. The common enclosing ball is part of the hypothesis.

**Theorem 2.** At unit scale, for each \(A<\infty\) there are \(\rho(n,A)>0\) and \(\epsilon(n,A)>0\) such that the same identification holds through \(k\le a_n+\epsilon\) if \(K\) can be covered by finitely many compact \(F_i\subset\bar B\) with
\[
             \max_i{\rm diam}(F_i)\le\rho,\qquad
             \sum_i{\rm cap}_Q(F_i)\le A .
\]
The pieces can overlap, cluster, or occur in unbounded numbers across a family. In dimension \(n>2\), rescaling back divides the sum of dimensional capacities by \(R^{n-2}\).

## What one physical field implies about all Sobolev test functions

Let \(D\Subset Q\) be a bounded domain with a connected compact real-analytic boundary \(S\) and connected exterior. Here \(Q\) can be any larger ball. Put \(V_F=H^1_0(Q\setminus F)\), extended by zero. Suppose \(K_j\Subset Q\) are compact sound-soft scatterers contained in shrinking neighborhoods of \(\bar D\), and the following hold.

1. \({\rm cap}_Q(K_j\cap L)\to0\) on every compact \(L\Subset Q\setminus S\).
2. The native zero-extended total fields \(U_j\) for \(k_j\to k>0,\ d_j\to d\) converge locally in \(C^1\) in the exterior of \(\bar D\) to the hard obstacle total \(U_D\) for \((k,d)\).

Then \(V_{K_j}\) converges to \(V_S\) in the sense of Mosco in \(H^1_0(Q)\). In particular all weak limits of energy-bounded admissible tests have zero trace on the entire \(S\), and all zero-trace tests, including the ones inside \(D\), have strong recovery sequences. The result permits an interior Dirichlet eigenfrequency.

For the strong recovery property first take a smooth test compactly supported away from \(S\). Multiply it by \(1-\theta_j\), where \(0\le\theta_j\le1\) is a capacitary cutoff of vanishing \(H^1_0(Q)\) norm, equal to one quasi-everywhere on the portion of \(K_j\) in that support. Approximation and diagonalization give recovery for every element of \(V_S\).

For the weak property start with an arbitrary subsequence and \(z_j\in V_{K_j}\) converging weakly in \(H^1_0(Q)\) to \(z\). Choose a real smooth cutoff \(\chi\) compactly supported in \(Q\), equal to one on a neighborhood of \(\bar D\). Set \(t_j=1/\max(1,\|\chi U_j\|_{L^2(Q)})\), \(w_j=t_j\chi U_j\). After taking a subsequence \(t_j\to t\in[0,1]\). Against the full test space \(V_{K_j}\) these fields satisfy
\[
   (-\Delta+1)w_j=f_j,\qquad
   f_j=(1+k_j^2)w_j-t_j(2\nabla\chi\cdot\nabla U_j+U_j\Delta\chi).
\]
The commutator lies in a fixed compact exterior set. The right side is bounded in \(L^2\). The energy identity bounds \(w_j\) in \(H^1_0(Q)\). Passing to a subsequence gives weak convergence to \(w\), strong \(L^2\) convergence, and strong \(L^2\) convergence of \(f_j\) to some \(f\).

Outside \(\bar D\), \(w=t\chi U_D\), hence \(w\) has zero trace on \(S\). Inside \(D\), \(v=w|_D\) satisfies \((\Delta+k^2)v=0\) by the strong recovery already proved for interior tests. The trace characterization for the smooth wall gives \(w\in V_S\). Take its strong recovery \(r_j\in V_{K_j}\). Testing the last equation with \(w_j-r_j\) shows \(\|w_j\|_{H^1}^2\to\|w\|_{H^1}^2\), so \(w_j\to w\) strongly in \(H^1\).

For any smooth \(\psi\) supported in the collar where \(\chi=1\), test with \(\psi z_j\in V_{K_j}\). Strong convergence of the first factor and weak convergence of the second allow passage to the limit. Integrating by parts on the two sides gives
\[
   \int_S (\partial_\nu v-t\partial_\nu U_D)\,
                        \overline{\psi\,{\rm Tr}_S z}\,dS=0 ,
\]
where both derivatives point out of \(D\). Both conormals are real analytic as functions of the wall coordinates by analytic boundary regularity for the homogeneous Dirichlet condition. If they agreed identically, glue \(v\) inside to \(tU_D\) outside. This gives a global Helmholtz solution with outgoing difference from \(t e^{ikd\cdot x}\), so it equals that plane wave. Its zero trace forces \(t=0\), then \(w=0\). But \(t_j\to0\) implies \(\|w_j\|_{L^2}=1\) eventually, a contradiction. Thus the analytic complex jump is nonzero surface-almost-everywhere on the connected \(S\). Varying \(\psi\) forces \({\rm Tr}_S z=0\), proving the weak property. [Analytic elliptic regularity, Morrey and Nirenberg](https://doi.org/10.1002/cpa.3160100204)

## Why a near-endpoint collision has this exterior field

Rescale \(B\) to the unit ball. For a distinct matched pair, orient the names so \(D_j\) has a material ball in the native exterior \(E_{K_j}\). Let \(G_j\) be the unbounded joint exterior and \(C_j\) a connected component of \(E_{K_j}\setminus\bar G_j\) containing such a ball. A cutoff of either real quadrature of the native total, restricted to \(C_j\), belongs to \(H^1_0(C_j)\). The two quadratures are independent by continuation to infinity and the traveling incident wave, and both have eigenvalue \(k_j^2\). The connected chamber has a simple strictly lower first eigenvalue. Consequently \(H^1_0(C_j)\), extended by zero to \(B\), has a three-dimensional subspace of Rayleigh quotients at most \(k_j^2\). These assertions require no boundary smoothness. [Variational discrepancy for regular closed solids](finite-waves-for-arbitrary-regular-closed-solids.md) · [Two real quadratures](few-prescribed-waves-for-planar-regular-closed-solids.md)

The first excited ball eigenvalue \(a_n^2\) has multiplicity \(n\). Orthogonalizing the trial space against the ball ground state gives two orthonormal vectors of energy at most \(k_j^2\). This rules out \(k_j<a_n\). Equality would make both vectors actual dipoles vanishing on the open material of \(K_j\), which is impossible. An empty native obstacle cannot match a nonempty one since its plane wave never vanishes. If \(k_j\to a_n\), compactness and the spectral gap give, after extraction, strong \(H^1_0(B)\) convergence of these vectors to two orthonormal real ball dipoles. Inside \(B\) the radial factor has no zero away from the origin. The common zero set of the two dipoles lies on the codimension-two linear plane orthogonal to their two axes. Its compact subsets are polar, including a point in dimension two.

On an interior compact away from this plane the sum of the absolute dipoles is bounded below. The differences between them and their zero-extended chamber approximants, localized and divided by that lower bound, therefore give capacitary cutoffs of vanishing norm for the portion outside \(C_j\). Remove a neighborhood of arbitrarily small capacity of the compact nodal plane before applying this argument. This proves \({\rm cap}_Q(L\setminus C_j)\to0\) on each interior compact and in particular \(|B\setminus C_j|\to0\). Since \(K_j\) misses \(C_j\), hypothesis 1 holds. [Ball dipole projection and interior capacity](../Schiffer_Ansh/scratchpad/soft-bare-ball-endpoint-shapes.md)

For hypothesis 2 take \(H_j=\mathbb R^n\setminus G_j\), the filled union. The original field in \(G_j\) is the physical field of \(H_j\). Indeed its cutoff zero extension from \(G_j\) is admissible: the native field has zero relative frontier values on \(\partial G_j\cap E_{K_j}\), and the positive and negative truncation argument on exterior compact cutoffs works for the component \(G_j\) just as for \(C_j\). Tests supported in \(G_j\) satisfy Helmholtz there; density gives the variational equation and the radiation condition is inherited. [Truncation at a rough relative frontier](finite-waves-for-arbitrary-regular-closed-solids.md)

We have \(C_j\subset H_j\subset\bar B\). At a fixed larger truncation ball, the Dirichlet spaces for \(H_j\) Mosco converge to those for \(\bar B\): strong recovery uses inclusion, and any energy-bounded weak limit vanishes almost everywhere in \(B\), by compact \(L^2\) convergence and \(|B\setminus H_j|\to0\). It has zero trace on \(\partial B\) and belongs to the limiting space. This argument also works with unrestricted outer trace. The truncated exterior variational equation uses the outgoing Dirichlet-to-Neumann map on the fixed outer sphere. Its real-part Gårding inequality is uniform for \(k_j\) in a compact positive band, by the fixed spherical map and the trace interpolation bound. If normalized physical solutions were unbounded in \(H^1\), divide by that norm. Every weak limit then solves the homogeneous limiting hard-ball problem by strong test recovery, and equals zero by outgoing uniqueness. Compact \(L^2\) convergence and the Gårding estimate contradict unit norm. The bounded solutions therefore converge weakly to the hard-ball total, and interior Helmholtz estimates give local smooth convergence throughout its exterior (enlarge the truncation as needed). Hypothesis 2 follows. [Exterior variational well-posedness](https://arxiv.org/html/2601.19456v1#S1) · [Fixed outer sphere estimates](../Schiffer_Ansh/scratchpad/soft-angular-threshold-margin.md)

## From the limiting screen to measurable capacity conditions

For the unit ball write \(S=\partial B\) and define
\[
 T(K)=\sup_{u\in V_K,\ \|\nabla u\|_{L^2(Q)}\le1}
                                      \|{\rm Tr}_S u\|_{L^2(S)} .
\]
The weak Mosco property and compactness of \(H^1(Q)\to L^2(S)\) imply \(T(K_j)\to0\) along every near-endpoint collision for the native member on which the other protrudes. For nonnested pairs this applies to both members separately. For nested pairs it applies to the smaller, and inclusion gives \(T(\text{larger})\le T(\text{smaller})\). Thus it holds for either choice of the truth along any sequence of distinct matching pairs. The larger member of a nested pair need not have a free interior limit.

Write \(p_K,p_B\) for the equilibrium potentials in \(Q\) of \(K,\bar B\), respectively. Then \(p_B-p_K\in V_K\), and orthogonality to \(p_K\) gives
\[
 \|\nabla(p_B-p_K)\|_2^2={\rm cap}_Q(\bar B)-{\rm cap}_Q(K)=:\Delta .
\]
The spherical equilibrium charge of \(p_B\) is uniform of total mass \({\rm cap}_Q(\bar B)\). Testing it against \(p_B-p_K\) gives \(\int_S(1-p_K)\,dS=|S|\Delta/{\rm cap}_Q(\bar B)\). Consequently
\[
                    T(K)\ \ge\ \frac{\sqrt{|S|\Delta}}{{\rm cap}_Q(\bar B)} .
\]
Thus both members of every near-endpoint collision have capacity tending to the full ball capacity. Sequential contradiction proves Theorem 1. The same argument works with \(Q=B_L\) for every fixed \(L>1\). In \(n\ge3\) the Newtonian equilibrium potential of \(K\) is bounded outside the unit ball by \(|x|^{2-n}\). Its positive part above \(L^{2-n}\), divided by \(1-L^{2-n}\), is an admissible condenser potential in \(B_L\). Therefore
\[
        {\rm cap}_{\infty}(K)\ \ge\
              (1-L^{2-n})^2{\rm cap}_{B_L}(K).
\]
Take the lower limit along the colliding sequence, then send \(L\to\infty\), using the ball formula and monotonicity in \(K\).

For Theorem 2 suppose the diameter bounds \(\rho_j\to0\) and the sums of capacities are bounded by \(A\). For each nonempty \(F_i\) choose \(b_i\in F_i\). Its equilibrium potential \(p_i\) in \(Q\) is bounded by that of \(\bar B_{\rho_j}(b_i)\) in \(B_4(b_i)\) by comparison. The latter radial potential is at most \(1/2\) at \(s_j=\sqrt{4\rho_j}\), by the logarithmic formula in dimension two and the power formula in higher dimensions. Hence \(h_i=(2p_i-1)_+\) is supported in \(\bar B_{s_j}(b_i)\), equals one quasi-everywhere on \(F_i\), has squared gradient norm at most \(4{\rm cap}_Q(F_i)\), and squared \(L^2\) norm at most \(C_n s_j^2{\rm cap}_Q(F_i)\) by Poincaré after zero extension. For the finite maximum \(h=\max_i h_i\) these estimates sum. Thus \(h\rightharpoonup0\) in \(H^1_0(Q)\). Take a smooth \(\zeta\) compactly supported in \(Q\) and equal to one around \(\bar B\). The uniformly energy-bounded \(\zeta(1-h)\in V_K\) converge weakly to \(\zeta\) and have traces converging strongly to one on \(S\). This contradicts \(T(K_j)\to0\) for either member of a collision. Taking simultaneously \(\rho_j,\epsilon_j\downarrow0\) proves the existence of the two constants.

The general screen argument also has an all-frequency consequence for a fixed analytic reference \(D\). On any compact positive frequency band, \(D\) is distinguished from all sufficiently fine arrays of bounded total piece capacity contained in a sufficiently thin two-sided collar of \(S\). Otherwise a sequence with both the mesh and collar width tending to zero would have the physical exterior field of \(D\) on every exterior compact by equality in the unbounded common exterior (use the exterior of the thin tubular neighborhood). Its limiting space would force zero trace on \(S\), contradicting the same maximum-of-cutoffs test. This applies at an interior resonance as well. It leaves open two general smooth obstacles of comparable capacity at a prescribed frequency.

Only **one boundary patch** needs the array cover in Theorem 2. Fix \(0<\delta<1\) and \(A<\infty\). The conclusion holds with \(\epsilon,\rho\) depending on \(n,\delta,A\) if the cover is available just for \(K\cap B_\delta(p)\) for some \(p\in S\). The rest of the true solid and the entire rival are unrestricted in \(\bar B\). In a countersequence take \(p_j\to p_*\) and choose a smooth \(\zeta\) supported in \(B_{\delta/2}(p_*)\) with nonzero trace on \(S\). The same admissible test \(\zeta(1-h)\) contradicts \(T(K_j)\to0\). In particular a near-endpoint collision in any one patch covered by increasingly small pieces requires their summed capacity to diverge there.

For example, in three dimensions a cover on the patch by balls of radii \(r_i\) centered in \(\bar B_R(c)\) can use the geometric budget \(\sum_i r_i/R\). In dimension two it can use \(\sum_i1/\log(R/r_i)\). Indeed for \(r_i<R/2\) the capacity of each clipped piece in \(Q\) is bounded above by that of the radius-\(r_i\) ball in the concentric radius-\(R\) ball about its own center, which lies in \(Q\). The elementary annular formula gives the indicated bounds up to a fixed dimensional constant and the capacity scaling in dimension three.

There is a local capacity consequence for the native member of a near-endpoint collision on which its rival protrudes. For \(U\Subset Q\) open and \(F\Subset Q\) compact,
\[
 \liminf_j{\rm cap}_Q(K_j\cap U)\ge {\rm cap}_Q(S\cap U),
 \qquad
 \limsup_j{\rm cap}_Q(K_j\cap F)\le {\rm cap}_Q(S\cap F).
\]
For the lower bound take the truncated equilibrium potentials \(0\le p_j\le1\) for \(K_j\cap U\) and any smooth \(\zeta\) supported in \(U\). Then \(\zeta(1-p_j)\in V_{K_j}\). The weak Mosco condition gives zero trace on \(S\) for its limit, so the weak limit of \(p_j\) equals one quasi-everywhere on \(S\cap U\) by localizing on the smooth interface. Lower semicontinuity of energy gives the bound. For the upper bound enclose \(S\cap F\) in an open neighborhood of capacity within any positive tolerance of its own capacity. The rest of \(F\) is a compact set away from \(S\), where the obstacle capacity tends to zero. In particular the two estimates give limiting capacity on patches cut out by a smooth transverse boundary, whose intersection with \(S\) is polar.

When the cover is available on the entire collar array, the fixed reference \(D\) may even be a **bounded Lipschitz domain with connected exterior**, with no analyticity condition. To see this, suppose a sequence of arrays lies in shrinking collars of \(\partial D\) and matches the fixed reference at \(k_j\to k>0,d_j\to d\). Every compact portion of the exterior eventually connects to infinity outside the collar, by connectedness and a finite cover with compact fluid paths. Hence the physical fields on it converge to the reference field by continuity of the fixed Lipschitz forward problem. The compactness and strong-recovery proof for the normalized fields \(w_j\) above goes through up to and including strong \(H^1\) convergence: zero trace and the characterization of \(V_S\) hold for Lipschitz walls. For each smooth test \(\phi\) in the collar where \(\chi=1\), the functions \(\phi(1-h_j)\in V_{K_j}\) now converge weakly to \(\phi\). Test the equation with these functions and use strong convergence of \(w_j\). The interior limit and the limiting exterior field then solve the free Helmholtz equation across the entire wall in the distributional sense. They glue to an entire solution, and the same plane-wave and normalization contradiction applies. This uses no assertion about pointwise boundary conormals of a Lipschitz domain. Consequently on every fixed compact positive frequency band a sufficiently fine bounded-capacity array in a sufficiently thin boundary collar is distinguished from that domain, uniformly in the prescribed direction.

## A positive gap in the measured far field on compact frequency bands

In the general screen lemma the convergence of exterior fields in hypothesis 2 can be replaced by convergence of their far fields in \(L^2(S^{n-1})\) to that of the hard reference. In fact weak \(L^2\) convergence suffices. In particular, for a **fixed Lipschitz reference solid**, fixed compact positive frequency band and finite capacity budget \(A\), there exist collar width, maximum piece diameter and \(\gamma>0\) such that every array as above and every incident direction satisfy
\[
       \|u^\infty_{K}(k,d)-u^\infty_{\bar D}(k,d)\|_{L^2(S^{n-1})}
                                                        \ \ge\ \gamma .
\]
Neither the separating scale nor \(\gamma\) is evaluated here.

Here are the normalization details needed when only far fields are known. Take a fixed truncation ball \(T\) strictly containing \(\bar Q\). Pass to a subsequence with \(s_j=1/\max(1,\|U_j\|_{H^1(T)})\to s\) and with \(s_j U_j\) weakly convergent in \(H^1(T)\), strongly in \(L^2(T)\). Subtract the incident plane times \(s_j\). On the outer sphere the traces of these scaled scattered fields converge weakly in \(H^{1/2}\); the fixed-sphere exterior Dirichlet solution and far-field map depend continuously in operator norm on the positive wavenumber. The exterior solution of the limiting trace consequently has far field \(s\,u^\infty_{\bar D}(k,d)\). Its Cauchy data glue to the interior weak limit in the free collar of \(\partial T\), by the variational equation with the outgoing map on \(\partial T\). Rellich uniqueness and continuation identify the total limit with \(sU_D\) in the connected exterior of \(\bar D\). Interior estimates give strong local smooth convergence there for the **scaled** fields, which is all the commutator proof uses.

Use \(w_j=\chi s_j U_j\) in the strong-recovery proof and in the conormal identities. There is again a nonzero jump if \(S\) is connected analytic. Indeed if the jump vanished, the limiting field would glue to the entire plane \(s e^{ikd\cdot x}\), whose zero trace forces \(s=0\). For the Lipschitz collar-array application, testing with \(\phi(1-h_j)\) forces exactly this gluing. In either case, once \(s=0\) and the glued field is zero, the normalized weak limit is zero throughout \(T\). The fixed-sphere Gårding estimate applied to \(s_j U_j\), with incident boundary forcing \(O(s_j)\), and strong \(L^2(T)\) convergence give \(\|s_j U_j\|_{H^1(T)}\to0\). This contradicts the unit norm in the normalization when \(s_j\to0\). For the gap assertion take a contrary sequence with collar widths, piece diameters and far-field differences all tending to zero, and pass to limiting incidence and frequency. The reference far field is continuous on this compact parameter set, so the preceding contradiction applies. [Fixed-sphere variational formulation](https://arxiv.org/html/2601.19456v1#S1)

## A numerical upper bound on the array capacity

There is also a purely electrostatic estimate. Put \(E={\rm cap}_Q(\bar B)\). For arrays as in Theorem 2 with maximal diameter tending to zero and \(\limsup_j\sum_i{\rm cap}_Q(F_{ij})\le A\), one has
\[
                 \limsup_j{\rm cap}_Q(K_j)\ \le\ \frac{EA}{E+A}.
\]
For this estimate improve the cutoffs in the preceding proof. Choose \(s_j=4\exp(-\sqrt{\log(4/\rho_j)})\). The radial potential of \(\bar B_{\rho_j}(b_i)\) in \(B_4(b_i)\) has value \(\delta_j\to0\) at \(s_j\). For example it equals \(1/\sqrt{\log(4/\rho_j)}\) in dimension two. Put \(h_i=(p_i-\delta_j)_+/(1-\delta_j)\) and take their maximum \(h_j\). Now \(\limsup\|\nabla h_j\|_2^2\le A\) while \(h_j\rightharpoonup0\) in \(H^1_0(Q)\). The functions \(z_j=p_B-h_j\) vanish quasi-everywhere on \(K_j\). In the gradient inner product,
\[
 \langle p_B-p_{K_j},z_j\rangle
     =\langle p_B,z_j\rangle\to E,\qquad
 \limsup\|\nabla z_j\|_2^2\le E+A .
\]
Cauchy–Schwarz gives \(\liminf\Delta_j\ge E^2/(E+A)\), as claimed. The bound applies for arbitrarily large finite \(A\), including when the elementary sum bound exceeds the capacity of the entire enclosure.
