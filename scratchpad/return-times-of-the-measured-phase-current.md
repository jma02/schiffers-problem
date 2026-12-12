# Return times of the measured phase current in an ambiguity chamber

Fix a traveling incident plane, its wavenumber \(k>0\), and its attainable full complex far field in dimension \(n\ge2\). Write \(G=\operatorname{int}H_F\) for the bounded open region hidden from the common unbounded nonzero chamber. Let \(v_k\) be the volume of the ball with first Dirichlet eigenvalue \(k^2\). The field and its derivatives in the tests below are real-spatial analytic continuations of the measured exterior germ. All continuations follow the specified germ along the indicated path.

Suppose \(C\) is a bounded physical nonzero chamber of a matching solid. The argument uses continuity of the field to the frontier with value zero and finite Dirichlet energy there, so it applies also to the Lipschitz solids in the manuscript. Write \(U\) for the physical total in \(C\), \(\rho=|U|\), and
\[
 J=\operatorname{Im}(\overline U\nabla U),\qquad
 d\theta=J/\rho^2,\qquad \dot x=J(x).
\]
For an arbitrary fixed phase \(\alpha\), use the section
\[
 S_\alpha=\{x\in C:U(x)/\rho(x)=e^{i\alpha},\ J(x)\ne0\},
 \qquad d\Phi_\alpha=|J|\,d\mathcal H^{n-1}.
\]
The section is a smooth hypersurface, possibly disconnected. For \(0<\gamma\le 2\pi\), let \(\tau_\gamma(y)\) be the flight time from \(y\in S_\alpha\) until its continuously lifted phase first advances by \(\gamma\). For every \(\alpha\), almost every starting point for \(d\Phi_\alpha\) reaches that phase in finite time. In fact
\[
 \int_{S_\alpha}\tau_\gamma\,d\Phi_\alpha
 =|\{x\in C:0<(\arg U(x)-\alpha)\bmod 2\pi<\gamma\}|.
 \tag{1}
\]
In particular the integral over one full turn equals \(|C|\). The half-turn integral equals the volume of \(\{\operatorname{Im}(e^{-i\alpha}U)>0\}\) in \(C\). Each of the two half-turn volumes is at least \(v_k\) because each contains a nodal domain of a real Dirichlet eigenfunction at \(k^2\). [Dirichlet quadratures and the common hidden region](../finite-list/finite_list.tex)

## A finite-time rejection from a continued patch

Take a transverse measured patch \(P\) of the indicated phase, on a single continued determination just inside a proposed chamber. Follow its curves, including their field germs, until the smaller of an arbitrary finite time \(T\) and their first phase advance of \(\pi\). Write \(V_T\) for the integral of those stopped times against the initial measured density \(|J|\,d\mathcal H^{n-1}\) on \(P\). If a candidate realizes the patch in a bounded physical chamber contained in a reporting room \(B\subseteq G\), then
\[
                         V_T+v_k\ \le\ |C|\ \le\ |B|.                     \tag{2}
\]
The same formula uses any certified upper volume bound for \(C\). For several patches use the union of their initial spatial points on the one native phase section, counting overlaps once. Distinct initial points cannot visit the same point during their respective open half turns because each visited point has a unique most recent crossing of that phase. Lower bounds from spatially disjoint physical chambers add. Two different continued germs at one spatial point already exclude a simultaneous physical identification.

Thus \(V_T>|G|-v_k\) excludes **every** candidate realizing the patch in a bounded chamber. One can use just a certified segment of a transverse family. If a subpatch of flux \(f>0\) is known to persist on the continued branch without a half turn up to time \(T\), then \(Tf>|G|-v_k\) suffices. More generally any observed lengths \(0\le t(y)\le\tau_\pi(y)\) contribute \(\int_P t(y)\,d\Phi_\alpha(y)\) even if the subsequent trajectories are unknown. One exceptional trajectory can have infinite flight time. The flux of the set with \(\tau_\pi>T\) is at most \((|C|-v_k)/T\). These tests can use a common enclosure for several possible continuations without identifying the unknown inner wall.

There is also a local volume test. For any measurable observation region \(Q\) and these same stopped segments, a physical chamber requires
\[
   \int_P\int_0^{t(y)} {\bf1}_Q(X_s(y))\,ds\,d\Phi_\alpha(y)
                          \le |Q\cap B|.
\]
This tests repeated spatial coverage inside a small region even when \(|B|\) is large. A flat initial patch at nonconstant phase can be used as well. Suppose it lies in a hyperplane of unit normal \(e\), and the observed currents satisfy \(J\cdot e>0\) along the segments, including the starts. Distinct trajectories then have distinct swept points on a physical determination because their \(e\)-coordinate strictly increases and each can cross the starting plane only once during these segments. Use \((J\cdot e)\,dS\) as the initial flux in the local and total volume tests. If all their observed phases belong to one fixed semicircle, its opposite sign costs the additional \(v_k\) in the total bound.

A single tracked center trajectory \(x(s)\), \(0\le s\le T\), with certified local derivative bounds can supply the entire estimate. Suppose the branch is available on the moving balls \(B_r(x(s))\), consistently along the center curve, with \(\|DJ\|\le L\), \(J\cdot e\ge j>0\), and all phases in one semicircle. For every point of the initial flat disk of radius \(\delta<r e^{-LT}\) centered at \(x(0)\) in \(e^\perp+x(0)\), Grönwall's inequality keeps its trajectory at distance at most \(\delta e^{Ls}<r\) from the center at time \(s\). Each starts with normal flux density at least \(j\). Letting \(\delta\) increase to its endpoint gives the necessary finite-segment bound
\[
 |B|\ \ge\ v_k+Tj\,\omega_{n-1}r^{n-1}e^{-(n-1)LT}.
\]
Here \(\omega_{n-1}\) is the volume of the unit ball in \(\mathbb R^{n-1}\). This form requires the stated bounds in neighborhoods of the curve. The center values alone provide no specified initial flux.

The swept set \(W\) of the observed half-turn segments and the opposite sign domain are both disjoint from the physical material. Suppose other tests of the same measured column give \(\int_{D\cap B}f\,dx=t\) for an integrable vector of test functions \(f\) and each eligible solid \(D\). Then for **any** real vector \(\lambda\),
\[
 |B|\ \ge\ |W|+v_k+\lambda\cdot t
                  -\int_{B\setminus W}(\lambda\cdot f-1)_+\,dx .
\]
Indeed the last two terms bound \(|D\cap B|\) from below by integrating \(\lambda\cdot f-1\) on the material and using \(D\cap W=\varnothing\). Thus one continued flow tube and one set of material-flux moments can jointly reject a candidate. [Material moments from the same incident field](flux-of-a-continued-wave-forces-material.md)

To apply this to the unrestricted list, any candidate with a bounded chamber can be reached from infinity through its connected exterior. A path to a bounded chamber can be perturbed inside the exterior to cross a regular common zero hypersurface from the unbounded chamber into a bounded one. The common zero set is real analytic along this compact path, its strata of codimension at least two can be avoided, and transverse crossings are isolated and finite. In the adjacent nonzero germ \(J\) is nonzero on a dense open set. Any tested transverse patch there can be used in (2), provided it is reached from the crossing by a nonvanishing path. If each possible first crossing is excluded in this way, every candidate has zero bounded chambers and the list is a singleton. Establishing that the crossings are exhausted and verifying the flight estimates are hypotheses on the measured data. [Chamber adjacency and first crossings](one-chamber-nested-reduction.md)

## Conservation and global return

The two quadratures of \(U\) solve the same real Helmholtz equation, giving \(\operatorname{div}J=0\). They are independent on every open subregion by continuation to the traveling incident field at infinity. In particular \(J\) is a nonzero analytic vector field, and \(\{J=0\}\) has volume zero. Its flow is smooth and preserves volume wherever it exists within \(C\).

The flow exists for all positive and negative times at almost every point even if the gradient of the field is unbounded near a physical wall. For \(\epsilon>0\) choose a smooth function \(\eta_\epsilon(\rho)\) which vanishes below \(\epsilon\), is one above \(2\epsilon\), and has derivative bounded by \(2/\epsilon\). It has compact support in \(C\) because \(\rho\) tends continuously to zero at the frontier. Since \(|J|\le\rho|\nabla U|\),
\[
 \int_C|J\cdot\nabla\eta_\epsilon|\,dx
 \le 4\int_{0<\rho<2\epsilon}|\nabla U|^2\,dx\longrightarrow0 .
\]
A forward trajectory escaping before time \(T\) leaves every compact subset on its maximal time interval. If it started where \(\rho>2\epsilon\), the integral of the absolute derivative of the cutoff along the trajectory is therefore at least one. Integrate over those starting points up to their escape time. Volume preservation on the domain of the flow surviving each time bounds their volume by \(T\int_C|J\cdot\nabla\eta_\epsilon|\). Let \(\epsilon\) decrease to zero and then take all integer \(T\). The reverse flow gives the same result. On the resulting invariant set of full measure the time-one map is an invertible measure-preserving map of a finite-volume space.

Almost every point returns arbitrarily near itself under unbounded positive and negative integer times. Indeed, inside any element of a countable topological base the subset whose forward orbit never returns has pairwise disjoint forward iterates of equal volume, hence zero volume. Points with a last return lie in a countable union of inverse iterates of that null set. Apply the same argument backward. At a recurrent point with \(J\ne0\) the phase advances at rate \(|J|^2/\rho^2>0\). Returns to a sufficiently small neighborhood give disjoint time intervals of a common positive length on which this rate is bounded below. Thus the lifted phase tends to \(+\infty\) forward and to \(-\infty\) backward. Every such orbit stays off the stationary points by local uniqueness for the ODE.

The exceptional set for global existence and unbounded phase in both directions is invariant. In a local flow box about any regular point of any fixed \(S_\alpha\), its volume zero forces its intersection with that section to have flux zero. This yields the assertion for each fixed phase, including phases which elsewhere have stationary points. The section and the stationary set have zero ambient volume. Every remaining point of the phase sector in (1) has a unique most recent crossing of \(S_\alpha\). The coordinates consisting of that crossing \(y\) and the elapsed time \(s\), \(0<s<\tau_\gamma(y)\), have volume element \(d\Phi_\alpha(y)\,ds\). It follows from the ordinary local flow-box determinant at the section and volume preservation thereafter. Change of variables over a countable atlas gives (1) and (2).

The completeness proof also works for the variational solids of Section 5 of the manuscript. On a bounded native chamber, Dirichlet heat semigroup domination gives \(U\in L^\infty(C)\), hence \(J\in L^2(C)\). The amplitude cutoff \(\eta_\epsilon(|U|)\) belongs to \(H^1_0(C)\) by Lipschitz composition and still obeys the preceding energy estimate. Choose smooth compactly supported approximants \(\phi_j\) to \(\eta_{1/j}(|U|)\) with \(H^1\) error at most \(2^{-j}\). Then \(\phi_j\to1\) almost everywhere, and \(\int_C|J\cdot\nabla\phi_j|\to0\) by Cauchy–Schwarz. For the set \(S\) of trajectories escaping before time \(T\), compact support and volume preservation before escape give \(\int_S|\phi_j|\le T\int_C|J\cdot\nabla\phi_j|\). Fatou's lemma yields \(|S|=0\). This replaces the use of pointwise wall continuity.

The same change of variables integrates the phase speed over a full turn, yielding for **every** \(\alpha\)
\[
       2\pi\,\Phi_\alpha(S_\alpha)
           =\int_C |J|^2/\rho^2\,dx \le \int_C|\nabla U|^2\,dx .
\]
Finite return times and the volume bounds are necessary data tests. The argument gives no contradiction for a chamber whose measured current returns within the allowed volume.
