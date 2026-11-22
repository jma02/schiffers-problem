# Continuation mismatch, equal quadratures and the cost of a polar core

Fix one prescribed traveling plane wave and an exact sound-soft far field. Let \(G\) be a compulsory open room of the [physical fiber decomposition](divisor-boundary-parity.md). All dimensions \(n\ge2\) are allowed. Freeze realized choices in the other rooms. A local filling here is open, its compact solid closure is denoted by \(K_i\), and \(U_i\) denotes the corresponding physical total. Every two local fillings have intersecting interiors. Two configurations are called compatible on their overlap in this note if their fields agree on *every* connected component of their joint exterior. Equality on the unbounded component always holds. [Local overlap theorem](room-dirichlet-to-far.md)

## 1. Which pockets can supply Dirichlet modes?

Let \(O\) be the unbounded joint exterior of two configurations. Any bounded joint-fluid component \(P\) is contained in \(G\): other rooms' frozen free regions reach \(O\) by first exiting their room away from its polar junctions, and are the same for both configurations. In particular \(\partial P\) is covered by the two walls. There may be fixed walls in other rooms at junction points. Both fields vanish there whenever they are defined by a boundary limit.

Write \(X_i(P)=\operatorname{span}_{\mathbb R}\{\Re U_i,\Im U_i\}|_P\), each of dimension two. Then
\[
 \dim\ker(-\Delta_P^D-k^2)\ \ge\ t(P):=\dim(X_1(P)\cap X_2(P)).
\]
Indeed any common real function \(v\) has two physical expressions. At each point of \(\partial P\), use the expression belonging to a wall there; the boundary value is zero by physical continuity. The field is \(H^1\) on \(P\) with bounded gradient, and signed truncation at positive levels gives \(H_0^1(P)\). Thus it is a real Dirichlet eigenfunction. In particular a mismatch \(U_1\ne U_2\) can still furnish two real modes when the restrictions differ by a nonidentity real change of basis. The difference \(U_1-U_2\) by itself generally lacks zero trace.

If \(t(P)=2\), both entire fields vanish on \(\partial P\). A connected nonzero component of \(U_1\) in \(P\) is a full bounded physical chamber. When \(P\) exists, neither filling contains the other: nested obstacles have connected joint exterior. Thus a point of the open protrusion \(\operatorname{int}K_2\setminus K_1\) where \(U_1\ne0\) gives a second full chamber, since its field vanishes on the relative frontiers of both \(P\) and \(O\). Each chamber has \(\lambda_3^D\le k^2\), using its two independent phase eigenfunctions and a lower ground state. If every bounded joint pocket has \(t(P)=2\), all their boundaries separate the physical nonzero chambers. One can count one full chamber per pocket and two more in the opposite protrusions. In particular one such pocket alone costs three chambers if it is the only bounded pocket.

More generally \(r\) is the number of bounded components of the joint exterior of \(K_1,K_2\). The other fixed compact components are a positive distance from these two for each fixed pair and themselves have connected complementary exterior; they introduce no additional pocket. Alexander duality and Mayer–Vietoris give the topological count over \(\mathbb F_2\):
\[
 r=\dim\operatorname{coker}\left[
 \widetilde{\check H}^{\,n-2}(K_1)\oplus\widetilde{\check H}^{\,n-2}(K_2)
       \longrightarrow\widetilde{\check H}^{\,n-2}(K_1\cap K_2)\right].
\]
Indeed the cokernel is \(\widetilde{\check H}^{\,n-1}(K_1\cup K_2)\) because each separate complementary exterior is connected, and this is reduced zeroth homology of the union's complement in \(S^n\). Čech cohomology handles nontransverse or irregular intersections. For two connected planar fillings with finitely many intersection components this is one less than the number of their intersection components. Topology counts pockets where disagreement is possible. It does not assert disagreement on any particular such pocket.

**What worked.** Comparing spaces of real phases retains exact spectral information even if two physical continuations disagree. **Limit.** A pocket where the phase spaces have zero intersection need not spend a single Dirichlet mode on its own.

## 2. A strict lower-eigenvalue bound including the overlap spectrum

Let \(N_\Omega^{<}\) and \(N_\Omega^{\le}\) count Dirichlet eigenvalues below and at most \(k^2\). Suppose the pair has nonnested fillings. In the hidden set behind \(O\) the discrepancy side of each configuration has two real phase functions \(x_i,y_i\), zero-extended into \(H_0^1(G)\). Concretely take \(C_i=E_i\setminus\overline O\) and restrict to the active room. The relative frontiers in \(E_i\) have zero physical trace. Frozen rooms contribute no discrepancy; any contact of their closures belongs to the removable set of room junctions. The same truncation argument as for a bounded nonzero chamber gives the zero-extended functions. They are independent on the open protrusion of the other filling. Write \(B_k(v,w)=\int_G(\nabla v\cdot\nabla w-k^2vw)\).

Both functions for one side have zero \(B_k\) pairing with one another and with every test in \(H^1_0(C_i)\). In particular they are form-orthogonal to every \(H_0^1(P)\) test in every bounded common pocket. Adjoin to the first side's two phases all low Dirichlet eigenspaces of all pockets, zero-extended into \(G\). For any finite such selection the resulting trial subspace has \(B_k\le0\). It is a direct sum by restriction to the protrusion; a combination of the first two phases zero on an open set is trivial by physical continuation. All trial functions vanish on an open subset of \(\operatorname{int}K_1\cap\operatorname{int}K_2\), which exists in a compulsory room. A nonzero trial orthogonal to all strictly lower global modes would therefore be a global \(k^2\) eigenfunction vanishing on an open set, impossible in the connected room. Thus
\[
        N_G^<\ \ge\ 2+\sum_P N_P^\le .
\]
The sum version follows by considering every finite subset. In particular there are only finitely many pockets with any eigenvalue \(\le k^2\).

An additional term is available. Let \(\delta_i\) be the dimension of the real quadratures of side \(i\) with zero trace on the entire boundary of every bounded common pocket. When this number is positive and there are any pockets, each of those pockets supports a nonzero real Dirichlet mode, hence they are finite in number by the preceding bound. In each such quadrature remove its restrictions to all pockets by zero extension. The remaining vector is supported in its own side's exclusive protrusion, and is a nonzero Dirichlet \(k^2\)-eigenfunction on that open protrusion: its newly cut boundaries have zero values. Weak formulations or signed truncation handle multiple components. To justify the zero trace on all protrusion boundaries, each is either a true wall, a joint-exterior frontier (there the two traces agree and vanish), or a pocket frontier; at a wall point approached by common fluid, finiteness permits choosing one such component along a subsequence. Linear independence of these vectors follows on any open subset of the protrusion by continuation of the original real quadratures. The cut functions of the second side have disjoint open support from the first side and all pocket eigenspaces. Including them and interchanging the sides gives
\[
       N_G^<\ \ge\ 2+\sum_P N_P^\le+\max(\delta_1,\delta_2).
\]
For a single pocket with \(t(P)=1\), this is at least four, and at least five when its ground eigenvalue is strictly below \(k^2\). A sole rank-one mismatch therefore cannot occur if the room has just three strictly lower eigenvalues. In a room at that index, a lone mandatory mismatch must have four independent real analytic phase restrictions.

A related readily computable rank test uses only the two phase spaces. In the ordered four-phase basis the form \(B_k\) has block matrix
\[
                 \begin{pmatrix}0&M\\M^T&0\end{pmatrix},
           \qquad M_{ab}=B_k(u_{1,a},u_{2,b}).
\]
The phases from separate sides are independent by restriction to each exclusive protrusion. Thus its nonpositive dimension is \(4-\operatorname{rank}M\), by singular-value decomposition. Every pocket's Dirichlet tests are orthogonal to this whole four-dimensional span, and their supported sums meet it trivially by the same two protrusion restrictions. Strict comparison gives the independent estimate
\[
                  N_G^<\ge4-\operatorname{rank}M+\sum_P N_P^\le .
\]
An equivalent formula for \(M\) integrates the crossed energies over the common pockets; the zero gradients on the other side's occupied interior contribute nothing, and the comparison fields vanish off the hidden set. This matrix may be nonzero even when each phase pair separately has zero energy at the tested frequency.

**What worked.** Orthogonality to pocket-supported tests holds for the full physical modes regardless of boundary disagreement. The common open solid overlap yields a strictly lower global eigenvalue count. **Limit.** A full-rank crossed form and a pocket below its first eigenfrequency defeat any attempt to infer four strictly lower levels from this calculation alone.

## 3. A triple with only one incompatible pair costs three complete chambers

Let \(K_1,K_2,K_3\) be three different fillings of a compulsory room with common intersection of zero \(H^1\) capacity. Suppose the third field is compatible on its entire overlap with each of the other two. Then there are at least **three disjoint connected open subsets of \(G\) with \(\lambda_3^D\le k^2\)**. No bound on the numbers of smooth components of the fillings is required. Thus a polar-core triple in a room with packing number two must have at least two incompatible pairs.

Compatibility implies \(U_3=0\) on each \(\partial K_i\cap E_3\) for \(i=1,2\), by taking the physical trace from their common exterior in that neighborhood. The same applies with the roles reversed. An open point of \(\operatorname{int}K_1\cap\operatorname{int}K_2\) outside \(K_3\) exists by pairwise interior overlap and polarity of the triple core. Its \(U_3\)-nonzero chamber, choosing such a point off the zero set, is trapped in both solids, since neither wall can be crossed. Any nonempty open exclusive cell \(\operatorname{int}K_1\setminus(K_2\cup K_3)\) or \(\operatorname{int}K_2\setminus(K_1\cup K_3)\) likewise supplies a different bounded \(U_3\) chamber, this time contained in only one of those solids. Finally an open point of \(\operatorname{int}K_3\setminus K_1\) yields a bounded \(U_1\) chamber trapped inside \(K_3\), disjoint from the other two. This last open set exists since \(K_2,K_3\) meet in their interiors but their common part with \(K_1\) is polar. All three are in \(G\) by containment in the corresponding open solid interiors.

It remains to show at least one of those exclusive cells exists. If both are empty, the closure of each connected component of \(\operatorname{int}K_1\) lies in \(K_2\) or in \(K_3\). Indeed its open interior is covered by these two relatively closed sets, whose intersection there is polar. Deleting this intersection preserves path connectivity of the open component (a closed polar set has zero \(\mathcal H^{n-1}\) measure, so use the radial path detours in the room product). The disjoint closed covering after deletion must be constant, and density gives the assertion for the closure. The same holds with \(1,2\) interchanged.

Each component of \(K_1\) not contained in \(K_3\) is now contained in \(K_2\), and its intersection with \(K_3\) is polar. It can be removed while retaining the rest of the first configuration. In its open interior use \(U_3\) (a zero-capacity intrusion of the smooth \(K_3\) there would require a genuine solid-side open piece, so there is none). Its whole boundary has zero trace for this field: off \(K_3\) by compatibility with configuration 1, and at \(K_3\) by its own boundary values. The zero extension of this filling field belongs to \(H^1_{\rm loc}\). Add it to the previously zero-filled physical total of configuration 1. It solves the equation across the removed wall away from \(K_3\) by agreement of the two physical continuations. The remaining subset of that wall is in the polar triple core and is removable by energy cutoffs. Removing these separated complete solid components preserves smoothness and exterior connectedness. The same argument removes every component of \(K_2\) not contained in \(K_3\), producing two realized choices contained in \(K_3\). They cannot be empty by compulsory occupation. Nor do they have intersecting interiors, because their intersection is now in the original polar triple core. This contradicts pairwise interior overlap for compulsory fillings. It proves the missing exclusive cell and the theorem.

Any mismatching common pocket of configurations 1,2 in this situation is wholly contained in \(K_3\). Otherwise an open point in \(E_3\) gives a neighborhood where both determinations equal \(U_3\), hence agreement throughout that pocket. If all three pairs were compatible, all fields would glue outside the common intersection and extend across this polar set, allowing the compulsory room to be emptied. The case in the theorem is therefore exactly the single incompatible-pair case under its hypotheses.

**What worked.** A third compatible determination contributes entire disjoint chambers inside different Boolean cells of the first two solids, even when their mismatching pocket itself carries no Dirichlet mode. **Limit.** When two or three edges of the triple have incompatible determinations, no member need vanish on both other walls. This three-room proof then does not apply.

## 4. An explicit small-pocket test

For any fixed \(k>0\), take a rectangle \(P=(0,a)\times(0,b)\) with \(ka,kb<\pi\). Write \(s_m=((m\pi/a)^2-k^2)^{1/2}\) and \(t=((\pi/b)^2-k^2)^{1/2}\). Use the real phases
\[
 u_{1,m}=\sin(m\pi x/a)\cosh(s_m(y-b/2)),\quad m=1,2,
\]
\[
 u_{2,1}=\cosh(t(x-a/2))\sin(\pi y/b),\qquad
 u_{2,2}=\sinh(t(x-a/2))\sin(\pi y/b).
\]
They solve the same Helmholtz equation. Side 1 has homogeneous trace on both vertical walls, side 2 on both horizontal walls. The pocket has \(\lambda_1=\pi^2/a^2+\pi^2/b^2>k^2\), so the two real phase spaces are disjoint. Their crossed energy matrix is diagonal with two nonzero entries: integrate \(\partial_\nu u_{1,m}\,u_{2,j}\) on the vertical sides. The two normal derivatives have equal signs for \(m=1\), opposite for \(m=2\), whereas the \(\cosh\) traces are equal on the two sides and the \(\sinh\) traces are opposite. Every nonzero resulting integral has strict sign since \(\sin(\pi y/b)>0\) in the interval.

As a numerical check at \(k=a=1,\ b=1.25\), summing the two vertical boundary integrals on 100,000 equal midpoint cells gave \(\lambda_1=16.1861512\) and diagonal entries \(-11.9303285,\ 48.5505979\), with both crossed entries zero. The strict signs above give the exact certificate.

**What worked.** The example realizes the rank-four phase span, a full crossed matrix, and zero pocket spectral budget at any scale. **Limit.** These are exact local solutions with the opposing boundary colors of a pocket. They do not form an equal-far-field pair of physical single-incident obstacles.
