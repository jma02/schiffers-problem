# A single-room exterior Dirichlet test and an intrinsic inner support bound

Fix one exact soft far-field column for a traveling plane wave \(I\) and frequency \(k>0\), in any dimension \(n\ge2\). Let \(R=\operatorname{int}\overline A\) be the regularized accessible exterior, \(G_j\) the bounded open components of its hidden complement, and \(J\) the set where closures of distinct rooms meet. Its \(H^1\) capacity is zero. The full fiber is the product of the realized fillings of the rooms. All generators here have compact \(C^2\) wall and connected exterior. [Room factorization](divisor-boundary-parity.md)

Write \(u_R^0\) for the measured total on \(R\), extended by zero elsewhere. Define
\[
 S=(\Delta+k^2)u_R^0,\qquad S_j={\bf1}_{\partial G_j\setminus J}S,\qquad
 W_j=\mathcal G_k*S_j,\qquad (\Delta+k^2)\mathcal G_k=-\delta_0 .
\]
The compact distributions \(S_j\) are \(H^{-1}\) measures, the \(W_j\) are outgoing \(H^1_{\rm loc}\) fields, and \(\sum S_j=S\). Indeed each real phase splits into positive and negative parts. The Helmholtz operator applied to such a positive-part zero extension is a positive \(H^{-1}_{\rm loc}\) measure, by testing the equation against a truncated positive-part multiplier. A Borel restriction of a positive \(H^{-1}\) measure remains \(H^{-1}\), by bounding an absolute test pairing by the full positive measure on \(|\psi|\). These measures have no mass on \(J\). Entire outgoing uniqueness now gives
\[
             u_R^0=I-\sum_i W_i \quad\hbox{on }\mathbb R^n .
\]
In particular \(I_j=I-\sum_{i\ne j}W_i\) agrees with \(W_j\) throughout \(G_j\). This known illumination solves Helmholtz across the open room; traces below remain meaningful even at its junctions. [Partial source and far-field construction](recovered-room-product-audit.md)

## 1. Test any proposed filling of a compulsory room

For a fixed room \(G=G_j\), let \(L\) be any bounded open solid with compact \(C^2\) wall, connected exterior, and \(L\subset G\), allowing several disjoint components. Allow \(\varnothing\) separately. Let \(V_L\) be the unique outgoing homogeneous Helmholtz solution in \(E_L=\mathbb R^n\setminus\overline L\) with boundary trace \(\gamma W_j\) on \(\partial L\); set \(V_\varnothing=0\). Then the exact condition is
\[
                 L\text{ is a realized room filling}
                \quad\Longleftrightarrow\quad V_L^\infty=W_j^\infty .
\]
The left side means there is a physical global obstacle whose intersection with \(G\) is exactly \(L\). The forward problem on the right has real frequency \(k\) and the usual exterior outgoing Dirichlet condition, including when \(k^2\) is an interior Dirichlet eigenvalue of \(L\).

For necessity take the actual total field of a generator realizing \(L\), restrict its zero-filled value to \(G\), and extend by zero to all space. Call the resulting field \(v_j^0\). It is in \(H^1\) since the continuous total vanishes on \(\partial G\); signed truncations on the room and its kept solid justify the zero extension. It is zero in \(L\). The function \(W_j-v_j^0\) has trace \(\gamma W_j\) on \(\partial L\), agrees with \(W_j\) outside \(\overline G\), and is homogeneous in \(E_L\). To check the equation away from \(J\), use the original physical field locally on the free part of \(G\) and \(u_R^0+v_j^0\) at its free frontier. Near such a frontier point only this room and \(R\) occur, so the latter is exactly the original physical field. The remaining term \(W_j+u_R^0=I_j\) is homogeneous there, since there are no other room sources locally. At points not in \(\overline G\) the original expression equals \(W_j\), locally homogeneous. The zero-capacity cutoffs for \(J\) extend the equation throughout \(E_L\). Thus \(W_j-v_j^0=V_L\), proving the far-field equality.

Conversely extend \(V_L\) inside \(L\) by \(W_j\); equal traces give an \(H^1_{\rm loc}\) function \(\widetilde V_L\). If the far fields agree, \(\psi=W_j-\widetilde V_L\) vanishes in \(\mathbb R^n\setminus\overline G\). In fact this open set is connected: every other room joins the common \(R\) in a free graph ball at a boundary point outside \(J\), which exists since a bounded open room's boundary has positive \((n-1)\)-measure; points of the complement outside all open rooms lie adjacent to \(R\). Rellich and continuation apply there since \(L\subset G\). The function \(\psi\) is zero inside \(L\), supported in \(\overline G\), and satisfies \((\Delta+k^2)\psi=-S_j\) on \(E_L\).

Now extend the global common field by adding \(\psi\) in place of the previous room contribution, keeping the original zero-filled fields in all other rooms. The sum of these \(H^1_{\rm loc}\) terms with \(u_R^0\) solves the physical equation off the retained solids and \(L\), first away from \(J\) by the preceding distributional identity and then across \(J\) by capacity. The resulting field vanishes inside every retained component and \(L\), giving the homogeneous wall traces. The new smooth solid is a disjoint union: if a selected smooth component in another room touched \(\overline L\), their opposite tangent halfspaces would leave the measured \(R\) no exterior ball of radius comparable to scale there, contradicting the room corkscrew estimate. A finite disjoint union of filled compact smooth solid components has connected exterior, by detours along their disjoint connected exterior collars. The field has the original incident and outgoing behavior since \(\psi\) is supported in \(\overline G\). An entirely empty configuration would have vanishing far field and is excluded by the original nonempty zero wall. This proves sufficiency without any unknown geometry from another room entering the exterior Dirichlet calculation.

**What worked.** Each trial filling has its own one-body exterior Dirichlet problem driven by the known trace \(\gamma W_j\). The only matching test left for that trial is the partial measured far field. **Limit.** A nonzero partial far field may match more than one smooth local trial.

## 2. A separate convex carrier for every compulsory location

Let \(C_j\) be the intersection of all compact convex sets outside which the outgoing far-field germ with amplitude \(W_j^\infty\) has a single-valued Helmholtz continuation. This intersection is itself a convex carrier. The continuations for two such convex carriers agree on the exterior of their union, which is connected: for intersecting carriers their union is star-shaped about a common point, and for disjoint compact convex carriers exterior paths detour around separate convex neighborhoods. The continuations therefore glue on the union of their exterior domains, which is the complement of the intersection. A bounding initial carrier is \(\operatorname{conv}\overline G_j\). If the intersection were empty, the continuation would be entire and outgoing, hence zero.

Consequently, in each compulsory room
\[
                  \varnothing\ne C_j\subset\operatorname{conv}\overline L
                  \qquad\text{for every realized filling }L .
\]
Indeed a realized filling's outgoing \(V_L\) provides a continuation outside \(\operatorname{conv}\overline L\), and the nonzero part \(W_j^\infty\) characterizes compulsory occupation. This is a bound from the isolated room field, unaffected by far-away solids. It bounds every local support function below by \(h_{C_j}\) and gives \(\operatorname{diam}L\ge\operatorname{diam}C_j\). All convex local fillings contain the computed \(C_j\). In particular a proposed location in a halfspace missing \(C_j\) is excluded with arbitrary other obstacles present. The spherical-harmonic convergence-radius characterization of a carrier gives a data-only way to reconstruct \(C_j\) from this partial far field. [Carrier tests](complex-support.md)

On a proposed smooth \(L\), a scalar necessary equality sometimes suffices for exclusion. Write \(\Lambda_L^+\) for the exterior outgoing Dirichlet-to-Neumann map, using normal pointing out of \(L\), and normalize amplitudes by \(V(r\theta)\sim e^{ikr}r^{-(n-1)/2}V^\infty(\theta)\). Green's identity on the exterior between the wall and a large sphere gives the necessary relation
\[
       \operatorname{Im}\int_{\partial L}
          \overline{\gamma W_j}\,\Lambda_L^+(\gamma W_j)
                 = k\int_{\mathbb S^{n-1}} |W_j^\infty|^2 .
\]
Use the Sobolev trace duality for a general \(H^{1/2}\) datum. This scalar equality is weaker than full far-field matching.

The exact matching condition can also be expressed as one nonnegative boundary computation. Set \(q=W_j^\infty\), \(g=\gamma W_j\), and
\[
 H_q(y)=\int_{\mathbb S^{n-1}} e^{ik\theta\cdot y}q(\theta)\,d\theta .
\]
Let \(c_{n,k}\ne0\) be the far-field coefficient of the outgoing fundamental solution at the origin in the preceding convention. Green's representation and the flux equality for the actual trial's \(V_L\) give
\[
 \begin{aligned}
 \|V_L^\infty-q\|_2^2
 &= k^{-1}\operatorname{Im}\int_{\partial L}\bar g\,\Lambda_L^+g
    +\|q\|_2^2\\
 &\hspace{3mm}-2\operatorname{Re}\left[
 c_{n,k}\int_{\partial L}
       \left(g\,\partial_\nu\overline{H_q}-(\Lambda_L^+g)\overline{H_q}\right)
                              \right] .
 \end{aligned}
\]
Indeed the far field of the exterior double minus single layer is \(c_{n,k}\) times the integral of \(g\,\partial_\nu e^{-ik\theta\cdot y}-(\Lambda_L^+g)e^{-ik\theta\cdot y}\). Testing against \(\bar q\) gives the displayed cross term. Thus the trial needs just one outgoing Neumann trace for a known Dirichlet input. The right side vanishes exactly for realized local fillings; it needs no additional measured illumination.

For an optional room \(W_j^\infty=0\). The trial test reduces to the exact wall condition \(\gamma W_j=0\) on \(\partial L\), since a homogeneous outgoing exterior solution with zero far field vanishes in its connected exterior. Thus *all* fillings of an optional room are given by smooth solids inscribed in its known interior zero set in the sense of this trace condition. The low-index classification makes this just empty or full when at most three Dirichlet eigenvalues of \(G_j\) lie below \(k^2\). [Optional-room classification](divisor-boundary-parity.md)

**What worked.** The least convex carrier and the flux test apply to each compulsory room separately, and the optional-room criterion uses only the nodal wall trace. **Limit.** The support test constrains a nonconvex filling through its convex hull; it does not imply the carrier is in the actual solid.

## 3. All fillings of a compulsory room meet pairwise in their interiors

Suppose two realized nonempty fillings \(L_1,L_2\) have disjoint interiors. Use the product to keep exactly the same closed solid \(P\) in all other rooms. The shared components of \(P\) are smooth, disjoint from both fillings and separated from them. For the two global candidates, let \(O\) be their unbounded joint exterior. No common contact between \(\partial L_1\) and \(\partial L_2\) can belong to \(\partial O\). Indeed disjoint smooth interiors give opposite normals at such a contact. Approaching through \(O\), a shrinking fluid gap would yield a nonzero harmonic blowup at translating centers on the first smooth wall vanishing on two parallel planes, which is impossible by reflection and polynomial growth. [Opposite-normal tangency proof](fiber-extrema.md)

Every point of \(\partial O\) therefore lies on a single smooth local wall, with \(P\) counted once. In that local graph the connected outer side belongs to \(O\). On each entire connected wall component its exposed set is consequently open and closed; the frontier consists of whole disjoint walls. Their bounded solid sides comprise a disjoint union of selected components, whose connected exterior is \(O\) by ordinary collar detours and separation. It contains the union of the remaining solids on its hidden side: every original component is one of the selected ones, since otherwise its interior would lie inside a different selected component, contrary to the assumed disjoint interiors and separation from \(P\). In particular \(L_1,L_2\) have disjoint closures and the full common exterior is \(O\).

The two physical fields now agree on their entire overlap and glue on \(\mathbb R^n\setminus P\). They give an empty choice in the current room. Consequently in each compulsory room any two fillings have an open ball in common, even when the original global candidates already shared many other solids. There is no quantitative radius bound in this proof.

**What worked.** Localizing the disjoint-interior argument subtracts all the common exterior-room solids and reaches the actual obstruction to emptiness in the chosen room. **Limit.** Pairwise intersection of general open solids does not give a common point for three alternatives.
