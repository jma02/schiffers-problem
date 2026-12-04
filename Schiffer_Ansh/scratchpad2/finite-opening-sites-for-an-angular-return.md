# Only finitely many opening sites can approach a single-wave return to a fixed truth

Fix \(k>0\), a smooth planar sound-soft truth \(D\) with connected exterior, and a distinct analytic Jordan reference solid \(A\). They may intersect, be nested, or be disjoint. For each mark \(p\in\partial A\), take the strictly buried analytic Jordan solids \(K_{p,h}\) of the [hidden-pocket construction](open-arcs-and-hidden-pocket-sensitivity.md) applied to \(A\), including its \(o(h^2)\) analytic regularization. Their filled-Hausdorff distances from \(A\) have a positive lower bound. Fix a nonempty receiver arc and its \(L^2\) norm.

**Theorem.** Except for a finite set of marks \(p\) on the reference wall, there are \(c_p,h_p>0\) such that every \(0<h<h_p\) satisfies
\[
   \min_{d\in S^1}\|F_{K_{p,h}}(\cdot,d;k)-F_D(\cdot,d;k)\|
          \ \ge\ c_p h^2 .
\]
If \(A,D\) coincide in far field at some incidence, the minimum also has an \(O(h^2)\) upper bound. If they never coincide it is bounded below by a positive constant for all small \(h\). Each comparison uses a single incident traveling plane, and the lower bound holds at every incidence. The shape subjected to pocket formation is the reference \(A\). The truth \(D\) stays fixed.

Write \(\Phi(d)=F_A(\cdot,d)-F_D(\cdot,d)\). The angles \(d_j\) at which \(\Phi=0\) are finite by the [fixed-pair incidence theorem](../scratchpad/soft-incidence-jet-separation.md). In a real angular coordinate \(t\) centered on \(d_j\), analyticity gives
\[
                \Phi(t)=t^{r_j}G_j+O(|t|^{r_j+1}),\qquad G_j\ne0 .
\]
Thus \(\|\Phi(t)\|\ge c_j |t|^{r_j}\) locally. At each \(d_j\), exclude all zeros \(p\) of the complex pressure \(q^A_{d_j}(p;k)\). This is a finite set because the pressure is real analytic along the connected compact wall and cannot vanish identically by boundary Cauchy uniqueness and the plane asymptotic. Also exclude any \(p\) such that
\[
                     [P^A_k(p)]=[G_j],\qquad
           P^A_k(p)(\omega)=q^A_{-\omega}(p;k).
\]
The brackets indicate lines in complex aperture \(L^2\). Projective injectivity in the linked construction gives at most one additional point per \(d_j\).

Suppose the lower bound fails at a remaining mark. Choose \(h\downarrow0\), \(d_h\) with error \(o(h^2)\). The uniform \(O(h^2)\) difference from \(A\) forces every limiting angle to be among the \(d_j\). Near a subsequential limit \(d_j\), the Taylor lower bound gives \(|t_h|^{r_j}=O(h^2)\). The expansion of the actual difference is
\[
 t_h^{r_j}G_j+c_k b_h q^A_{d_j}(p;k)P^A_k(p)+o(h^2).
\]
After division by \(h^2\) and subsequence extraction, \(b_h/h^2\) has a strictly positive finite limit and \(t_h^{r_j}/h^2\) a finite real limit. The latter cannot vanish because the mouth term is nonzero. The resulting equality forces the two projective lines to agree, contrary to the choice of \(p\). Evaluating at any \(d_j\) gives the asserted upper bound. If there are no \(d_j\), apply compactness directly.

If \(D\Subset A^\circ\), none of the projective exclusions is necessary. Every \(G_j\) is the far field of an outgoing wave with a smooth trace on \(\partial A\). Indeed the two differentiated total fields have canceling incoming parts, \(U_A\) has zero boundary data for all angles, and \(U_D\) is smooth on a neighborhood of \(\partial A\). By contrast, \(P^A_k(p)\) is, up to the fixed nonzero constant, the far field of Dirichlet data \(\delta_p\). Equality of the two far fields up to a nonzero factor would force equality of these traces by Rellich, impossible for a smooth function and a point mass.

**What worked.** The first nonzero angular derivative of a fixed-pair collision determines at most one visible mouth point that could cancel it. A finite union over collisions gives one uniform-in-incidence signal bound for all other marks, also for a finite advance library of distinct comparison truths after taking the union of their excluded sites.

**Where it stops.** The exceptional marks are necessary conditions for vanishing of the leading separation estimate; no collision is asserted there. A countable library permits one mark outside the countable union, with thresholds and constants depending on each comparison. The theorem treats this concrete degenerating class of rivals to a fixed truth. It does not control every possible degeneration of arbitrary buried rivals or settle an arbitrary prescribed incidence.
