# Every real phase changes sign in the mismatched fluid at residual count three

Fix one prescribed traveling plane wave at \(k>0\) in dimension \(n\ge2\), write \(t=k^2\), and suppose two incomparable smooth sound-soft solids give the same complete complex far field. Use the smooth nonresonant enclosure and the residual count
\[
 R=N_\Omega^<(t)-a-n_{\le0}(M)-N_{J}^<(t),\qquad J=\operatorname{int}(D_1\cap D_2),
\]
from the [two-sided spectral budget](finite-list-spectral-budget-review.md). The term for common material may instead count a certified open subset. Let \(L\) be the union of the joint-fluid components on which the totals agree, and \(P\) the union of the other joint-fluid components. At \(R=3\) there is exactly one component \(C_i\) of \(E_i\setminus\overline L\) on each side. Both have \(\lambda_1<t=\lambda_2=\lambda_3<\lambda_4\). Put \(A_i=C_i\cap D_{3-i}^{\circ}\). Then \(P=C_1\cap C_2=C_i\cap E_{3-i}\), and along \(C_i\) the interface between \(P\) and \(A_i\) is the smooth wall of the opposite solid.

**Joint sign restriction.** Write \(z(x)=(\Re U_1,\Im U_1,\Re U_2,\Im U_2)(x)\). Every nonzero real linear combination of these four functions takes both strict signs on \(P\). Equivalently,
\[
                          0\in\operatorname{int}_{\mathbb R^4}
                                      \operatorname{conv}z(P).
\]
In particular the four phase functions are linearly independent on the union of the mismatched pockets. For a single pocket, every open ball in that pocket already has four linearly independent germ restrictions, by analyticity. A half-space containing all the joint values on \(P\) eliminates the pair, regardless of its crossed energy rank. Five pocket points suffice to witness the joint convex hull condition even when \(P\) is disconnected.

To prove this, the full Dirichlet ground eigenvalue of the exclusive part satisfies
\[
                         \mu_i=\lambda_1(A_i)>t.                         \tag{1}
\]
Indeed every nonpositive Dirichlet mode of \(A_i\) is disjoint from the opposite chamber \(C_{3-i}\) and its three test functions, from the material modes of \(J\), and from the accessible test region. The measured defects restrict on these hidden open sets to negatives of regular enclosure solutions, so are form-orthogonal to the new modes. The common material ball proves independence from the defects as in the two-sided budget. First pair a proposed dependence with its strictly lower common-material component to eliminate it, then restrict to the ball and use continuation of the regular solution. The previous accessible-ball or strictly-lower-mode argument eliminates the remaining defect coefficients. Thus in the same notation, whenever there is a chosen opposite chamber, \(R\ge N_{C_{3-i}}^\le(t)+N_{A_i}^\le(t)\). At \(R=3\) this gives (1), including exclusion of equality.

Every nonzero real phase on \(C_i\) changes sign by ground-state orthogonality. Each sign domain \(V\) has a positive ground state at \(t\), the signed restriction of that phase. Positive level truncations give its zero extension even at an irregular frontier. If \(V\) missed \(P\), openness and the local one-sided wall charts would give \(V\subset A_i\), contrary to (1). This proves both sign assertions. For the finite witness, strict positivity at a selected point persists on an open interval of phase directions. Compactness of the direction circle gives finitely many points with a strictly positive evaluation in every direction, equivalent to the stated convex hull property.

In fact **three pocket points per determination suffice**. Choose a finite witness excluding zero values. Its convex hull contains a disk about zero, a property preserved for a smaller disk under sufficiently small perturbations of the points. Perturb the points inside their respective pockets so that no two values are collinear with zero. A nonzero real phase cannot vanish on any open ball, by continuation to infinity, so finitely many lines in the value plane can be avoided within every such perturbation ball. Triangulate the resulting convex polygon by its vertices. The origin lies on none of its edges or diagonals, and thus lies strictly inside a triangle of three of the selected values. In particular the [explicit rectangular pocket model](../Schiffer_Ansh/scratchpad/incompatible-pocket-index.md) with a strictly positive first real mode on its pocket cannot be the *sole* mismatched pocket of an \(R=3\) collision with those same native phase spaces. That model passes the full-rank crossed-energy test.

## The two determinations cannot cancel on one side of a hyperplane

First \(\lambda_2(P)>t\). Otherwise extend two orthogonal nonpositive Dirichlet modes of \(P\) by zero to \(C_1\). A nonzero combination orthogonal to the sole lower eigenfunction of \(C_1\) would be a threshold eigenfunction there, by spectral expansion. Its vanishing on an open ball of private material contradicts unique continuation. This reasoning allows any number of pockets.

Suppose \(a_1+a_2\ge0\) on \(P\), where \(a_i\) is a real linear combination of the two physical quadratures of side \(i\). If only one coefficient pair is nonzero, the individual sign result above gives the contradiction. Otherwise each \(a_i\) has a nonempty negative set in \(C_i\). On \(I_i=C_i\cap\partial D_{3-i}\) the opposite determination tends to zero by the soft boundary condition. The neighboring fluid in \(C_i\) belongs to \(P\), so taking limits gives \(a_i\ge0\) on \(I_i\). On the rest of the frontier of \(A_i\) the native chamber field is zero. A negative nodal component entering \(A_i\) would therefore remain inside \(A_i\) and have ground eigenvalue \(t\), contradicting (1). This also proves \(a_i\ge0\) on every exclusive component, including disconnected parts.

The negative part \(h_i=\max(-a_i,0)\) on \(C_i\) is now a nonzero member of \(H^1_0(P)\) after restriction. Indeed its positive truncations are compactly supported in \(C_i\), and avoid both \(A_i\) and \(I_i\), where \(a_i\ge0\). Each has compact support in \(P\), and the truncations converge to \(h_i\) in \(H^1\). Testing the chamber equation with the negative part gives
\[
                  \int_P (|\nabla h_i|^2-t h_i^2)=0.
\]
The two open negative sets are disjoint because \(a_1+a_2\ge0\) on \(P\). Thus \(h_1,h_2\) are orthogonal in both \(L^2\) and Dirichlet energy, using the vanishing of the Sobolev gradient almost everywhere on each zero set. They span a nonpositive two-plane in \(H^1_0(P)\), contradicting \(\lambda_2(P)>t\). Replacing both coefficients by their negatives proves both strict signs, even when the initially proposed combination vanishes throughout \(P\).

### Five points suffice even with more than one pocket

Every pocket has four independent germ restrictions with at most one exception. Indeed any linear relation on a pocket \(B\) gives a real function \(a_1=-a_2\) there. Its boundary values are zero since each frontier point belongs to a wall of at least one candidate, and either representation gives the same limiting value. Positive and negative level truncations therefore give a Dirichlet eigenfunction on \(B\) at \(t\). The relation space injects into that eigenspace since each candidate's two phases are independent on \(B\). As \(\lambda_2(P)>t\), there can be only one such pocket, its threshold eigenspace is a simple ground state, and its real relation space has dimension one. On this exceptional pocket the joint values span a three-dimensional subspace and lie in a strict half-space of that subspace: orient the common ground state \(a_1\) to be strictly positive. These same linear-span conclusions hold in every open neighborhood within each pocket by analyticity. [Common phases as pocket eigenfunctions](../Schiffer_Ansh/scratchpad/incompatible-pocket-index.md)

An exceptional pocket \(B\) would be the entire positive nodal domain of each native real phase oriented to represent that same positive ground state on \(B\). Indeed the zero trace on its frontier makes \(B\) a full positive component, and each native real phase has exactly two nodal domains in its \(C_i\) by Courant at the first index of the doublet. In \(C_i\setminus\overline B\) this phase is nonpositive and therefore strictly negative by the strong minimum principle applied to its negative. That open complement is consequently the connected negative nodal domain and also has ground eigenvalue \(t\). It must contain fluid of at least one further mismatched pocket by the individual sign restriction.

Strict positivity in every unit coefficient direction yields a finite witness by compactness of the unit sphere in \(\mathbb R^4\). Start with one whose convex hull contains a ball about zero. Perturb its points by sufficiently small amounts, keeping a smaller ball in the hull. Treat the points in the exceptional pocket first, arranging that every group of at most three of their values is linearly independent in its three-plane. Perturb the other points one at a time, ensuring that every group of at most four involving at least one of these other points is linearly independent. At each step avoid the finitely many linear spans of appropriately sized previously selected subsets. In the exceptional pocket these spans have dimension at most two. At an ordinary pocket point the spans have dimension at most three. Each forbidden span lies in a hyperplane of the local value span, whose preimage has empty interior in every neighborhood by analyticity.

Carathéodory's theorem gives a subset of at most five perturbed values with zero in its convex hull. No subset of at most four involving an ordinary pocket point can do so, by linear independence. Nor can any subset entirely in the exceptional pocket, where the common ground state is positive. The smallest subset witnessing zero therefore has five members. A minimal convex representation is affinely independent and has strictly positive coefficients, proving that these five actual values form a four-dimensional simplex with zero strictly inside.

## Capacity required separately inside each nodal domain

For a bounded set \(S\) let \(\mathrm{cap}_t(S)\) be outer Sobolev capacity with energy \(\int_{\mathbb R^n}(|\nabla\psi|^2+t\psi^2)\), using cutoffs equal to one on a neighborhood of \(S\). For every real phase, and **for every individual nodal domain** \(V\) on side \(i\),
\[
 \mathrm{cap}_t(V\cap P)\ \ge\
 \frac{\mu_i-t}{H^2(1+\sqrt{(\mu_i-t)/t})^2},\qquad
 H=e^{n/4}(2\pi n/t)^{-n/4}.                                                \tag{2}
\]
This strengthens the [capacity charge on the entire overlap](../Schiffer_Ansh/scratchpad/pocket-heat-trace-and-currents.md). The ordinary fourth eigenvalue of the reporting enclosure can be below the measured frequency when the reserved measured and material counts are used. The bound depends on the actual private-domain gap in (1).

Let \(f\ge0\) be the normalized first eigenfunction on \(V\), given by the signed physical quadrature there. Dirichlet heat-kernel domination gives \(\|f\|_\infty\le e^{st}(8\pi s)^{-n/4}\), hence \(\|f\|_\infty\le H\) at \(s=n/(4t)\). For a capacity cutoff of energy \(c\), take \(0\le\psi\le1\) by clipping, and set \(w=(1-\psi)f\). It belongs to \(H^1_0(A_i)\). Indeed the products \((1-\psi)(f-\epsilon)_+\) have compact support in \(V\) because the physical phase is continuous and zero on its frontier. They vanish almost everywhere on the opposite wall's fluid side. Locally in \(V\) that wall is smooth, so the trace characterization places these products in \(H^1_0(A_i)\) after zero extension. The products converge to \(w\) in \(H^1\) by the Sobolev chain rule and \(\min(f,\epsilon)\le\epsilon\). The same approximation puts \((1-\psi)^2 f\) in \(H^1_0(V)\).

Testing the eigenfunction equation with \((1-\psi)^2 f\) gives the exact energy excess
\[
 \int(|\nabla w|^2-tw^2)=\int f^2|\nabla\psi|^2\le H^2c,
 \qquad \|w\|_2\ge 1-H\sqrt{c/t}.
\]
When the norm lower bound is positive, (1) and rearrangement prove (2). When it is nonpositive the cutoff energy already exceeds the right hand side of (2). Taking the infimum proves the claim. In particular every real line through zero divides the physical values on \(P\) into two preimages, each of capacity at least (2). The nodal-domain argument and (2) also apply above residual count three on any side where the private-region gap (1) is certified directly, using the mismatched fluid of the selected chamber.

## Uniform capacity for every joint projection

Put \(m=\min\{\mu_1,\mu_2,\lambda_2(P)\}>t\), and let \(w=a_1+a_2\) be any nonzero joint real projection. Then
\[
 \mathrm{cap}_t\{x\in P:w(x)<0\}
 \ \ge\ \frac{m-t}{H^2(1+\sqrt{(m-t)/t})^2}.                         \tag{3}
\]
Replacing \(w\) by \(-w\) gives for its positive set. This estimates the capacity separately in the preimage of *each* open linear half-space of the joint value space, using no bound on the number of pockets.

For one zero coefficient pair this follows from (2), since its right hand side is increasing in the private ground eigenvalue. Otherwise let \(f_i=a_i^-/\|a_i^-\|_2\) on \(C_i\). The normalized function is a Dirichlet eigenfunction at \(t\) on the open negative set, by the chamber equation and the same positive-level truncations. Heat-kernel domination on this open set gives \(\|f_i\|_\infty\le H\). Let \(\psi\) be a clipped cutoff of energy \(c\), equal to one on a neighborhood of the negative set in (3), and put \(v_i=(1-\psi)f_i\). Each test splits into zero-extended pieces in \(H^1_0(A_i)\) and \(H^1_0(P)\). To check this, use the compactly supported approximants \((1-\psi)(f_i-\epsilon)_+\) within \(C_i\). At any \(I_i\) point in their possible support, \(a_i\le-\epsilon\|a_i^-\|_2<0\). Since \(a_{3-i}\) tends to zero there, the entire adjacent pocket side of a sufficiently small wall chart has \(w<0\). The approximant vanishes on that side, hence has zero trace on the smooth wall there from both sides. The remaining interface points have neighborhoods on which the approximant vanishes, or are covered by the same strict inequality at the edge of its possible support. A finite partition of unity on the compact support gives admissibility of the separate pieces. Passage to the limit uses the same truncation convergence as for (2).

On \(P\) the two cut tests have disjoint positive sets. Indeed simultaneous strict negativity of \(a_1,a_2\) forces \(w<0\), where the cutoff has removed both. On the private parts they belong to distinct summands. Consequently the two tests in the direct sum of Dirichlet spaces on \(A_1,A_2,P\) are orthogonal in both mass and energy. Its second eigenvalue is at least \(m\), since each private summand has spectrum at or above \(m\) and \(P\) has at most one eigenvalue below \(m\).

For each test the energy in excess of \(t\|v_i\|_2^2\) is exactly \(\int f_i^2|\nabla\psi|^2\le H^2c\), and its mass norm is at least \(1-H\sqrt{c/t}\). When this lower bound is positive, the two tests give a two-plane whose Rayleigh quotients are at most \(t+H^2c/(1-H\sqrt{c/t})^2\). Min–max and rearrangement prove (3). A nonpositive mass lower bound already gives (3). In particular (3) applies to a pair with one differing chamber per side at any reporting index whenever the three purely geometric comparisons \(\lambda_1(A_1),\lambda_1(A_2),\lambda_2(P)>t\) are certified directly. Each real phase still has a nonzero negative part since the connected chamber carries two independent threshold modes and a lower ground state. The negative set may then have several components.

## Signs on the part of the opposite wall inside the chamber

Suppose there is exactly one mismatched pocket \(P\) and \(\lambda_1(P)\ge t\). Let \(I_i=C_i\cap\partial D_{3-i}\), where \(U_i\) is evaluated as a regular interior field. Then \(0\in\operatorname{int}\operatorname{conv} U_i(I_i)\) as well. If a real phase were nonnegative throughout \(I_i\), any negative nodal domain would miss this interface and hence lie wholly in \(A_i\) or wholly in \(P\). The former contradicts (1). In the latter case it would be a proper subdomain of \(P\) missing a ball on which the phase is positive, by the sign restriction above. Its positive ground state at \(t\) would give \(\lambda_1(P)<t\), by strict Dirichlet monotonicity on the connected pocket. The negative and positive cases give the asserted convex hull statement. This uses the actual values on the buried wall, where the two determinations play different roles.

Since \(\lambda_2(P)>t\), at most one pocket has ground eigenvalue at most \(t\). If **every** pocket has strictly higher ground eigenvalue, the same interface sign condition holds on the union \(I_i\), for any number of pockets. More than one mismatched pocket can otherwise distribute the two signs. These tests leave the case in which the joint values surround zero in four dimensions geometrically possible.
