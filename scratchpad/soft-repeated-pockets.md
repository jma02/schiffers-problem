# One soft column counts jointly accessible copies of the same pocket

Fix \(N\ge2,\ k>0\), one traveling incident plane \(I_d\), a nonempty admissible
bounded sound-soft obstacle \(D\), and its total field \(U=I_d+w\).
Write \(A(\omega)=w^\infty(\omega)\). This measured function is not
identically zero: otherwise Rellich gives \(w=0\) and the incident
plane, of modulus one, would vanish on a physical wall. There are no
further incident fields in what follows.

Let \(W\) be a bounded connected open set and let
\(g_jx=R_j x+a_j\) be finitely many Euclidean isometries. Suppose each
copy \(g_j W\) belongs to the *same physical exterior* and
\(v_j=U\circ g_j|_W\) is in \(H^1_0(W)\). Thus it is an eigenfunction
of the same real Dirichlet Laplacian at \(k^2\); let \(m\) denote its
real multiplicity. Copies can touch the physical wall. Assume **joint
access**: \(W\) is in the unbounded component of
\(\bigcap_j g_j^{-1} E_D\), where \(E_D=\mathbb R^N\setminus\bar D\).
It is enough that one point of \(W\) can escape there, since \(W\)
is connected. The copies need not be disjoint.

The following rank uses only positions, orientations and the one
measured complex column. Define \(t_j=R_j^\top a_j\) and
\[
 B_j(\omega)=e^{ik\omega\cdot t_j} A(R_j\omega),\qquad
 H_{ij}=\int_{S^{N-1}}\overline{B_i(\omega)}B_j(\omega)\,d\omega .
\]
Then
\[
                              2\operatorname{rank}_{\mathbb C}H\le m .   \tag{1}
\]
In particular **\(J\) distinct translations of the same pocket
require multiplicity at least \(2J\)**. The geometry of an individual
pocket is unrestricted here. At a double eigenvalue there cannot
even be two such translated copies, however small their nonzero
separation. No obstacle has actually been translated or remeasured.

Proof: choose a maximal complex-linearly independent subfamily of the
\(B_j\). A real relation on \(W\) among the two phases of the
corresponding \(v_j\) reads \(\Re\sum c_j U(g_jx)=0\). This Helmholtz
identity continues to infinity by joint access. The rotated and
shifted incident sum is a finite trigonometric polynomial. Its real
part tends uniformly to zero there by decay of the scattered sum, so
it is identically zero. Indeed the squared mean on expanding balls
tends to the sum of the squared coefficients after collecting equal
frequencies, including opposite ones from taking the real part.
What is left is an outgoing sum with zero real part at infinity
(identically on the exterior of a ball). Such a field vanishes:
varying the radius in its outgoing asymptotic forces its complex far
field to vanish, then apply Rellich. Its far field is
\(\sum_j c_j B_j\), by the direct translation/rotation asymptotic.
All \(c_j\) therefore vanish. This gives \(2\operatorname{rank}H\)
real independent modes in \(W\), including when opposite incident
directions would cancel a standing plane.

For translations, \(B_j=e^{ik\omega\cdot a_j}A(\omega)\). The
distinct characters are linearly independent on every open patch
of the sphere: a relation continues analytically to the whole sphere
and would give zero far field for a finite set of distinct outgoing
point sources, contrary to their separate singularities after
Rellich and continuation on the punctured space. Since \(A\ne0\)
on some patch, all \(B_j\) are independent. The conclusion extends
to each fixed orientation with distinct translations. More generally
if there are \(h\) independent rotated patterns \(A(R_j\,\cdot)\),
there can be at most \(h\lfloor m/2\rfloor\) distinct vectors \(t_j\)
among all the tested placements. Apply [the finite shift bound](soft-adapted-conormal.md)
to the span of those rotated patterns and the span of the \(B_j\):
each distinct shift supplies a nonzero intersection. Repeated vectors
with different orientations are not counted twice by this bound.

## When access is automatic

- **Convex reference; \(J\le N\):** Each compact convex \(g_j^{-1}\bar
  D\) strictly separates from a chosen \(p\in W\) by a normal \(n_j\)
  pointing toward \(p\). There is a nonzero direction \(b\) with
  \(n_j\cdot b\ge0\) for all \(j\): take a vector orthogonal to their
  span if possible; otherwise \(J=N\) and solve \(n_j\cdot b=1\).
  The ray \(p+[0,\infty)b\) stays free. In particular at a doublet a
  convex soft background cannot have two translated copies anywhere
  in its exterior.
- **Convex reference; collinear translations, arbitrary \(J\):** Order
  the translations along their line. When a translated solid is
  added, its intersection with the previous union is its intersection
  with its immediate predecessor. Indeed a point in the new solid
  and in an earlier one lies in every intermediate translate by
  convexity. By the finite closed convex nerve theorem the union is
  homotopy equivalent to its nerve. Adding
  a vertex with a nonempty link adds a cone on a link which is itself
  a cone at its predecessor: a common intersection with any earlier
  vertex remains nonempty after including that predecessor. This
  addition retracts back onto the link, for example by collapsing
  the new vertex to its predecessor. An empty link just adds an
  isolated point. Induction gives a union homotopy equivalent to
  finitely many points. In particular the union has
  zero reduced cohomology in degree \(N-1\) for \(N\ge2\); Alexander
  duality for the compact union gives connected complement.
- **No convexity, sufficiently separated placements:** if the inverse
  obstacles are contained in pairwise disjoint closed balls, joint
  access holds. If \(p\) starts in one ball, use that individual
  obstacle's connected exterior to reach its sphere and step out
  in the free collar (enlarge the balls slightly). The exterior of
  finitely many disjoint balls is connected. Other configurations
  can satisfy the actual access condition even when none of these
  sufficient tests apply.

**Worked:** the outgoing parts of the copies have known relative
phases in *observation* angle. Keeping these parts doubles the real
rank, even though the translated incident planes themselves are all
proportional. The estimate concerns repetitions of a discrepancy, not
the translation of an entire reconstructed obstacle.

**What failed / remains:** separate paths from each physical copy to
infinity need not give a common path for their pullbacks. A relation
in a bounded component of the joint fluid need not reach infinity.
Also, nearly coincident placements can have a very small least Gram
eigenvalue while their exact rank is full. This does not exclude
one isolated nonsymmetric doublet with no regular returning mode,
or a general one-wave collision.
