# A single prescribed wave on a residual full-dimensional shape class

**Dirichlet follow-up:** [experiment 29](single-soft-generic.md) supplies
the missing containment by varying the reference, and obtains uniqueness
against *every* admissible soft rival on a residual set of references.
The one-sided categorization here is still needed for its proof.

This experiment keeps **both \(k\) and \(d\) exactly as in the question**.
In the \(C^2\) topology of embedded boundaries, a residual set of admissible
shapes has no relatively open \(C^3\) boundary patch. On this set a single
fixed plane wave is injective for Dirichlet in any dimension, and for
Neumann in dimensions 2 and 3. In the latter case the only input from
scattering is [the exposed-patch argument](exposed-patch.md). For larger
Neumann dimensions that argument works with \(N-2\) linearly independent
prescribed incidences. No finite shape parametrization is imposed.

**Quantifier:** injective *on* the residual set, not "every member of the
residual set is identified against all other obstacles." The following
one-sided conclusion does hold against arbitrary rivals: any obstacle
with no analytic boundary patch is contained in **every** realization
of its pattern (for the incidences and boundary types above).

## The category argument

For precision, fix a compact smooth oriented reference boundary manifold
\(M\), with any prescribed finite component structure, and work in the
open set of its \(C^2\) embeddings giving admissible obstacle boundaries.
The assertions are local in this space or hold separately for each
topological type. Small \(C^1\) perturbations of an admissible embedding
are normal graphs and preserve the topology of its complement. We require
a condition on the *image* hypersurface, not on whether a particular
parametrization is analytic.

About a fixed embedding use a countable basis of local graph charts:
project along one of the coordinate directions wherever this is transverse
to the boundary, restrict to smaller parameter and projected disks, and
choose compact rational subdisks inside the projection range. Gates
where the graph exists with a margin are open. Locally the graph functions
depend continuously in \(C^2\) on the embedding, by inversion of the
coordinate projection. In such a gate, for a fixed compact projected disk
\(K\) with interior and positive integer \(m\), the condition
\[
        |D^2 f(x)-D^2 f(y)|\le m|x-y|\qquad (x,y\in K)
\]
is relatively closed and has empty interior. To see the latter, replace
\(f\) in the interior of \(K\) by \(f+\epsilon b\), where \(b\) is a
compactly supported \(C^2\) function whose Hessian is not Lipschitz:
in local coordinates take a smooth cutoff times \(|x_1-x_{0,1}|^{5/2}\).
If the displayed bound held before perturbing, the new Hessian is not
Lipschitz for any nonzero \(\epsilon\). This is a small perturbation of the
*image* and can be implemented on the embedding by adding the height
perturbation composed with the projection on that chart. Being closed
nowhere dense relative to an open gate also gives a nowhere dense subset
in the embedding space (the gate boundary has no interior).

A \(C^3\) patch forces a Lipschitz Hessian on some smaller such disk,
with a finite \(m\). Countably many gates, disks and bounds suffice: take
a countable coordinate basis on \(M\), finitely many projection axes
and rational disks in the projected space; alternatively take a countable
subcover of embedding neighborhoods with fixed smaller graph charts,
using separability. This puts all embeddings with a \(C^3\) image patch in
a meagre set. The argument can be performed in the \(C^2\) neighborhood
of **any** admissible embedding; it neither bounds curvature globally nor
removes any topological types. The residual assertion is for this topology,
not a probability estimate, and not for the topology on analytic shapes.

## Apply it in the correct orientation

Suppose \(D\not\subset D'\). There is an open ball of \(D\) in the
connected exterior of \(D'\). The relative boundary in that exterior of
the common unbounded component has an exposed patch of \(\partial D\).
At equal data this patch contains a real-analytic subpatch by the
exposed-patch argument. Thus a \(D\) with no analytic patch must satisfy
\(D\subset D'\) for **every** rival. If both obstacles have this property,
reverse the roles to get equality. At a fixed frequency and fixed
incidence this also proves the collision relation inside the product of
embedding spaces, off equality of shapes, lies in a meagre set. This
last pairwise notion alone would not imply injectivity against all rivals.

A datum admitting such a \(D\) has it as its unique least realization
under inclusion, since the containment holds against every member of
its fiber. A larger analytic- or mixed-patch rival would still produce
the same data. There is no inference that the least element fills the
[finite outer envelope](finite-envelope.md) in the Dirichlet case.

**Worked:** an arbitrary *prescribed* wave, not a generic choice of wave,
is injective on a residual infinite-dimensional class. **What failed:**
meagreness in the space of pairs is not meagreness of the projection to
one factor. Nor can a limit of distinguished rough pairs be asserted
distinguished when the limiting shapes are smooth or analytic.
