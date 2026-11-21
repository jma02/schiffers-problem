# Two planar hard waves: count the winding cases instead of ruling them out

**Result.** Let \(N=2,\ k>0\), and let the first plane wave have any fixed
direction. For **every** attainable full Neumann pattern \(A\), its
realizations among *all* obstacles in the PDF form an at most countable
set. All but countably many second directions distinguish all members of
this set simultaneously. There is no bound on frequency, size, number
of components, boundary curvature, or degree of vanishing shared across
the class. There is no assumption of boundary analyticity.

The key is that the [winding obstruction](hard-wall-2d.md) did not have
to exclude every larger nearby rival. A component can be in one of two
states: its exterior field extends across some open patch, or it does
not. A nearby outward competitor that is not already excluded changes
state. Count within each state separately.

## 1. Three facts for a fixed member of the fiber

Write \(u\) for its complex total field and \(E_D\) for its connected
exterior. Omit the empty obstacle, distinguished by its zero pattern.

* **No localized outward departure in a sufficiently small \(C^1\)
  neighborhood.** Any component of a nearby rival with an outward part
  must be a graph *strictly outside along the entire reference component*.
  Here we only use the departure argument in steps 1-2 of
  [the boundary expansion note](three-hard-waves.md), not its stronger
  rank requirement for two parallel curves. Indeed \(\Re u,\Im u\) are
  real-linearly independent by the far plane wave. At any putative endpoint
  of a positive-height graph interval select a nonzero normalized real
  combination vanishing there. Its evenly reflected leading harmonic
  polynomial in a conformal boundary chart has order \(1\le n\le M_D\),
  uniformly over the endpoint and combination. A nonzero crossing angle
  is at least \(\pi/M_D\) (if any such angle exists); a separate
  tangential departure is impossible by the gradient-line test. In a
  \(C^1\)-small graph all meeting angles are smaller. Each component is
  a circle, so an open positive set with no endpoints is the whole circle.
  The exterior above the upper graph is connected by the collar
  homeomorphism, ensuring the required comparison really is in the
  common unbounded exterior.
* **A nontrivial scalar detector.** The real-analytic scalar
  \(H=\det(\nabla\Re u,\nabla\Im u)\) on \(E_D\) is not identically
  zero. The [outgoing-interference argument](exposed-patch.md) works
  with two rows in 2D: choose \(\omega\not\parallel d\) where the
  far field is nonzero. Along suitable radii the normalized complex
  gradient has real part tending to \(d\), and \(r^{1/2}\) times its
  imaginary part tending to a nonzero multiple of \(\omega\).
  Multiplication by the nonzero complex normalization does not affect
  the real rank. Conversely, on a rival's exposed Neumann arc in \(E_D\)
  both gradients are tangent to the same line, so \(H=0\).
* **Marking convention.** Mark a boundary component if the exterior
  germ of \(u\) extends as a Helmholtz solution through at least one
  nonempty relatively open patch of that component. This is an intrinsic,
  possibly noncomputable yes/no property of a *realization*. It does not
  assert that the whole component is analytic or that distinct
  realizations have the same marks.

## 2. Compare two realizations with the same marks

On a **marked** component choose a small open arc with an analytic field
extension. The corresponding \(H\) extends real analytically across
the arc and is zero on it by Neumann. There is some point \(p\) of the
arc where \(t\mapsto H(p+t\nu(p))\) is not identically zero near
\(t=0\). Otherwise, shrink to a common tubular patch inside the extension:
the one-variable identity theorem along every normal would make \(H=0\)
on an exterior open set, contradicting the detector above. Along the
chosen straight normal the zero at \(t=0\) is isolated, even if all its
first few derivatives vanish. Thus there is no sequence of sufficiently
close matching graphs protruding around the whole component: each would
give a positive root tending to zero on this *fixed normal*. This argument
does not rely on a quantitative analyticity radius or a sign of \(H\).

On an **unmarked** component, an outward part of a matching graph marks
the *rival's* corresponding component. Indeed an open outward subarc
lies inside the reference exterior; the reference field there continues
the rival's field from the exterior side of that arc. Thus, if both marks
are zero, not even an outward subarc is possible.

Consequently, in the stratum with the same component labels and binary
marks, every sufficiently close matching rival is contained in \(D\).
The reasoning is one-sided. Inward floating graphs, the winding of the
trace, and the existence of *individual* larger rivals at positive
distance need not be decided.

## 3. Count the strata, then use the next wave

Choose an ordering and oriented regular parametrization of the finitely
many boundary circles of each realization. For a fixed number of components
and ordered vector of marks, these representatives lie in a finite product
of separable \(C^1(S^1,\mathbb R^2)\) spaces. In the resulting second-
countable metric subspace, closeness implies the graph representation
with the indicated correspondence. Area has a **strict relative local
maximum at each realization**: a distinct contained regular open set
has strictly smaller area. There can be only countably many such maxima,
as each can be assigned a basis element on which it is the unique
maximizer. Taking the countable union over component counts and finite
mark vectors proves the countability of the full fiber.

For any two distinct members, infinitely many bad incidence directions
in \(S^1\) would have an accumulation point. Real analyticity in incidence,
for every observation, would give equality for all incidences, contradicting
Theorem 1 in the PDF. Take the countable union of these finite exceptional
sets over all pairs (and exclude the first direction). As in the
[soft proof](two-soft-waves.md), for a good second direction all but
countably many single observation angles distinguish the fiber as well.

**Worked:** counting by analytic extendibility replaces a failed attempt
to prove zero boundary winding. Only the existence of one isolating normal
per marked component is needed. **What failed / scope:** there is no
unconditional exclusion of winding or of every nested pair. In dimensions
\(N>2\), two real gradients tangent to a hypersurface need not be parallel;
also a leading homogeneous Neumann polynomial may be harmonic in the
tangent variables alone. The planar departure and detector results cannot
simply be used in those dimensions.
