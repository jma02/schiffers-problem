# A single axial pattern detects axial symmetry; a second wave identifies the shape

**Result.** Let \(N\ge3\), let \(L\) be a line parallel to the incident
direction \(d\), and use an origin on \(L\) for the far-field normalization.
At any \(k>0\), the one-wave far field is invariant under all rotations
fixing \(L\) pointwise **if and only if** the obstacle is invariant under
those rotations. This holds for both sound-soft and sound-hard obstacles
of the class in the PDF, including disconnected ones. For a different
choice of origin one rephases the *complex* far field by the usual
translation phase; the assertion is not about its modulus.

**Two prescribed waves.** If the true obstacle is a body of revolution
about \(L\), a wave along \(L\) and a wave not parallel to \(L\) determine
it against **all** admissible competitors of the given boundary type.
For a ball, *any* two prescribed nonparallel directions work, with no
restriction on \(k\), radius, location or size of a competitor. The
competitor is never assumed axisymmetric. These are fixed-frequency
conclusions; no frequency derivative is used.

## 1. From invariance at infinity to a restriction on the boundary

Use coordinates \(x=z d+\rho\omega\), \(\rho>0\),
\(\omega\in S^{N-2}\subset d^\perp\). A symmetry of the obstacle is
a symmetry of the field by the direct uniqueness theorem and the axial
incidence. Conversely suppose only the **data** have that symmetry.
The rotated and original scattered fields coincide outside a large ball
by Rellich. The incident wave is already invariant. Every infinitesimal
rotation \(T\) in \(d^\perp\) therefore satisfies \(Tu=0\) on that open
set, hence on the connected physical exterior by analyticity. Locally in
the exterior off \(L\), the field depends only on \((z,\rho)\). This
does **not** assume that a whole orbit at finite radius is in the exterior.

At a boundary point off \(L\), write \(P=\operatorname{span}(d,\omega)\)
for the meridian plane and \(O=P^\perp\) for the tangent space to its
rotation orbit. Suppose the unit normal has a nonzero \(O\)-component.
There is an infinitesimal rotation transverse to the boundary there.
Choose its sign outwards. On a small patch, flowing for a small fixed
positive time moves the entire patch into the physical exterior. The flow
is transverse uniformly, so on the exterior side of this patch the values
and their continuation agree with the field composed with that rotation:
the intervening short flow segments stay in the exterior and \(Tu=0\).
This gives an analytic continuation across the patch. In a smaller
cylindrical coordinate chart it has the form \(w(z,\rho)\) throughout
the chart, including the patch, by continuation of \(Tu=0\) for all
the rotations. The projection of the boundary patch to \((z,\rho)\)
is open locally: a transverse orbit coordinate can be solved for in
its boundary equation. This is the use of transversality that would be
lost by looking only at a single boundary point.

- **Dirichlet:** \(w=0\) on that open subset of the meridian plane. Then
  the physical total field vanishes on an open exterior set, impossible.
- **Neumann:** both real gradients belong to \(P\) and are perpendicular
  to the boundary normal. On a dense subset of this boundary patch the
  two real gradients span **all** of \(P\). To see this, their squared
  wedge norm is a real-analytic scalar, not identically zero on the
  connected exterior. Nontriviality follows from the
  [outgoing-interference rank test](exposed-patch.md): a nonempty hard
  obstacle scatters the incident wave, and along a suitable ray the two
  normalized gradient parts give independent directions \(d,\hat x\).
  The same rank-two test works in any \(N\ge2\). On our extended chart
  the squared wedge norm depends only on \((z,\rho)\). Vanishing on any
  open subpatch of the wall would, by the open projection, force
  vanishing on an ambient exterior open set, contradicting analyticity.
  Thus the normal is **entirely in \(O\)** on a dense subset and hence
  on the whole transverse patch.

## 2. Rule out transverse hard patches, including their possible endpoints

For Neumann we have shown that at every boundary point off the axis,
\(|\operatorname{proj}_O\nu|\) is either zero or one. This continuous
quantity is therefore locally constant on that part of the boundary.
If it is one at \(p\), the constant vector \(d\) is tangent on its entire
relatively open-and-closed region. The line \(p+td\) stays off \(L\)
at fixed positive \(\rho\). The set of times for which it lies in that
region is open by uniqueness of the flow of the tangent vector \(d\)
on the \(C^2\) surface, and closed by boundary compactness and continuity
of the projection off \(L\). It contains zero, so the entire line would
lie in a bounded boundary. Contradiction.

Thus for either boundary type all rotation generators are tangent
everywhere on \(\partial D\) (they vanish on the axis). Their flows
preserve the boundary and its interior side, hence \(D\) is axially
symmetric. For an empty obstacle the equivalence is immediate; no
nonempty obstacle can have zero scattering for one plane wave of either
type.

## 3. Apply the second wave

A matching obstacle for the first measurement must share the true
axis by steps 1-2, regardless of prior information about that competitor.
Choose a rotation two-plane in \(d^\perp\) onto which the second
direction has nonzero projection. Both obstacles are invariant under
these rotations. The [angular-shell argument](angular-obstruction.md)
now rules out a bounded discrepancy for the second wave. Briefly, on
such an invariant component the energy identity removes all sufficiently
large angular orders. A local polynomial in the angular generator
continues this cutoff to infinity; the projected incident plane wave
has arbitrarily high orders that an outgoing field cannot cancel.

For sphere data there is an alternative check. Apply symmetry recognition
to both incidences using their axes through the sphere center. Invariance
under rotations fixing two nonparallel axes forces full rotation
invariance: the stabilizers generate \(SO(N)\). In coordinates with
the two axes in the \(e_1,e_2\) plane, their infinitesimal rotations
give the \(e_i,e_j\) rotations for \(i,j\ge2\), then those in \(e_1,e_j\)
for \(j\ge3\) by linear combination, and finally \(e_1,e_2\) by a
commutator. A bounded radial open obstacle with connected exterior
and regular boundary must be a ball. Different concentric radii cannot
match a plane wave, by the angular-shell test. This check even allows
different (constant) Dirichlet/Neumann types on the two balls: the radial
shell energy has no boundary endpoint term for either type separately,
and on identical balls different types would give zero Cauchy data.

**Worked:** axial symmetry is a consequence of the first measured
pattern, not an imposed prior on the rival. With a second nonparallel
wave the previously required common-axis prior disappears. **What
failed:** a hard normal trace can vanish at a nonsymmetric point of a
rival even if nearby points violate it; rank on one point gives no
boundary classification. Nor does an axial first wave alone distinguish
all generating profiles along a common axis.
