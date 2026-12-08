# An all-frequency test on the measured soft far field

Use one prescribed plane at \(k>0\) in \(\mathbb R^2\). Let \(F(\omega)\)
be its full complex far field for a nonempty bounded \(C^2\) soft
obstacle with connected exterior. If even **one actual solid
component** has analytic walls and the Schwarz-carrier quantity
\(b=0\) defined in the [pocket theorem](soft-pocket-schwarz-capacity.md),
then
\[
         \left|\int_{S^1} F(\omega)F(-\omega)\,d\omega\right|
                      <\int_{S^1}|F(\omega)|^2\,d\omega .             \tag{1}
\]
The strict inequality holds for every frequency and incidence, even
at an interior resonance. No separate measurements of the components
or of the opposite incidence are needed: \(-\omega\) is an **observation
direction in the same column**. The other physical components can be
arbitrary admissible soft solids. Equality in the measured test thus
rules out every candidate with such a component. We do not claim there
are single-plane examples attaining equality.

The same conclusion holds for a component which is a [connected
whole rational lemniscate sublevel](soft-pocket-lemniscate.md), even
if its single-valued Schwarz carrier size is positive.

## Individual surface sources

Write \(D_j\) for the solid components. With the unit outer normal to
the solid, put \(\sigma_j=-\partial_\nu U\) on \(\partial D_j\). The
zero extension of the total field has the global representation
\(U^0=I_d+\sum_j\Phi_k*(\sigma_j\,ds)\), where
\(\Phi_k=(i/4)H_0^{(1)}(k|\cdot|)\): this follows by taking
\((-\Delta-k^2)U^0\) in distributions and using entire outgoing
uniqueness for the difference. Define the radiation transform of a
surface density by
\(\mathcal R\tau(\omega)=\int e^{-ik\omega\cdot p}\tau(p)\,ds_p\).
The full far field is a common nonzero constant times
\(\sum_j\mathcal R\sigma_j\).

In fact, in any real linear dependence
\[
               \sum_j\mathcal R\Re(c_j\sigma_j)=0,\qquad c_j\in\mathbb C ,
                                                                    \tag{2}
\]
**every coefficient on a component with \(b(D_j)=0\) is zero**.
Hence \(l\) such components contribute \(2l\) independent real
radiation patterns from the real and imaginary parts of their
conormals, independent even modulo the span on the other components.
This is a statement about the actual partial sources, not an algorithm
for separating them from one column. Compare the [resonance and
real-rank obstruction for rooms](../Schiffer_Ansh/scratchpad/room-quadrature-rank.md):
the invariant here does not leave a discrete set of frequencies
untested.

Suppose (2) holds and set
\(V=\Phi_k*\sum_j\Re(c_j\sigma_j)\,ds\). Rellich gives \(V=0\)
throughout the connected exterior and layer continuity gives zero
trace on every physical wall. Fix an \(i\) with \(c_i\ne0\), and form
\[
                          h_i=\Re(c_i U^0)-V .
\]
It has zero trace on \(\partial D_i\), but has **no singular source
there**. This cancellation must be made before moving complex
coordinates through \(D_i\). Explicitly, the two layer terms on this
component leave only
\[
  \Re[\Phi_k*(c_i\sigma_i\,ds)]-\Phi_k*\Re(c_i\sigma_i)\,ds
        =-i\,(\Im\Phi_k)*(\overline{c_i\sigma_i}\,ds).
\]
The right-hand side is an entire smooth-density Herglotz wave, since
\(\Im\Phi_k=J_0(k|\cdot|)/4\). All other terms, apart from the
incident \(\Re(c_i I_d)\), are bounded-density outgoing or incoming
single layers on the **other** physical walls. The incident measure
therefore has nonzero atoms at \(d,-d\) that no smooth density can
cancel. The open complement of the other solid components is connected
and contains \(D_i\) and its wall (fill the deleted component into
the connected exterior; a free collar connects it). The proof of the
positive-capacity theorem applies to this representation: it used no
boundary condition on the remaining sources, and the continued
incoming Hankel layer has the same absolute logarithmic-sheet
estimate. Consequently \(b(D_i)>0\). This proves (2).

The field \(h_i\) is nontrivial by its incident standing phase at
infinity. It is real: \(\Im V\) is entire (the density of \(V\) is
real), and vanishes in the exterior, hence everywhere. Thus any
component with \(c_i\ne0\) also has \(k^2\) in its Dirichlet spectrum
and has an analytic wall everywhere, even if only \(C^2\) was assumed.
The latter is the [planar nodal-branch observation](../Schiffer_Ansh/scratchpad/nodal-marker-regularity.md):
the regular real arcs at a critical zero have distinct tangent lines
by the leading homogeneous harmonic polynomial, so a \(C^1\) embedded
zero curve cannot switch branches there. Global saturation therefore
forces *every* component to be resonant, analytic, and to have
positive \(b\).

Finally, equality in Cauchy-Schwarz in (1) would make the nonzero
total radiation transform and its reflected conjugate proportional
by a unit scalar. (A zero total would make \(U=I_d\) on the exterior,
incompatible with the Dirichlet wall.) Since
\(\mathcal R\bar\sigma(\omega)=\overline{\mathcal R\sigma(-\omega)}\),
one can choose a *common* nonzero \(c\) such that
\(\sum_j\mathcal R\Re(c\sigma_j)=0\), absorbing the known far-field
normalisation first. Equation (2) forbids that when any component
has zero carrier infimum.

**Worked:** (1) is a condition on an actual measured column, not a
second experiment or just a test on a trial eigenspace. It excludes
antipodal saturation even at interior eigenvalues for the specified
shape class. **What failed / remains:** strictness is not a uniform
margin. For a disk of shrinking radius \(a\) at fixed \(k\), the
monopole dominates and the ratio in (1) tends to one: its coefficient
is of order \(1/|\log(ka)|\) and the other modes total \(O((ka)^2)\)
by the disk Bessel series. Also a nonsaturated column by itself need
not come from a component with \(b=0\). This is not obstacle uniqueness.
