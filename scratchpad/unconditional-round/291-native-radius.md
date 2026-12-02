# One prescribed plane wave identifies a planar obstacle through \(kR=2.295\)

Let a bounded planar sound-soft obstacle with connected exterior and one-sided Lipschitz boundary fit in a closed disk of radius \(R\). If \(kR\le459/200\), its exact complex far field for one prescribed plane wave, observed in all directions, uniquely determines it among all obstacles in the same class. The disk center may be unknown. Competitors may have arbitrary size, location and number of components. Since the wavelength is \(2\pi/k\), the largest permitted enclosing disk has diameter about 0.731 wavelengths. [Corollary 8 and the enclosure diagram](../../finite_list_short.pdf#page=20) · [Contact at a Lipschitz wall](300-lipschitz-contacts.md)

## Why two matching candidates are impossible

Scale the lengths by \(k\), put the disk center at the origin and choose the incident direction as the positive horizontal axis. Every matching obstacle lies in the fixed preliminary polygon \(W\). The two supporting lines perpendicular to the wave give the strict bounds
\[
       -37635/8192 < x < 49679/8192.
\]
The forward cap is \(3/64\) farther from the disk center than in the \(2.29\) proof. [Preliminary enclosure](276-envelope.md) · [Axial support estimates](288-axial-caps.md) · [Earlier proof](287-native-radius.md)

Fit one concave, piecewise quadratic upper curve \(T\) on this longer interval. If a rival reaches it, \(y-T(x)\) has a nonnegative maximum on the rival strictly between the caps. The tangent to the translated curve there leaves the true disk strictly below it. The true pressure must vanish along the rival's wall near the contact. Its tangential derivative is zero, and the local curvature gives a third relation between its second tangential derivative and its first normal derivative. If both quadratures have zero gradient, the endpoint of the contact test requires only a vanishing normal derivative. This covers a wall corner. The argument also covers a contact at a join, using the one-sided quadratic pieces. [Wall contact equations](216-curved-graph.md)

Both parts of the complex pressure must satisfy all three conditions at the same point. The interval calculation rules this out on the entire upper comparison, allowing all positions up to \(W\), every supported curvature, every complex angular mean of the outgoing field and the infinite angular tail. Reflection in the horizontal axis gives the lower comparison. Intersect \(W\) and the axial slab with the upper tangent half-planes and their reflections. Every rival, as well as the true disk, is contained in the resulting polygon. [Rational curve and contact verifier](291-fitted-curve.md)

On the \(1/32\) grid, the rational area and first moments on 30,142 upper cells give at most two even and zero odd Dirichlet modes through one. If two distinct obstacles agreed, a bounded chamber between them would carry the native pressure's independent real and imaginary parts as Dirichlet eigenfunctions at one. Its positive ground state has eigenvalue strictly below one. Extending the three functions by zero would force at least three modes in the polygon, a contradiction. [Square-average comparison](178-cut-cells.md) · [Chamber proof](../../finite_list_short.pdf#page=21)

## Extent of the certificate

The manifest partitions 106 panels into 186 closed pieces. On the accepted pieces the verifier records 23,116 spatial cells, 149,061 curvature intervals and 37,657,456 projective nodes. It checks each piece on the same frozen curve and at the same reporting radius. The mode count alone gives no information about a rival that extends outside the polygon. The subsequent proof at \(2.30\) completes the transverse contact checks with a new comparison curve. [Theorem through 2.30](296-native-radius.md) At \(2.367\) the size-only list bound is two. At arbitrary size the finite-list theorem applies. [Per-piece manifest](291-fitted-replay.tsv) · [Two-mode polygon on the longer slab](294-extended-spectrum.md) · [Two-candidate theorem](231-list-two.md)
