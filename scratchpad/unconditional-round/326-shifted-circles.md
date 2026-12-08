# Two zeros on a prescribed observation circle

Fix one incident plane wave in the plane and its full complex far field. Only the true solid must fit in a disk of radius \(2.368/k\). All compact regular closed sound-soft competitors with connected exterior are allowed. Use coordinates scaled by \(k\), with origin at the disk center and the wave traveling along the positive horizontal axis. Write \(U\) for the true total pressure.

**If there is a rival, every circle centered at \((-0.45,1.2)\) or \((-0.45,-1.2)\) of radius between 3.651 and 3.83 contains at least two distinct non-isolated joint zeros of \(\Re U,\Im U\).** The same holds on the two circles of radius 3.81 centered at \((3/8,\pm5/4)\). Every point tested is outside the true disk. Checking any one of these circles suffices for uniqueness if it has at most one joint zero with linearly dependent real and imaginary gradients. In particular it suffices that the total pressure be nonzero all around that circle. Its placement guarantees contact with the exterior of the enclosure. The earlier centered-circle criterion required checking a path to infinity as well. [Centered-circle result](311-chamber-traces.md)

For the radius-3.81 test there is a finite-data version. In the outgoing expansion about the **true disk center**, keep the measured angular orders \(|m|\le600\) and add the exact incident plane. If the modulus of this finite expansion exceeds \(1/400000\) everywhere on either shifted circle, the full pattern identifies the obstacle. The circle lies at distance greater than 2.5 from the expansion center. The tail estimate from the radius-2.38 reporting rim applies there to every true shape inside radius 2.368. Its proof requires only strict containment in that reporting rim and uses the same wave. [Hankel tail estimate](325-opposed-band.md#a-certified-finite-band)

## A test using nine measured coefficients

Use the center of the known enclosing disk as the origin, rotate the incidence to the positive horizontal axis, and divide out the incident phase at the origin. In these coordinates the expansion of the measured field outside the disk is
\[
 U=e^{ix_1}+\sum_{n\in\mathbb Z}b_n H_{|n|}^{(1)}(r)e^{in\theta}.
\]
For the filled disk of radius \(a=2.368\), let \(b_n^*=-i^{|n|}J_{|n|}(a)/H_{|n|}^{(1)}(a)\). If
\[
 \left(\sum_{|n|\le4}|b_n-b_n^*|^2\right)^{1/2}\le 0.001,
\]
then the full one-wave far field identifies the true obstacle among all compact regular closed competitors with connected exterior. Nine measured coefficients certify this conclusion. The uniqueness statement compares obstacles that agree on the full far field.

To see why, keep only the nine scattered modes of the reference disk and add the exact incident plane. The filled-disk energy inequality, completed in squares for the remaining orders, bounds the difference between this reference pressure and the actual total by \(0.064\) everywhere at \(r\ge2.5\). This uses the low-order distance above and holds for asymmetric true obstacles. The verifier evaluates the tail bound with orders through 16 and a majorant for all higher orders. Contact with the reporting disk is covered by taking slightly larger reporting radii and passing to the limit in the comparison. [Coefficient estimate and normalization](203-echo-test.md#seven-coefficients-near-the-filled-disk-pattern) · [Variational comparison for rough walls](312-rough-recovery.md)

The circle of radius \(3.81\) centered at \((3/8,5/4)\) lies wholly at \(r>2.5\). On this circle the nine-term reference pressure has modulus greater than \(0.070\). The interval verifier parametrizes the circle, encloses the cylindrical harmonics and the incident wave on each arc, and subdivides until the lower bound on squared modulus exceeds \(0.070^2\) on every arc. It tested 2,746 arcs. Thus the true pressure has modulus greater than \(0.006\) on the whole circle. The two-zero result rules out every distinct rival. This test enlarges the certified radius of the filled-disk coefficient test from 2.33, with a tighter tolerance.

## Why the circle reads the native field

A distinct rival requires a bounded connected component \(C\) of the native nonzero field. Otherwise the true solid is the greatest regular closed match and any proper submatch would have a Dirichlet discrepancy inside the subcritical true disk. The six-mode enclosure \(W=(33/32)Q\) contains every such bounded native chamber. Its two pressure quadratures on \(C\) are independent Dirichlet eigenfunctions at one. Along with the positive ground state they give three independent trials of Rayleigh quotient at most one. [Variational recovery](312-rough-recovery.md) · [Certified enclosure](325-list-two.md#six-modes-and-a-second-prescribed-direction)

Consider a disk \(B\) from the first family. Its second Dirichlet eigenvalue exceeds one because its radius is at most \(3.83<j_{1,1}\). The exterior piece \(W\setminus\overline B\) has at most two modes through one. For the smallest radius, the cut-cell count on a mesh of width \(1/10\) gives two on 8,066 cells. Larger disks only reduce this count. Reflection gives the lower circle since \(W\) is symmetric, regardless of the shape of the obstacle. Thus \(C\) has points inside and outside \(B\), and by connectedness it meets its circle in an open arc. Another open arc is outside \(\overline W\), as one checks from the supporting lines of the polygon. The trace of the true field on the circle is real analytic and has only finitely many joint zeros, since it is nonzero on the first arc.

If there were at most one non-isolated joint zero on the circle, one could connect these two arcs along the circle avoiding that point. Each isolated zero on this route can be bypassed in a small punctured disk of native fluid where the pressure is nonzero. This gives a nonzero path from \(C\) to a point outside \(\overline W\), a contradiction. At any non-isolated joint zero the gradients must be linearly dependent by the inverse function theorem. The two required zeros can in fact be chosen on \(\partial C\), by taking the endpoints where the circle leaves the chamber after bypassing isolated zeros. Integrating their count in the radius also shows that the native joint-zero set has length at least \(2(3.83-3.651)/k=0.358/k\) in each of the two corresponding annuli. This uses the coarea inequality on the rectifiable nodal set of a nontrivial real Helmholtz solution away from its obstacle. The two annuli overlap.

## The size of the remaining opening

For \(z=(3/8,5/4)\) and \(B=B_{3.81}(z)\), there is a stronger spectral margin. With \(s=201/200\), the exterior \(W\setminus\overline B\) has at most **one** mode through \(s^2\), by counting on the scaled perforated polygon at threshold one. The mesh of width \(1/12\) uses 11,101 cells. The full disk \(B\) also has at most one mode through \(s^2\), since \(3.81s<3.83\). Thus the split open set \(W\setminus\partial B\) has third eigenvalue strictly greater than \(s^2\). This proves the preceding two-zero argument on this circle too.

In particular the chamber's trace on the circle cannot be confined to an arbitrarily short arc. Here is a conservative explicit estimate. If \(C\cap\partial B\) were contained in a disk of radius \(\epsilon=2^{-300}\) about \(p\), take a radial cutoff \(\chi\) vanishing there, equal to one outside the concentric disk of radius \(d=1/32\), and linear in \(\log|x-p|\) between. For any normalized combination \(f\) of the three orthonormal chamber trials above, \(\|{-\Delta_C} f\|_2\le1\) and \(\|f\|_\infty^2\le e/(4\pi)\). For the latter bound apply the killed heat semigroup for time \(1/2\) to the inverse evolution of \(f\) in this three-dimensional span. The free heat kernel dominates the killed kernel and gives squared \(L^2\)-to-\(L^\infty\) norm at most \(1/(4\pi)\).

The zero extensions of \(\chi f\) have zero trace on the cut and retain dimension three. Indeed their squared norms are at least \(1-ed^2/4\). Testing the equation for \(f\) with \(\chi^2 f\) bounds their energy by \(1+e/(2\log(d/\epsilon))\), using \(\int|\nabla\chi|^2=2\pi/\log(d/\epsilon)\). The quotient of these bounds is below \(s^2\), contradicting the count. This length estimate is much smaller than the annular length bound above. Both estimates still allow a single physical chamber with extended zero arcs.

Run the [rational geometry and spectral verifier](326-shifted-circles.py) from the repository root with

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/326-shifted-circles.py
```
