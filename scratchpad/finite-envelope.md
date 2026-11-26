# A finite outer envelope for all soft rivals of one pattern

Fix \(N\ge2,k>0,d\), Dirichlet, and one attainable full pattern \(A\).
Let \(\mathcal F_A\) consist of all its admissible realizations. For a
compact set \(K\), let \(H(K)\) be \(K\) with all bounded complementary
components filled in. The following statement concerns the *one-wave*
ambiguity itself and does not introduce any new incidences:
\[
 H\!\left(\overline{\bigcup_{D\in\mathcal F_A}D}\right)
      =H(\bar D_1\cup\cdots\cup\bar D_M)
 \quad\hbox{for finitely many }D_i\in\mathcal F_A .
\]
The bound \(M\le1+\lfloor |B_R|/v_k\rfloor\) suffices, where \(B_R\)
contains all realizations as in [the first-pattern note](first-pattern.md),
and \(v_k\) is the [Faber-Krahn volume threshold](two-soft-waves.md).
The envelope need not have \(C^2\) boundary or be in the admissible
class. In particular we have not deduced there are only finitely many
realizations.

**Follow-up:** [experiment 28](finite-soft-fiber.md) does prove that
finiteness. It uses the nodal chambers of the actual field and a
boundary-contact argument in addition to the volume cost studied here.

## Adding any protruding candidate costs at least \(v_k\) in volume

Start with any \(D_1\) in the fiber. For a finite list \(I\) containing
it, let \(K_I=H(\bigcup_{i\in I}\bar D_i)\) and \(G_I=\mathbb R^N\setminus K_I\).
The total fields all agree on \(G_I\), by Rellich and connectedness.
Call the common restriction \(u_I\). It is continuous to \(\partial G_I\)
from inside and zero there: each such boundary point lies on the boundary
of at least one of the finitely many obstacles, and that obstacle's field
has zero trace. The field and its first derivatives on bounded subsets
up to this boundary are bounded, since \(u_I\) is the restriction of
the original regular field of \(D_1\).

If any other realization protrudes outside \(K_I\), add it to obtain a
list \(J\). Some open ball in that protrusion is in
\(G_I\setminus\overline{G_J}\). Take a component \(\Omega\) of this
bounded open discrepancy containing such a ball. On its boundary in
\(\partial G_I\), \(u_I=0\). Any boundary point in \(G_I\) abuts \(G_J\)
and lies on the new obstacle's boundary; taking the trace from \(G_J\)
shows \(u_I=0\) there too. Thus \(u_I|_\Omega\) is a nonzero \(H^1_0\)
Dirichlet eigenfunction at \(k^2\) (truncate its real and imaginary parts
near zero as in `angular-obstruction.md`). It cannot be identically zero
by continuation in \(G_I\) and the incident wave at infinity.
Consequently
\[
                |K_J\setminus K_I|\ge|\Omega|\ge v_k .
\]
This uses the volume of the **filled increment**, not the symmetric
difference of the original two obstacles. No regularity of the seams
of \(K_I\) is required.

The increments in the growing hull are disjoint and all hulls lie in
\(\overline B_R\), so this process must stop in at most the stated
number of steps. At termination every realization is contained in
\(K_I\); monotonicity and idempotence of \(H\) prove the formula.
In particular every strictly nested chain of genuine realizations
has bounded length, even if the entire fiber is infinite.

## Stress test: can the countable fiber now be declared finite?

No such inference follows from hull growth alone. Consider the closed
planar annulus \(1\le|x|\le2\). Take countably many disjoint, arbitrarily
short angular intervals. For each interval make a separate obstacle by
cutting a radial slit **of positive width** through the annulus inside
that interval, rounding the four corners within the same interval. Its
interior has a smooth boundary and connected exterior. Any two distinct
closures already cover the original annulus, hence their filled hull is
the entire disk of radius two. Each single-to-pair filled increment has
area at least \(\pi\), even though pairs with tiny windows have arbitrarily
small symmetric difference. These are a *geometric* stress test, not
obstacles asserted to scatter identically.

**Worked:** the volume cost bounds the number of genuine rivals needed
to describe the outermost envelope of the full class. **What failed:**
filling can add a large hidden chamber through the closure of a very
short window. The estimate gives neither a separation in symmetric
difference nor a bound on the number of incomparable obstacles inside
that envelope.
