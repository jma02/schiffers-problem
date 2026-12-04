# Full one-wave uniqueness near a frequency above the eighth eigenvalue

The subsequent [exterior certificate](near-disk-exterior.md) proves full uniqueness at the center for every direction in the explicit radial class. The independent argument below explains what persists using only the measured boundary signs and the discrete-frequency theorem.

Let \(D\) be *any fixed* planar \(C^2\) solid given by a radial graph in the class (2) of the [fourteen-sign certificate](winding-example.md). This includes that note's explicit convex obstacle without any Euclidean symmetry. Set \(k_*=129/20\). A competitor can have arbitrarily many smooth material components and must have connected exterior.

**Result.** For each prescribed incident direction \(d\) there is \(\eta(D,d)>0\) such that every wavenumber
\[
                   0<|k-k_*|<\eta(D,d)
\]
identifies \(D\) against every admissible sound-soft competitor from that one traveling plane. One can take the interval so that \(\lambda_8(D)<k^2<\lambda_9(D)\) throughout. At the center \(k=k_*\), uniqueness holds for all directions outside a finite set, and every direction excludes every properly contained competitor. This statement does not give a numerical width or resolve the center for a prescribed member of that finite set.

To see the persistence for a fixed \(D,d\), choose one point of strict measured conormal sign in each of the fourteen ordered wall arcs at \(k_*\). The certificate gives strict alternation in one and the same real projection of the physical conormal. The points and the projection can now be held fixed. Exterior scattering depends continuously on positive \(k\) in the uniform conormal norm on a fixed \(C^2\) wall. For instance, a combined layer representation gives continuous local dependence of the solution in exterior norms, and local Dirichlet boundary estimates with zero total-field trace give continuous first derivatives up to the fixed wall. All fourteen strict signs therefore persist on some open interval of \(k_*\). The two strict eigenvalue inequalities persist too. By the [boundary count](winding-test.md), a properly contained rival on this interval would require \(\lambda_9(D)<k^2\), a contradiction. This argument includes rivals that touch the wall.

For the same fixed \(D,d\), the [exterior-frequency theorem](../scratchpad/fixed-obstacle-discrete-wall-frequencies.md) leaves only finitely many wavenumbers in a compact neighborhood of \(k_*\) at which a rival can extend outside \(D\). Shrink the interval until it avoids those finitely many points other than \(k_*\). This proves full uniqueness throughout the punctured interval without varying the incident direction. At \(k_*\) itself, the [fixed-frequency angular theorem](../scratchpad/soft-angular-exceptional-rivals.md) leaves at most finitely many directions with a protruding rival; the fourteen-sign exclusion there already holds for every direction.

**What worked.** The measured signs have strict margins, so the exclusion of contained competitors lasts over an interval. Discreteness of the remaining exterior exceptions then gives full uniqueness on both sides of the specified frequency, however many competitors are allowed. **What remains.** An independent exclusion of protruding rivals at the exact center would remove the puncture for every prescribed direction.
