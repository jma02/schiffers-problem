# One identifying direction on a prescribed cone

Fix an arbitrary bounded sound-soft obstacle \(D\) with compact \(C^2\) boundary and connected exterior in \(\mathbb R^n\), and fix \(k>0\). Choose orthonormal vectors \(e_1,e_2\), a vector \(q\) perpendicular to both, and \(h>0\) with \(|q|^2+h^2=1\). Restrict the available incident directions to
\[
       d(t)=q+h(e_1\cos t+e_2\sin t).
\]
Every open arc contains a direction at which the far field of one plane wave identifies \(D\) against every admissible sound-soft competitor. More precisely, the exceptional angles belong to a countable union of compact sets of zero logarithmic capacity. Only finitely many angles on this circle can have any competitor that protrudes outside \(D\). In three dimensions this applies to every azimuth scan at a fixed angle strictly between zero and \(\pi\) to a prescribed axis. Neither object need have a rotational symmetry.

## Why the angular proof survives a tilted scan

John already proves the directional conclusion for general real algebraic incidence curves, even on some thinner sets of possible directions. His proof applies to buried and protruding competitors. The calculation here gives an independent short specialization for circular scans and explains the dependence on cone angle. [John's algebraic-curve theorem](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/thin-algebraic-incidence-sets.md)

The [proof for great circles](../scratchpad/soft-angular-exceptional-rivals.md) uses an analytic parameter for the incident wave, a continuation to a far ray, and a compactness argument for possible rival boundaries. We verify the change in the analytic parameter explicitly. Choose the far ray in direction \(e=d(0)\). With \(b=d\cdot e\), the two complex directions over \(b\) are
\[
 d_\pm(b)=q+\frac{b-|q|^2}{h} e_1
              \ \pm\frac{\sqrt{h^4-(b-|q|^2)^2}}{h}e_2.
\]
They have Euclidean complex norm at most \(C_h(1+|b|)\). The branch values are \(1\) and \(1-2h^2\), and both sheets at \(b=1\) are the actual direction \(e\). The global angular parameter is still \(w=e^{it}\in\mathbb C^*\). Products of the outgoing fields over the two sheets, and separately of their reflected incoming partners, are entire in \(b\). This follows at the two branch values by cancellation of the odd powers of the local square root. The direction curve is real on the unit parameter circle, so reflection gives the incoming partner used in the original argument.

Along the complexified far path \(x(r)=re+O(r^{-1})\), the normalized incident term on each sheet is
\[
       \exp\{ikr(b-1)+O(C_h(1+|b|)/|r|)\}.
\]
The outgoing correction is \(O(|r|^{-(n-1)/2})\exp[C_h(1+|b|)]\) by the same fixed compact boundary representation. Reflection gives the sign-reversed estimate for the incoming term. At \(b=1\) the normalized outgoing term tends to one. Consequently the entire-function zero count, the bound on common angular roots in the complex far strip, and the continuation of their inverse moments in §1 of the cited proof have exactly the same hypotheses. On compact spatial subpaths the growth in \(|w|+|w|^{-1}\) is also unchanged, since \(d(w)\) is affine in \(w,w^{-1}\). This proves the same finite-exception statement for a wall patch outside the all-angle zero set on every continued spatial ball.

The other ingredients of §§2–7 are unchanged for the following reasons. The all-angle zero set has empty interior. A bounded component of its exterior complement would support infinitely many independent Dirichlet modes from distinct directions of this very circle. Travel to infinity distinguishes any finite collection of these incident exponentials. Thus the physical complement needed for the finite protrusion argument is connected. For a buried rival, the compact graph classes, signed witness balls and upper envelopes depend on the walls alone. Angular interpolation uses the parameter \(w\) on the unit circle as before. A positive-capacity exceptional subset inside one such class would therefore give a single distinct envelope producing equal data for infinitely many distinct incident directions, contrary to the finite-dimensional Dirichlet eigenspace of a discrepancy region. This proves the asserted exceptional-set bounds. All constants in the analytic step may depend on \(h\).

## A common choice before seeing the data

For a prescribed finite or countable set of possible true templates and positive frequencies, take the union of their compact polar exceptional sets on this same circle. Each compact set has empty interior. Starting inside any proposed arc, successively choose nested closed subarcs of positive length, disjoint from the next compact set, with diameters tending to zero. Their common direction identifies every listed truth, against arbitrary rivals and at each listed frequency. Translations of the truths are covered by translating both members of a purported equal-data pair. The construction gives existence with exact mathematical data. It does not give a finite procedure for choosing the angle from unknown shapes.

**What worked.** Taking the far ray to be an actual member of the available scan keeps the normalization at a real incident direction, even on a very narrow cone. **Limit.** At \(h=0\) the entire scan collapses to a single prescribed direction. None of the estimates supplies a uniform bound as \(h\) tends to zero. This argument cannot remove an exceptional angle by narrowing a cone around it.
