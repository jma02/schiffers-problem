# Counting one-wave matches, with and without a radius bound

## A. Verdict

**The binomial count and its correction for shared components are proved in Lean.** The new planar bounds and the single-reading experiment are paper arguments. The frequency calculation also has a checked finite selection lemma. No part of these arguments requires uniqueness for two prescribed incident directions.

## B. Setting and statements

Fix $n\ge2$, $k>0$, a unit incident direction and the entire complex far field of a traveling plane wave. The nonempty list $\mathcal F$ consists of sound-soft compact solids equal to the closure of their interiors, with one-sided $C^{1,\mathrm{Dini}}$ walls and connected exterior. Let $c(D)$ count connected material components and $b(D)$ the bounded connected components of the nonzero set of the exterior total field. The same component results hold for the original open $C^2$ class, taking minima within that class.

For a nonempty subfamily $\mathcal A$, maximize $b(H)$ over inclusion-minimal members of $\mathcal F$ contained in at least one member of $\mathcal A$. Write $h$ for that maximum. Let $L_s$ count members of $\mathcal A$ with $c(D)\le s$, and $B(h,s)=\sum_{i=0}^s\binom hi$. For every integer $s\ge1$,

$$
L_s\le B(h,s),\qquad
L_s\le B(h,s)-\binom{\max(0,h+1-g)}s
$$

if each counted member has at least one of $g\ge1$ specified pieces as a whole component. Some $K\in\mathcal A$ supplies a cover of the entire subfamily of size at most $1+b(K)$. No least element is required. The [proof of the component count](../../finite-list/component_cover.tex) gives a small example and the extremal abstract family.

In the plane suppose only that one reference match fits in $B_R(o)$, and put $A=\max(1,kR)$. For $p\ge1$ distinct incident directions at the same $k$, let $L_p$ now count all simultaneous matches and $L_{p,s}$ those with at most $s$ components. The [enclosure proof](../../finite-list/one_wave_enclosure.tex) gives

$$
 k\sup_{x\in H}|x-o|\le CA^2\quad(H\text{ any match}),\qquad
 p\log_2 L_p\le CA^4,\qquad
 L_{p,s}\le CA^2 B(\lfloor CA^4/p\rfloor,s-1).
$$

The constants are absolute. In particular $L_{1,2}=O(A^6)$, and $L_{1,s}=O_s(A^{4s-2})$. These improve the [earlier estimates](348-native.md). For one direction, the area hidden from the unbounded nonzero chamber also satisfies $k^2|H_F|\le CA^4$.

Fix the reference over $K\le k\le2K$, $B=KR\ge1$. The [frequency proof](../../finite-list/one_wave_frequency.tex) gives a set of at most $144B^2$ frequencies chosen from a single auxiliary Dirichlet spectrum. Simultaneously for every integer $N\ge C_0B$, every $k$ at distance greater than $64K(CB/N)^N$ from that set, and every choice of directions, the two bounds on radius and logarithm improve to $C_1N$ and $C_1N^2$. In particular one can use $N=O_\gamma(B)$ outside intervals of half-width $64K e^{-\gamma B}$ for any fixed $\gamma>0$. This is a theorem about separate single-frequency experiments, with the same reference geometry.

The [single real reading](../../finite-list/one_real_reading.tex) uses open $C^2$ obstacles in any dimension $n\ge2$. A fixed one-parameter source, receiver and phase schedule distinguishes the entire first list for every sufficiently small positive parameter. Either a phased real quadrature or a coherent intensity with the first wave as reference suffices. Selecting one working parameter can depend on the first list.

## C. Proof map

1. An accessible wall split fixes one component on the owner side. If its common exterior stalls, use **the same** replacement inside that component for every owner. Newly created pieces are common to the whole branch. Track components which can still differ, reserving a whole cover component until the first cover hit. Pascal's identity gives the subtraction. Following only the fluid branches gives a cover without any replacement.
2. The angular tail estimates in [the earlier native-field paper](../../finite-list/one_wave_native.tex) produce two integers $m,M$ from exact coefficients, with $m\le M\le CA^2$. The relative estimate is needed on the smaller circle. Ansh Desai's [parabolic-coordinate argument](../../Schiffer_Ansh/two_waves/linear-one-wave-enclosure.md) supplies the key enclosure step. The proof here uses a compact source made from a continuation of the measured field. Its nonisolated zeros and all matching walls lie inside a scaled disk of radius $Cm$.
3. On an inward ray followed by a circle of radius comparable to $\sqrt M$, count real trace zeros with order, adapting the [connected-count estimate](239-quadratic-connected.md). At a first hit of order $q$ there are at most $2q$ whole component choices. Common access along the prefix is essential. A candidate missing the entire walk can be truncated to a one-wave match inside the circle. The truncated family gives the rest of a cover of size $O(M)$.
4. Group by a fixed whole component **before** drawing the comparison trees. The remaining active budget is at most $s-1$. Each strict exposure supports $p$ independent complex Dirichlet restrictions by continuation to infinity and separation of the incident waves on a ray. This uses the [simultaneous comparison argument](../../Schiffer_Ansh/two_waves/two-phases-confine-the-whole-list.md). The depth is $O(m^2/p)$.
5. A failed tail test at $N$ forces a large norm on an inner annulus. Cutting the total field off at scaled radius $2N$ gives a unit Dirichlet trial with residual at most $(CB/N)^N$ and exponentially small mass outside scaled radius $2kR$. A single larger disk accommodates all these trials. Spatial localization and a Fourier projection give a total spectral weight of at most $36B^2$. Each failed test requires at least $1/4$ of the weight on its energy interval. Marking successive threshold crossings hits every such interval. Compare the [earlier fixed-radius argument](340-guard-spectrum.md).
6. The single-reading proof uses analyticity, the finite set of directions of agreement for a fixed pair and a polynomial path dense on a torus. A nonzero difference cannot vanish identically on that path. Finiteness permits one small-parameter interval for every pair. Related proposals are in the [scalar experiment notes](../../Schiffer_Ansh/scratchpad/one-column-one-extra-scalar.md).

## D. Verification record

The [comparison](../../verification/lean/FiniteComparison.lean), [codes](../../verification/lean/FiniteComponentCodes.lean), [cover](../../verification/lean/FiniteComponentCover.lean) and [open-class transfer](../../verification/lean/FiniteComponentOpen.lean) use actual classical exterior solutions with uniform far-field expansion. General forward existence for all possible obstacles is outside these statements. The [interval selection file](../../verification/lean/FiniteFrequencyWindows.lean) assumes the spectral weight hypotheses in its application. The clean `make check-lean` run for these changes replayed 4,421 declarations across 198 modules. Dependencies of safe declarations were `propext`, `Classical.choice` and `Quot.sound`.

Separate proof attempts and adversarial readings checked the component replacement, membership recurrence, minimal-witness quantifiers, continuation in parabolic coordinates, first contact and truncation, antipodal and arbitrarily close directions, and the real versus complex measurement. The frequency checks covered the annulus normalization, derivative estimates, varying operator domains, projected mass at a multiple eigenvalue and both band endpoints. These checks support the paper proofs. They do not constitute formal verification of the analytic estimates.

## E. Failures and controls

- Counting all components after a replacement fails when the replacement disconnects. Only components which can still distinguish two members are charged.
- A candidate containing a specified set need not have it as a whole component. The abstract equality example tests membership in whole pieces. It does not produce physical obstacles.
- Agreement from infinity need not hold in a bounded common-fluid pocket. The first-hit argument uses just the fluid prefix. Truncation can lose the other $p-1$ data, so it is used only for the cover.
- A large cutoff or a nearby auxiliary eigenvalue is a necessary condition for certain large lists. Neither constructs a rival. The finite angular support obstruction already appears in the [multipole note](../../Schiffer_Ansh/scratchpad/single-plane-finite-multipole-obstruction.md).
- Fixed observation at the reciprocal direction of the first incidence ties the entire list by reciprocity. The moving receiver and phase avoid relying on a single fixed row. A sufficiently late index in the schedule need not have good noise tolerance.

## F. Consequences and attribution

The main additional conclusions here are the cover correction, the short cover in the plane, and the simultaneous frequency localization. The quartic estimate relies on the enclosure argument credited above. No priority claim is made. The [packing construction](346-packing.md) gives a quadratic lower growth rate for the logarithm when all counted candidates are required to fit in the disk.

## G. Remaining uncertainty

Only one reference is bounded in the quartic upper estimate. Closing the gap to the quadratic growth rate requires more control on the angular tail or a way to bound hidden area without the whole enclosing disk. The two-prescribed-direction question remains separate. The consequences of proposed simultaneous-incidence counterexamples in the scalar note are explicitly conditional.

## H. Next tests

Try to charge several chambers at a crossing where a third candidate has no material. For the frequency theorem, test whether concentration can be transferred to the actual fluid inside the reference disk, uniformly even when gaps between components shrink. Both questions involve information discarded by the first counting proof.

The [crossing and profile argument](350-component-profiles.md) and [two reference-fluid estimates](351-fluid-bounds.md) address these questions. The latter distinguishes the spectral counting domain from the placement of the exceptional centers.
