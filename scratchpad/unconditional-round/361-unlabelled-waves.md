# 361. When the second wave has no direction or amplitude label

[Seven-page proof](../../finite-list/unlabelled_waves.tex) · [Lean endpoint](../../verification/lean/WaveUnlabelledGreen.lean) · [Prior exact-list result](360-unknown-direction.md)

## Verdict and quantifiers

The planar result has a conventional proof for nonempty bounded one-sided $C^2$ open sound-soft obstacles with connected exterior. The material may be disconnected. The analytic forward theory is an explicit input in the formal proof.

Fix **any** $k>0$. For any two distinct obstacles $D,E$ in this class, there are only finitely many **ordered pairs** of incident directions $(e,f)$ for which the full complex far fields $A_D(e)$ and $A_E(f)$ are proportional. The scale is an arbitrary complex number. Both columns are always nonzero. On one obstacle the only matches are the diagonal with scale one.

Apply this to every pair on the finite list of a calibrated first wave. The second frequency can be any known positive number. Off a finite set of *true* second bearings, a second full complex recording determines the obstacle, the second bearing, and its nonzero complex scale. A competitor can use any bearing, including an exceptional one. Every sufficiently small nonzero second turn works in the plane. The radius depends on the data and second frequency.

In higher dimensions a compact exceptional set has surface measure zero and empty interior. From each fixed starting direction, outside finitely many proper algebraic cones of tangent vectors, a great circle encounters it only finitely often. An open patch of unit tangents has a common punctured interval of good turns. This higher-dimensional result is on paper.

## Two separate arguments

1. Use projective coordinates for the columns of one obstacle. A zero column, two proportional columns, or an angular derivative in its own complex line would force a nonvanishing plane to vanish on the wall or would put a compact wall component in a hyperplane. The embedded real analytic circles for two obstacles cannot meet infinitely often without agreeing globally. In higher dimensions local coincidence is the zero set of a scalar analytic squared norm after solving for the competing angle in a coordinate chart.
2. A global reparametrization up to scale gives $F_D=F_EU$ with $U$ bounded and invertible on the angular $L^2$ space. The positive square root and normality compare the moduli of the far-field operators. The independent inclusion criterion on page three shows $D\subseteq E$ even for a one-sided factorization by a bounded $U$. Apply the inverse relation for equality.

The inclusion criterion uses the quadratic forms of $|F_D|$ and $|F_E|$ up to a multiplicative constant on a closed subspace of finite codimension. Green's formula and outgoing flux compare the modulus form with the squared interior $H^1$ norm of the incident Herglotz field, with finitely many constraints allowed. A ball of $D$ disjoint from $\overline E$ would let a field remain large on that ball and tend to zero on $E$ even after imposing the constraints. Apply Hahn–Banach to dual fundamental-solution potentials on the two sets, then combine approximations to one more independent plane than the number of constraints.

## Adversarial checks

- A disk at $J_0(kR)=0$ defeats a lower bound on all densities. The constant angular density scatters to zero but gives a nonzero incident field in the disk. We use a compact defect and keep the finite-dimensional loss. No inversion of an interior Dirichlet problem at resonance is needed.
- Knowing the closure of the operator range would lose essential information. The bounded change of variables gives a comparison of positive forms. In Lean the projective images instead give an estimate on integrals of squared pairings by local changes of angle.
- At a tangency, the inverse function theorem is applied to coordinates **on the competing curve**, without assuming transverse intersection. Compact injectivity excludes distant competing parameters. For the great-circle statement, infinitely many bad turns must first be reduced to a single recurring ordered pair.
- Disjointness of the two closed supports matters in the approximation argument. The exterior of a solid stays connected when a disjoint closed ball is removed in dimension at least two. The potentials glue on the whole overlap. Their singularities can be confined to their own supports.
- Separate reviews tested the normality sign, the finite-index step, loss at resonance, and continuation through tangencies. An independent derivation of the inclusion argument used compact perturbation of a coercive exterior boundary operator. The written proof uses a collar energy instead.

## What is machine checked

The theorem `Schiffer.Wave.open_unlabelled_of_green` derives the finite list from the first wave and proves the planar inverse implication. The assumptions are explicit and concern the direct problem on individual domains.

- [ColumnData](../../verification/lean/WaveProjectiveData.lean) supplies analytic columns with actual plane and differentiated-plane fields. A complex-linear readout evaluates their smooth representatives on the circle. It need only extend algebraically from smooth representatives. Evaluation is not continuous on all of $L^2$.
- [GramData](../../verification/lean/ProjectiveData.lean) gives the angular integral for the squared adjoint norm, including the normalization constant.
- [Green](../../verification/lean/ProjectiveGreen.lean) supplies compactness, the flux identity, the real upper estimate and the real lower estimate up to a compact error. Lean derives the modulus comparison with finite-dimensional losses on both sides. The paper also gives the all-density upper estimate.
- [Probes and Restriction](../../verification/lean/ProjectiveRunge.lean) provide restriction monotonicity, infinite rank on balls and the fundamental-solution representation of dual observations. The proof derives the simultaneous approximation and handles any finite number of constraints.

One common output space for volume restrictions is the space of square-integrable triples on the plane. Extend the field and both components of its gradient separately by zero. The range of the full $H^1(D)$ embedding is closed, so the compact defect may be extended by orthogonal projection. The dual angular representative uses reflection and the fundamental-solution constant on smooth densities. Elsewhere a nonzero fallback function suffices for the implication that a vanishing representative gives the zero functional. The exterior potentials need a continuous extension only near infinity, obtainable by cutoff.

The construction of all these direct inputs on general walls remains outside this formalization. The result does not require an assumed comparison of two obstacles or an assumed separation of their columns.

A clean Lean 4.24.0 rebuild, dependency audit and kernel replay of commit `d4eb3fb` passed for 7,413 declarations in 418 registered modules. The audit found only `propext`, `Classical.choice` and `Quot.sound`. The checked snapshot, including the manifest, matched the index byte for byte.

## Limits and related notes

Exact repetition of an ambiguous first wave is still ambiguous. The proof does not choose a universally good second angle in advance, treat a first wave whose direction is also missing, or give a numerical bound on the size of the exceptional set. For the constructed lists the sharper exceptional set at the original frequency consists of just the initial direction.

Compare [the earlier fixed-direction projective problem](48-projective-data.md), [range obstructions](21-global-column-range.md), [receiver arguments](333-receiver.md), and [the special exact-list theorem](360-unknown-direction.md). The quantifiers differ. No claim of literature priority is made.
