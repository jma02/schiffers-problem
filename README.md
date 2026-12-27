# Schiffer’s problem for one incident plane wave

Send a single plane wave toward a sound-soft obstacle. Measure the amplitude and phase of the scattered far field in **every** observation direction. How many different obstacles could have produced that measurement?

| Start here | Main manuscript | Reading guide |
|---|---|---|
| **Can two obstacles give exactly the same data?** | [Planar counterexample](one_wave_pair.tex) · [6-page PDF](one_wave_pair.pdf) | [Construction and checks](counterexample/README.md) · [Illustrated walkthrough](counterexample/one_wave_walkthrough.tex) |
| **Can infinitely many obstacles give the same data?** | [Finite-list theorem](finite_list_short.tex) · [PDF](finite_list_short.pdf) | [Proof and bounds](finite-list/README.md) · [5-page walkthrough](finite-list/finite_list_walkthrough.tex) |

## How the two arguments fit together

Fix the wavenumber $k>0$ and incident direction $d$. Write $L(F)$ for the number of obstacles producing the full complex pattern $F$. Consider bounded obstacles with $C^2$ walls and connected exterior. The solid itself may have several pieces. The finite-list proof also covers one-sided $C^{1,\mathrm{Dini}}$ walls.

- **The finite-list theorem** gives $L(F)<\infty$ for every attainable pattern in every dimension $n\geq 2$. Some inclusion-minimal match $H$ satisfies $L(F)\le 2^{b(H)}$, where $b(H)$ counts bounded components of the nonzero fluid.
- **The counterexample attains that bound.** For every positive integer $q$, a prescribed planar wave admits a nonzero pattern $F_q$ with **exactly $2^q$ matches**. The least match has $q$ bounded chambers. The case $q=1$ gives exactly two.

The [six-page illustrated proof guide](counterexample/one_wave_sharpness.tex) explains both inequalities. Each outer wall encloses a shell whose boundary is already a zero of the field. Filling $j$ sites leaves $q-j$ bounded chambers. A final disk and a refit of the walls exclude every additional open match, even beyond the largest displayed obstacle.

**How much regularity is needed?** For these patterns the same count holds among compact obstacles equal to the closure of their interior, with connected complement and a classical solution continuous up to the wall. Dropping the closure requirement gives uncountably many compact matches but exactly the same $2^q$ interiors. See the [classification and checks](scratchpad/unconditional-round/358-exact-fibers.md).

**Which second directions work?** For the exact $2^q$ examples, [every other direction at the same frequency](counterexample/one_wave_separation.tex) distinguishes the list, including the opposite direction. Even with thin additions, two measurements determine the interior and both fields extended by zero. The [formal proof](verification/lean/ProblemOneSeparation.lean) classifies all compact matches between their least and greatest members. For arbitrary first patterns the finite-list theorem guarantees all but finitely many directions. The general problem for **two directions fixed in advance** remains open here.

**What if the first recording loses its calibration?** In two and three dimensions, [one wave with an unknown complex amplitude](finite-list/projective_column.tex) still leaves finitely many obstacle and amplitude pairs. The incident direction and wavenumber are fixed. The same factor multiplies every receiver value, so relative phase is retained. See the [proof audit and recent preprints](scratchpad/unconditional-round/362-projective-finiteness.md). This extension is a paper proof.

**What if the second angle is unknown?** For these exact lists, the full second recording identifies its direction and complex scale. With known unit amplitude and the original frequency, [three real readings](counterexample/one_wave_receivers.tex) give a sharp stability estimate for the angle and the candidate. The [Lean proof](verification/lean/ProblemOneSensors.lean) assumes the forward angular data on each fixed obstacle.

**What about an arbitrary first list?** In the plane, [a second wave of unknown direction and nonzero complex amplitude](finite-list/unlabelled_waves.tex) identifies the obstacle, direction and amplitude outside finitely many true directions. The second wavenumber can be any known positive number. Even a rival with a different direction is excluded. [Lean proves the inverse step](verification/lean/WaveUnlabelledGreen.lean) under explicit forward assumptions for individual obstacles.

**How big can the entire list be?** Let $h$ be the largest bounded chamber count among the inclusion-minimal matches, and $r$ the number of connected matches. If $r>0$, the [total count](finite-list/connected_total.tex) gives $L\le r2^{h+1-r}$. For $h=10$ and $r=6$ this gives 192 in place of 1,024. The [near-equality theorem](finite-list/connected_equality.tex) leaves just five possible totals above 176. [Lean proves both bounds](verification/lean/FinitePhysicalTotal.lean) for both wall classes.

**How many matches have at most two material components?** Let $h$ be the largest bounded chamber count among inclusion-minimal matches in the whole list. The [square bound](finite-list/two_component_square.tex) gives at most $\lfloor(h+2)^2/4\rfloor$ such matches. At $h=20$ this reduces the binomial estimate from 211 to 121. Several incomparable minimal matches are allowed. [Lean verifies the weighted square theorem](verification/lean/FinitePhysicalSquare.lean) for both wall classes. See the [other component cutoffs](finite-list/README.md#if-candidates-have-few-components) and the [verification record](scratchpad/unconditional-round/352-two-component-square.md).

For planar experiments, see the [enclosure](finite-list/one_wave_enclosure.tex), [bound from the fluid inside one circle](finite-list/fluid_cutoff.tex), [Robin test at the measured energy](finite-list/robin_cutoff.tex), [exceptional frequencies](finite-list/fluid_spectrum.tex), and [one extra real reading](finite-list/one_real_reading.tex).

## Machine-checked statements

The [finite-list proof](verification/lean/SchifferResults.lean) and [exact count](verification/lean/ProblemOneExact.lean) apply at every prescribed planar incidence. For example, at ten sites some pattern has exactly 1,024 matches. The [compact theorem](verification/lean/ProblemOneCompact.lean) also proves this for the observation map on its full domain of Dini solids with a solution.

The formalization constructs the fields for the examples and proves forward uniqueness. General forward existence for arbitrary obstacles is separate. The measurements are complex functions on the observation circle.

## Working with the papers

For the detailed statements see the [open planar pair](verification/lean/ProblemOne.lean), the [finite-list bound](verification/lean/FiniteClassical.lean), and the [adaptive second wave](verification/lean/WaveOpenObstacle.lean). Run `make check-lean` after the [Lean project setup](verification/lean/README.md#replay). Both manuscripts are research drafts. The particular numerical arrays have separate checks. The [verification record](verification/README.md) also covers the interval calculations. The [numerical experiments](numerics/README.md) illustrate what receivers measure and how the example behaves.

Open either main `.tex` file at the repository root in VS Code. With Make and pdfLaTeX, run `make` for the two papers, `make counterexample` or `make finite-list` for one, and `make walkthroughs` for the illustrated guides. PDFs are kept beside their sources.

Use `make -B` to rebuild even when the checked-in copies are current. Run `make check-links` to check local links in the tracked notes and papers with Python 3 and Git.

[Original problem](problem_setup.pdf) · [Detailed results index](scratchpad/results-index.md) · [Research notes](scratchpad/README.md) · [Schiffer_Ansh notes](Schiffer_Ansh/README.md) · [Research protocol](RESEARCH_PROTOCOL.md)
