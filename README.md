# Schiffer’s problem for one incident plane wave

Send a single plane wave toward a sound-soft obstacle. Measure the amplitude and phase of the scattered far field in **every** observation direction. How many different obstacles could have produced that measurement?

| Start here | Main manuscript | Reading guide |
|---|---|---|
| **Can two obstacles give exactly the same data?** | [Planar counterexample](one_wave_pair.tex) · [6-page PDF](one_wave_pair.pdf) | [Construction and checks](counterexample/README.md) · [Illustrated walkthrough](counterexample/one_wave_walkthrough.tex) |
| **Can infinitely many obstacles give the same data?** | [Finite-list theorem](finite_list_short.tex) · [PDF](finite_list_short.pdf) | [Proof and bounds](finite-list/README.md) · [5-page walkthrough](finite-list/finite_list_walkthrough.tex) |

## How the two arguments fit together

Fix the wavenumber $k>0$ and incident direction $d$. Write $L(F)$ for the number of obstacles producing the full complex pattern $F$. Consider bounded obstacles with $C^2$ walls and connected exterior. The solid itself may have several pieces. The finite-list proof also covers one-sided $C^{1,\mathrm{Dini}}$ walls.

- **The counterexample** starts with two nested planar obstacles. The field for the smaller obstacle already vanishes along a second, enclosing curve. Filling the gap up to that curve leaves the exterior field unchanged. With $q$ sites the [simultaneous construction](verification/lean/ProblemOneMany.lean) gives a nonzero pattern $F_q$ with $L(F_q)\geq 2^q$.
- **The finite-list theorem** gives $L(F)<\infty$ for every attainable pattern in every dimension $n\geq 2$, with no common size bound. One candidate must have at least $\lceil\log_2 L(F)\rceil$ bounded chambers in its field.

The [extra-wall theorem](verification/lean/ProblemOne.lean) connects the proofs. Start at a point in the gap where the field is nonzero. Every path to infinity crosses the outer zero curve, so the point lies in a bounded chamber. The [exact-count draft](counterexample/one_wave_exact_count.tex) uses $q$ independent choices of wall to produce exactly $2^q$ candidates for any positive integer $q$.

**Which matches have been classified?** The [three-page walkthrough](counterexample/one_wave_containment.tex) and [Lean theorem](verification/lean/ProblemOneMany.lean) show that exactly $2^j$ matches fit inside a constructed obstacle with $j$ sites enlarged. Any additional match must extend outside the largest constructed choice. Filling a site removes exactly one bounded chamber. The [verification record](scratchpad/unconditional-round/356-contained-matches.md) gives the remaining condition for the full count.

Once the first pattern is known, all but finitely many second directions distinguish its entire list. The exceptional directions can depend on that pattern. The general problem for **two directions fixed in advance** remains open here.

**How big can the entire list be?** Let $h$ be the largest bounded chamber count among the inclusion-minimal matches, and $r$ the number of connected matches. If $r>0$, the [total count](finite-list/connected_total.tex) gives $L\le r2^{h+1-r}$. For $h=10$ and $r=6$ this gives 192 in place of 1,024. The [near-equality theorem](finite-list/connected_equality.tex) leaves just five possible totals above 176. [Lean proves both bounds](verification/lean/FinitePhysicalTotal.lean) for both wall classes.

**How many matches have at most two material components?** Let $h$ be the largest bounded chamber count among inclusion-minimal matches in the whole list. The [square bound](finite-list/two_component_square.tex) gives at most $\lfloor(h+2)^2/4\rfloor$ such matches. At $h=20$ this reduces the binomial estimate from 211 to 121. Several incomparable minimal matches are allowed. [Lean verifies the weighted square theorem](verification/lean/FinitePhysicalSquare.lean) for both wall classes. See the [other component cutoffs](finite-list/README.md#if-candidates-have-few-components) and the [verification record](scratchpad/unconditional-round/352-two-component-square.md).

For planar experiments, see the [enclosure](finite-list/one_wave_enclosure.tex), [bound from the fluid inside one circle](finite-list/fluid_cutoff.tex), [Robin test at the measured energy](finite-list/robin_cutoff.tex), [exceptional frequencies](finite-list/fluid_spectrum.tex), and [one extra real reading](finite-list/one_real_reading.tex).

## Machine-checked statements

For every prescribed planar wave, the far-field map has [finite fibers](verification/lean/SchifferResults.lean) of [unbounded size](verification/lean/ProblemOneMany.lean). The observation is a function on the unit circle. Fixing $k$ and $d$, each pattern has a finite list, but no single integer bounds all the lists. For example, at ten sites one pattern has at least 1,024 matches. The pattern can change with the number of sites.

The map is defined on obstacles admitting the specified classical scattering solution. Lean constructs one field that works for every subset of sites and proves forward uniqueness. A general existence theorem for every possible obstacle is outside this formalization. See the [verification record for many sites](scratchpad/unconditional-round/355-many-sites.md).

## Working with the papers

For the detailed statements see the [open planar pair](verification/lean/ProblemOne.lean), the [finite-list bound](verification/lean/FiniteClassical.lean), and the [adaptive second wave](verification/lean/WaveOpenObstacle.lean). Run `make check-lean` after the [Lean project setup](verification/lean/README.md#replay). Both manuscripts are research drafts. The extensions to exact counts and particular numerical arrays require separate arguments. The [verification record](verification/README.md) also covers the interval calculations. The [numerical experiments](numerics/README.md) illustrate what receivers measure and how the example behaves.

Open either main `.tex` file at the repository root in VS Code. With Make and pdfLaTeX, run `make` for the two papers, `make counterexample` or `make finite-list` for one, and `make walkthroughs` for the illustrated guides. PDFs are kept beside their sources.

Use `make -B` to rebuild even when the checked-in copies are current. Run `make check-links` to check local links in the tracked notes and papers with Python 3 and Git.

[Original problem](problem_setup.pdf) · [Detailed results index](scratchpad/results-index.md) · [Research notes](scratchpad/README.md) · [Schiffer_Ansh notes](Schiffer_Ansh/README.md) · [Research protocol](RESEARCH_PROTOCOL.md)
