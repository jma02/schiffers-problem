# Reading the Lean proofs

## Start with the main theorems

| Question | Lean statement |
|---|---|
| Does one wave always determine the obstacle? | [`Schiffer.problem_one`](ProblemOne.lean) gives two distinct bounded open $C^2$ obstacles with the same nonzero full complex observation for every prescribed incident wave in the plane. |
| Is there a uniform list bound for a fixed incident wave? | [`Schiffer.problem_one_many`](ProblemOneMany.lean) gives $2^q$ matching open obstacles for every $q\ge1$ in the plane. [`Schiffer.Incidence.unbounded_fibers`](ProblemOneMany.lean) proves unboundedness for the map to functions on the circle. |
| Can the chamber bound be attained? | [Schiffer.problem_one_exact](ProblemOneExact.lean) realizes exactly $2^q$ matches and $q$ bounded chambers at the least match. [Schiffer.problem_one_compact](ProblemOneCompact.lean) includes rough competitors. |
| What separates those exact lists? | [Schiffer.problem_one_separation](ProblemOneSeparation.lean) shows that every new direction at the same frequency separates the regular closed members. [JointInterval](OneWaveJointInterval.lean) describes all compact matches. |
| How many obstacles can there be? | [`Schiffer.Wave.classical_list`](FiniteClassical.lean) gives Theorem 1 of the finite-list paper, including both chamber bounds, for one-sided $C^{1,\mathrm{Dini}}$ graph walls in all dimensions $N\ge 2$. |
| What links the two proofs? | [`OneWave.Open.extra_wall`](ProblemOne.lean) locates the outer zero curve in the smaller obstacle's fluid and a bounded nonzero chamber between the two central walls. |
| What can a second wave determine? | [`Schiffer.Wave.open_two_waves` and `open_adaptive`](WaveOpenObstacle.lean) put the finite exception set and the arbitrarily small change of direction in the original open-obstacle class. |

[SchifferResults.lean](SchifferResults.lean) states the result in terms of the forward map. For every positive wave number and unit direction in the plane, the map is **finite-to-one and fails to be injective**. The choice of a separating second direction is allowed to depend on the first observation.

[WaveMeasurement.lean](WaveMeasurement.lean) defines the map. Its domain at each incidence consists of the solids admitting a classical solution with the [uniform inverse-radius error](WaveExpansion.lean). The output is a function on the unit sphere. `Incidence.farField_eq` shows that any solution gives exactly that output. For the second measurement, injectivity is asserted on those members of the first list which admit a solution for that measurement. Existence is proved for both members of the constructed pair. General forward existence for arbitrary solids is a separate question in Lean.

### One wave with unknown amplitude and phase

One nonzero complex number multiplies every receiver value. [GainCalibration](GainCalibration.lean) proves that matching all ratios to a nonzero receiver determines the required multiplier for each candidate. [Schiffer.Incidence.ratios_finite_iff](GainMeasurement.lean) uses the calibrated finite-list theorem to reduce finiteness for the ratios to finiteness of the possible multipliers. [GainFlux](GainFlux.lean) gives the one- and two-point bounds when the phase or magnitude is known, given the flux equation.

The [paper](../../finite-list/projective_column.tex) treats the case in which both are unknown in dimensions two and three. Lean verifies [kernel and deficit bounds](GainDeficit.lean), [the identity along a wall](GainWall.lean), [the crossing estimate](GainTangent.lean) and [the contradiction along outward rays](GainRays.lean) under their stated hypotheses. The [verification record](../../scratchpad/unconditional-round/362-projective-finiteness.md) describes the analytic steps still required for a complete Lean proof.

### Unknown second direction

[Schiffer.problem_one_unknown_source](ProblemOneSource.lean) identifies the second direction and complex scale from a full recording for the exact lists. [Schiffer.problem_one_sensors](ProblemOneSensors.lean) gives a sharp three-reading stability estimate at unit amplitude. It assumes [AngularData](OneWaveSensorData.lean) for every listed solid. That hypothesis supplies forward fields on each fixed boundary as the angle varies, the response to the differentiated plane, and regularity of the angular traces. The inference of pairwise independent tangents and the lower estimate are proved. [Two readings cannot achieve that estimate](ReceiverTorus.lean) for any pair of closed smooth response curves with a shared value.

For **any** planar first list, [Schiffer.Wave.open_unlabelled_of_green](WaveUnlabelledGreen.lean) proves uniqueness of the obstacle, bearing and nonzero complex gain outside a finite set of second bearings. The other bearing is unrestricted. [ColumnData](WaveProjectiveData.lean), [GramData](ProjectiveData.lean), [Green](ProjectiveGreen.lean), and [Probes and Restriction](ProjectiveRunge.lean) specify the single-obstacle and ball inputs. They include the direct field theory, flux identity, energy estimates with compact error and dual source representation. The proof derives analytic continuation of the column lines, comparison of operator moduli, approximation on disjoint sets and inclusion of the solids. See [the seven-page argument](../../finite-list/unlabelled_waves.tex) and [verification scope](../../scratchpad/unconditional-round/361-unlabelled-waves.md).

## What counts as a solution?

A [classical field](WaveClassical.lean) is twice continuously differentiable in the exterior and continuous up to the boundary. The total field $u$ solves $\Delta u+k^2u=0$ there and vanishes on the boundary. For $k>0$ and $\|d\|=1$, the scattered field $w=u-e^{ikx\cdot d}$ satisfies

$$
r^{(N-1)/2}(\partial_r w-ikw)\to 0,
\qquad r^{(N-1)/2} e^{-ikr}w(r\theta)=F(\theta)+O(1/r)
$$

uniformly in the observation direction $\theta$. Values inside the material are arbitrary in this definition. The [internal representation](Scattering.lean) uses the zero extension. `ClassicalField.extend` verifies that change, `ClassicalField.unique` gives uniqueness in the exterior, and `classicalList_eq` identifies the candidate sets. [OpenObstacle](WaveOpenObstacle.lean) uses a strict sublevel set in a regular $C^2$ wall chart. Its regularity proof shows that distinct open obstacles give distinct closures.

The proof derives decay by using a sufficiently distant sphere to bound the pattern. It also proves interior analyticity. For a Helmholtz solution on $G$, the [lift](WaveHarmonicLift.lean) $e^{k\langle d,y\rangle}u(x)$ is harmonic on $G\times\mathbb R^N$. Multiply it by a [cutoff](WaveNewtonGreen.lean) equal to one near the chosen point. The Laplacian of the product is supported away from that point. A [regularized Newtonian kernel](WaveNewtonKernel.lean) and Green's identity [represent the lift](WaveHarmonicAnalytic.lean) locally by an [analytic potential](WaveNewtonAnalytic.lean). Restricting to $y=0$ recovers the original field.

## Finite list

For the full asymptotic expansion, [`Schiffer.Wave.measured_list`](WaveMeasurement.lean) gives both witness bounds. Given one solution satisfying this expansion, Rellich makes every matching solution equal to it near infinity. Thus all candidates inherit the same remainder estimate. `measured_eq_graph` proves equality of the two lists for attained patterns, preserving inclusion-minimality.

The underlying theorem is [`Schiffer.Wave.one_wave_graph`](FinitePaper.lean). It takes a wave with a fixed pattern and the dimension condition $N\ge2$. The companion theorem `Wave.graph_list` gives the full [ListResult](FiniteList.lean). The proof derives the required scattering and boundary estimates in Lean. Writing $F$ for the candidate family, $b(H)$ for the number of bounded connected components of the nonzero set of the field of $H$, and $F_c$ for candidates with connected material, this gives

- $F$ is finite and there is a common finite $m$ with $b(H)\le m$ on $F$.
- $|F|\le 2^m$ and $|F_c|\le m+1$.
- If $F$ is nonempty, some inclusion-minimal $H\in F$ satisfies $|F|\le 2^{b(H)}$.
- If $F_c$ is nonempty, some $J\in F_c$ satisfies $|F_c|\le b(J)+1$.

An inclusion-minimal candidate has no strictly smaller candidate contained in it. The proof does not require a smallest member of the whole list.

### Counting by material components

[FiniteComponentCodes.lean](FiniteComponentCodes.lean) proves `Wave.classical_component_list`. One minimal match $H$ supplies a common $h=b(H)$ for all cutoffs $s$. At most $B(h,s)=\sum_{j=0}^s\binom hj$ candidates have at most $s$ material components. `Wave.classical_component_subfamilies` also treats any chosen nonempty subfamily. The witness is minimal in the whole list and lies below some member of that subfamily.

[FiniteComponentCover.lean](FiniteComponentCover.lean) proves `Wave.classical_component_cover` and `Wave.classical_covered_counts`. A cover consists of $g$ pieces such that every candidate under consideration has one of those pieces as an entire material component. This saves $\binom{\max(0,h+1-g)}s$ from the previous bound. The proof tracks components that can still differ after a replacement, since a replacement can create several pieces shared by an entire branch.

[FiniteComponentOpen.lean](FiniteComponentOpen.lean) proves `Wave.open_component_list`, `Wave.open_component_cover` and `Wave.open_covered_counts` for bounded open $C^2$ obstacles. It checks that taking closures preserves whole components. The minimal witness belongs to the open list itself.

[FiniteFrequencyWindows.lean](FiniteFrequencyWindows.lean) proves `Frequency.interval_selection` for finite positive measures and `Frequency.simultaneous_centers` for spectral weights satisfying the stated inequalities. This verifies the selection argument in the [frequency note](../../finite-list/one_wave_frequency.tex). Its residual and spectral mass estimates and the [planar enclosure](../../finite-list/one_wave_enclosure.tex) are paper proofs.

[FiniteReferenceCover.lean](FiniteReferenceCover.lean) proves `Wave.classical_reference_cover_on` and `Wave.open_reference_cover_on`. Given any chosen match $M$ in a subfamily, at most $b(M)$ whole components cover all members extending outside $M$. The labels come from that same subfamily and each has a point outside $M$.

[FiniteLocalCover.lean](FiniteLocalCover.lean) proves `Wave.classical_local_reference_cover_on` and `Wave.open_local_reference_cover_on`. If all members of that subfamily lie inside a match $W$, its reference cover can be chosen with $g+b(W)\le b(M)$ labels and reserved chambers together. The declaration `Wave.classical_local_reference_cover_fields` permits choices of the fields fixed in advance.

[FiniteUpperInsert.lean](FiniteUpperInsert.lean) and [FiniteUpperCount.lean](FiniteUpperCount.lean) count the members containing a fixed match $M$. The declarations `Wave.classical_upper_counts` and `Wave.open_upper_counts` give a simultaneous bound $(a+1)B(b,s-1)$ at every cutoff $s\ge1$, with $a+b\le b(M)$. The theorems `classical_upper_two` and `open_upper_two` give $\lfloor(b(M)+2)^2/4\rfloor$. These are physical statements in the same solution classes.

### The total list and the sizes near its upper bound

For every nonempty list, [`Wave.classical_total` and `Wave.open_total`](FinitePhysicalTotal.lean) select an inclusion-minimal obstacle that attains the largest chamber count $h$ among all minima. The open version counts open obstacles and identifies their actual open components. The result includes the unrestricted binary count, all binomial cutoffs, the weighted square and the [connected-count comparison](../../finite-list/connected_total.tex). When $r\ge1$ matches are connected the total satisfies $L\le r2^{h+1-r}$.

Write $k=h+1-r$. For $r\ge2$ and $2L>(2r-1)2^k$, [`TopProfile`](FiniteTopProfile.lean) gives a unique matching whole component in every member and bounds the number with exactly $j+1$ components by $r\binom{k}{j}$. It gives equality in every layer when $L=r2^k$. For $k\ge1$ it proves $2L=(2r-1)2^k+2^{a+1}$ for some $0\le a<k$.

- [Full enclosures](FiniteCompleteHull.lean) retain all smaller matches. [Individual attachments](FiniteTotalAttachments.lean) use the physical two-piece graph. The [smooth step](FiniteTotalSmooth.lean) projects a candidate to its required carrier.
- [Hidden connected rivals](FiniteTotalHidden.lean) either permit deletion of the common component or cost one chamber apiece. [Owner groups](FiniteTotalGroups.lean), [ordinary counts](FiniteTotalArithmetic.lean) and [deficits](FiniteGapArithmetic.lean) enter the [induction](FiniteTotalCount.lean).
- [Layer counts](FiniteBooleanRank.lean) use injective subset codes. [Joint realization](FiniteRosterRealization.lean) shows that every disjoint choice occurs. The [count by connected component](FiniteRosterCounts.lean), [independent-set sizes](FiniteIndependentGap.lean) and [sum of those sizes](FiniteRosterSum.lean) give the [size gaps](../../finite-list/connected_equality.tex).

### Counting after the geometric reduction

The new bounds in [the paper on crossing walls](../../finite-list/component_profiles.tex) use geometric alternatives proved on paper. The following checks start from those alternatives.

- [Two pieces](FiniteTwoComponents.lean) proves a joint inequality for connected and two-piece counts. [Three pieces](FiniteThreeComponents.lean) gives a separate direct cubic estimate.
- [A crossing](FiniteCountFree.lean), [a product of separated regions](FiniteCountProduct.lean) and [the comparison profiles](FiniteCountProfile.lean) treat all cutoffs at once. [Strict savings](FiniteCountStrict.lean) and [the general bounds](FiniteCountBounds.lean) give `FiniteList.ProfileBound.all_counts`.
- [Cubic maximum](FiniteCountCubic.lean) and [pointwise maximum](FiniteProfileOptimum.lean) prove that `FiniteList.profileMax` is attained by some numerical profile at each cutoff, with exact formulas at cutoffs one, two and three. Attainment by physical obstacles is a separate question.
- [Spectral packing](FiniteSpectralPacking.lean) checks finite interval selection given a bound on disjoint windows. The [fluid comparison](../../finite-list/fluid_spectrum.tex), [thin layer](../../finite-list/fluid_cutoff.tex), [Robin estimate](../../finite-list/robin_cutoff.tex) and [Fourier block estimates](../../finite-list/fourier_blocks.tex) are paper arguments.

The [global square bound for two components](../../finite-list/two_component_square.tex) is proved by [`Wave.classical_square` and `Wave.open_square`](FinitePhysicalSquare.lean). For one attainable pattern, the same globally minimal witness works for every integer weight. With its chamber count $h$, the counts of matches with up to one and two pieces satisfy $4(L_2+wL_1)\le(h+w+2)^2$. The physical assumptions are the ones above.

- [Graph encoding](FiniteDegreeGraph.lean) proves `edge_count_bound` for a triangle-free family of pairs admitting covers that avoid a distinguished edge. [Residual covers](FiniteDegreeCover.lean) and [degree drop](FiniteDegreeDrop.lean) prove `dense_degree_drop` when $T\ge8$ and $4Y>T^2$.
- [Weighted induction](FiniteQuarter.lean) proves `Count.quarter` and `Count.optimized`. [Graph comparison](FiniteQuarterGraph.lean) proves `Count.graphCrossing`, using the graph conditions to derive the degree input at a crossing. The [physical comparison](FinitePhysicalGraph.lean) constructs those graphs. [Triangle exclusion](FinitePhysicalTriangle.lean), [separated fillings](FiniteSeparatedFillings.lean), [interior covers](FiniteInteriorCover.lean) and [charging the two sides](FiniteVisibleCover.lean) supply the geometric hypotheses.
- At a crossing, [native wall comparisons](FiniteCrossingNormals.lean) and [defining functions](FiniteCrossingOwners.lean) exclude proportional normal forms for different owners. [Two-plane patterns](FiniteCrossingDirections.lean), [local access](FiniteCrossingAccess.lean) and [chamber charges](FiniteCrossingBudget.lean) give the two budget reductions without requiring a common vertical for all walls.
- [The noncrossing enclosure](FiniteSmoothHull.lean), [the required grid](FiniteGridCount.lean) and [the one-carrier comparison](FiniteSmoothCount.lean) supply the other cases of the [induction](FiniteOwnerInduction.lean). Section 8's further version with an arbitrary fixed outside assembly remains a paper theorem.
- Two weaker comparisons work with a degree bound held fixed through the descent. [Fixed degree](FiniteDegreeCounts.lean) gives a deficit from the crossing bound and [weighted profile](FiniteDegreeProfile.lean) gives `graph_profile_bound`. The square estimate uses the local graphs at each step.

### Geometric and analytic steps

The [wall chart](FiniteDiniGraph.lean) uses the paper's integral condition $\int_0^1\omega(t)\,dt/t < \infty$. Passing to a summable sequence of dyadic bounds gives the [defining function formulation](Scattering.lean). The [reverse conversion](FiniteDiniImplicit.lean) proves that those defining functions have graph charts with an integral Dini modulus. `Wave.graphCandidates_eq` identifies the two families exactly. The [general theorem](FiniteTheorem.lean) works with the defining functions. The [local restriction proof](FiniteLocal.lean) keeps both witnesses in the specified class. In particular, `Wave.finite_list_C2` proves the same bounds if the list is restricted to C² walls.

| Step | Checked content |
|---|---|
| [Rellich](WaveRellichConclusion.lean) | Green tests and polar integration give radial equations for angular moments. A weighted energy estimate at infinity, induction over polynomial degree and [density](FiniteRellichDensity.lean) prove equality beyond a ball. |
| [Free space](WaveFreeSpace.lean) | For an entire outgoing solution each mode has zero flux at the center. The outgoing condition then forces both weighted Cauchy data to vanish. |
| [Reduction](FiniteFarField.lean) | One reference solution confines every rival and gives a common exterior field. No common size or pairwise agreement radius is assumed. |
| [Geometry](FiniteShape.lean) and [charts](FiniteGraphCharts.lean) | Regular C¹ defining functions supply the local geometry. Connectedness of each material boundary follows from the exterior topology and a covering-space argument. |
| [Green identities](FiniteWeakEnergy.lean) | Smooth signed truncations give finite energy and allow testing across the zero set. This avoids assuming a classical normal derivative on the wall. |
| [Dilation](FiniteDilationEnergy.lean) and [convexity](FiniteMassConvex.lean) | Mixed tests on nested fluid regions give a differential inequality for the weighted mass. A correction for the Helmholtz term makes its logarithm convex in log radius. |
| [Doubling](FiniteBoundaryDoubling.lean) | Shift the center slightly into the fluid to get a [star-shaped region](FiniteDiniStar.lean). The relative shifts are summable. [Iteration](FiniteDoubling.lean) bounds the product of errors from comparing the masses at nearby centers. |
| [Thin layer](FiniteStripEnergy.lean) and [contact](FiniteStripContact.lean) | A vertical integration by parts bounds mass by squared gap width times energy. If two exposed walls separated, the mass in their gap would have to grow faster than the doubling bound allows. |
| [Replacement](FiniteFields.lean) and [comparison](FiniteComparison.lean) | Replace the same piece of all owners of a shared wall before descending that branch. The replacements stay admissible and distinct. Each child has more accessible fluid. |
| [Chamber witnesses](FiniteWitness.lean) | A branch charges distinct chambers to one terminal candidate. Induction uses the size of the finite subfamily, allowing replacements outside the starting subfamily. |
| [Physical bound](FinitePhysicalCost.lean) | Positive material and both signs of the real field yield a strict volume bound using a proved [Sobolev cost](FiniteChamberCost.lean). The sharper version explicitly assumes the variational Faber–Krahn comparison. |

The count applies to every pattern, including an unattainable one. It quantifies over classical solutions and requires no forward existence theorem. `Wave.candidates_empty_of_zero` checks the zero-pattern case. [`Wave.Solves.forward_unique`](WaveForwardUniqueness.lean) proves that, for a given solid, wave number and incidence, both the field and the pattern on the sphere are unique. Its proof compares two initially unknown patterns by integrating the flux over shells. The alternative [expansion proof](FiniteScattering.lean) still takes a one-wall expansion as a premise. The main theorem uses the doubling proof above. Further estimates in the manuscript, including its explicit planar thresholds, require separate proofs.

## A second wave

[FiniteAdaptive.lean](FiniteAdaptive.lean) proves that the first pattern leaves only finitely many exceptional directions. Every sufficiently close, distinct direction separates the list, and `Wave.adaptive_second_wave` proves such a direction exists before its pattern is known. This is an adaptive choice. The proof gives no pair of directions fixed in advance for every possible first pattern.

For each pair, choose [one bounded open comparison region](FiniteAgreementDomain.lean). Finite sets of [ball averages](FiniteRank.lean) distinguish its zero-boundary solutions by a [translation estimate](FiniteRankTranslation.lean). This bounds the dimension even for irregular domains. [Independence of distinct incident waves](FiniteAgreementIndependent.lean) then gives [finite agreement](FiniteRankDirections.lean).

## Planar counterexample

[Schiffer.problem_one_exact](ProblemOneExact.lean) proves the full list for the constructed patterns. Given $k>0$, $d\in S^1$ and positive $q$, the list has exactly $2^q$ members indexed by the subsets of $q$ sites. A member with $j$ enlarged sites has $q-j$ bounded chambers and contains $2^j$ matches.

| Proof step | Main files |
|---|---|
| Construct all the choices and classify contained rivals | [Simultaneous fit](ProblemOneMany.lean), [zero-free shells](OneWaveShellStable.lean), [masks](OneWaveMask.lean), [chamber counts](OneWaveChamberExact.lean) |
| Get past the later zero circles in the model | [Third mode](OneWaveThirdTrace.lean), [moving walls](OneWaveMovingTrace.lean), [local passages](OneWaveTemplateFit.lean) |
| Fix the paths before the new disk center | [Fluid region](OneWaveFluidDomain.lean), [guard squares](OneWaveSquareGuard.lean), [finite paths](OneWaveAccessPlan.lean) |
| Solve the exact physical problem after adding a disk | [New disk](OneWaveDiskLimit.lean), [source dependence](OneWaveExternalResponse.lean), [refit](OneWavePhysicalVariation.lean), [wall installation](OneWaveDiskInstallation.lean) |
| Exclude every bounded chamber of the largest choice | [Crossings](OneWaveCrossingClear.lean), [area and width tests](OneWaveOneDisk.lean), [physical realization](OneWaveGlobalAccess.lean) |
| Classify every compact rival with a continuous classical field | [Exterior agreement](OneWaveCompactExterior.lean), [shell alternatives](OneWaveShellRival.lean), [small deletions](OneWaveCompactDeletion.lean), [nodal additions](OneWaveNodalRival.lean) |

[Schiffer.problem_one_compact](ProblemOneCompact.lean) makes no smoothness assumption on a competing compact wall. Regular closed competitors give exactly the displayed closures. Without that condition there are [uncountably many compact sets](OneWavePointRival.lean) with the same data and just $2^q$ interiors. `Schiffer.Incidence.exact_fibers` gives the exact cardinality and order for the full measured domain. See the [walkthrough](../../counterexample/one_wave_sharpness.tex) and [audit](../../scratchpad/unconditional-round/358-exact-fibers.md).

Start with [`OneWave.Open.counterexample`](OneWaveOpen.lean) for the detailed geometry. Each central piece is a strictly convex Jordan domain. Their closures and the common family of disks have the required separations. The full exterior is connected in each experiment. The [uniform expansion](WaveExpansion.lean) includes the paper's $O(1/r)$ remainder inside the far-field parentheses.

Use [`OneWave.counterexample`](OneWaveCounterexample.lean) for the same construction in the finite-list convention. Its only inputs are $k>0$ and a unit direction $d$ in the plane. It gives a pattern, two strictly nested solids with analytic walls, and their total fields. Both solve the same scattering problem and agree throughout the larger solid's exterior. The list for this pattern is finite and has at least two members.

For any [strictly nested open pair](WaveNestedPair.lean) with matching data, Rellich and continuation give agreement on the larger exterior. The smaller field vanishes on the whole larger boundary. It cannot vanish on the open gap, since that would force it to vanish all the way to infinity. The chamber through a nonzero gap point cannot cross the zero wall. For the constructed obstacles $A\cup K$ and $A\cup W$, this places a bounded chamber inside $W\setminus\overline K$.

The theorem `OneWave.planar_pair` also gives the [geometry after scaling](OneWaveScale.lean). The central pieces are strictly convex, and both solids contain the same finite family of disjoint disks. Connectedness is required of the fluid. The number of disks is existential. Neither the explicit numerical layouts nor the longer exact-count and higher-dimensional extensions are part of this statement.

| Step | Checked content |
|---|---|
| [Outgoing radial wave](OneWaveHankelIntegral.lean) | Differentiating a Gaussian integral and integrating by parts gives the [order-zero equation](OneWaveHankelEquation.lean). Kernel bounds give the [outgoing amplitude](OneWaveHankelFar.lean) and [logarithmic singularity](OneWaveHankelNear.lean). The [flux](OneWaveHankelWronskian.lean) fixes the normalization and rules out zeros on the positive axis. |
| [All angular orders](OneWaveHankelLimit.lean) | The normalized recurrence has a summable error. The spatial derivative tends to zero uniformly, which identifies the common limit. [Separation](OneWaveHankelSeparation.lean) follows for every sufficiently small inner radius and every outer radius from 2 to 10. This proof is independent of the Nicholson integral representation. |
| [Reference field](OneWaveReferenceTarget.lean) | A phase argument supplies a [second simple zero](OneWaveReferenceZeros.lean). The Herglotz average and one outgoing coefficient give the reference field. The [regular space](OneWaveRegular.lean), its [interior equation](OneWaveRegularInterior.lean), and [angular series](OneWaveRegularExpansion.lean) give the [fixed expansions](OneWaveContinuationRegular.lean). |
| [Wiener algebra](OneWaveWiener.lean) | The norm, convolution, evaluation and projection are constructed on a weighted two-sided sequence space. [Radial data](OneWaveContinuationRadial.lean) supply the two scalar equations and their reference derivatives. |
| [Moving levels](OneWaveMoving.lean) | The [implicit graph](OneWaveGraph.lean) agrees with the [physical level](OneWaveLevelPhysical.lean) by a uniform scalar uniqueness estimate. [Derivative bounds](OneWaveLevelParameter.lean) give spatial convergence from continuous point evaluations. The residual and its derivative are constructed on these levels. |
| [Radiating series](OneWaveAngularEmission.lean) | [Interior limits](OneWaveRegularLimits.lean) give analyticity and the Helmholtz equation for the actual sum. [Outgoing estimates](OneWaveAngularRadiation.lean) give decay, the Sommerfeld condition and the complex far field. [The translated remainder](OneWaveFarExpansion.lean) is uniform over the observation circle. |
| [Isolated disk](OneWaveIsolated.lean) | [Read out the regular input](OneWaveDiskReadout.lean), cancel its boundary trace with an outgoing series and bound the error uniformly on separated observation windows. |
| [Disk response](OneWaveDiskResponse.lean) | The selected array has separated [disks](OneWaveDiskGeometry.lean). Its physical field cancels on each disk and restricts to the same central field used in the coefficient equation. The [probe bounds](OneWaveDiskKernel.lean) use the specified isolated-disk estimates only when the whole observation region stays away from the source. |
| [Finite selection](OneWaveRealization.lean) | [Angular decay](OneWaveAngularDecay.lean), ring estimates and the [small return theorem](OneWaveReturn.lean) select a finite array and solve the exact equation under the derivative hypotheses. |
| [Derivative](OneWaveDerivative.lean) | The Fourier trace formula and radial hypotheses give surjectivity in the central coefficients. |
| [Two walls](OneWaveTrace.lean) | The negative projections and inner constant, together with the trace identities, give zero inner trace and outer trace $icz$. An [integrated current](OneWaveFlux.lean) eliminates $c$ when the specified volume factor is nonzero. [Reference and stability](OneWaveFluxReference.lean) give an independent criterion for this factor. |
| [Physical solids](OneWavePieces.lean) and [fields](OneWaveEmitted.lean) | Check analytic walls, connected exteriors, exterior Helmholtz equations, zero extensions, radiation and identical full complex far fields. |

[OneWaveConstruction.lean](OneWaveConstruction.lean) assembles the reference fields, the [observation windows](OneWaveProbe.lean), the [moving trace map](OneWaveReference.lean) and the finite array. `OneWave.unit_pair` supplies the two remaining inputs of that assembly, the outgoing series and the isolated disk response, by the proofs above. [Scaling](OneWaveScale.lean) then recovers the prescribed wave number and direction. The [interval calculations](../README.md) are separate.

## Replay

Open this directory as a Lean project in VS Code. The [toolchain](lean-toolchain) and [mathlib revision](lakefile.toml) are pinned. For a fresh project, run `lake update`, `lake exe cache get` and `lake build` here. Then run `make check-lean` from the repository root. To use a separate built mathlib checkout, run

```sh
bash verification/check_lean.sh /absolute/path/to/mathlib4
```

To inspect the statements directly, a Lean buffer in this project can contain

```lean
import ProblemOne
import ProblemOneMany
import FiniteComponentOpen
import FiniteFrequencyWindows
import FiniteReferenceCover
import FiniteUpperCount
import FiniteProfileOptimum
import FiniteSpectralPacking

#check Schiffer.problem_one
#check Schiffer.problem_one_many
#check Schiffer.problem_one_below
#check Schiffer.Incidence.unbounded_fibers
#check Schiffer.Wave.classical_list
#check Schiffer.Wave.open_covered_counts
#check Schiffer.Frequency.simultaneous_centers
#check Schiffer.Frequency.simultaneous_centers_of_packing
#check Schiffer.Wave.open_reference_cover_on
#check Schiffer.Wave.open_upper_two
#check Schiffer.FiniteList.ProfileBound.all_counts
#check Schiffer.FiniteList.profileMax_three
#eval Schiffer.FiniteList.profileMax 20 3
#check OneWave.Open.extra_wall
#check Schiffer.Incidence.planar
#print axioms Schiffer.problem_one
#print axioms Schiffer.Wave.classical_list
#print axioms Schiffer.helmholtz_analytic
#print axioms Schiffer.Wave.open_adaptive
#print axioms Schiffer.Wave.open_two_waves
#print axioms OneWave.Open.extra_wall
#print axioms Schiffer.Incidence.planar
```

The runner checks every local module from source, then collects axiom dependencies for all safe declarations. Finally [the replay script](../kernel_replay.lean) submits each module's compiled proof objects to Lean's kernel again in an environment containing just its imports. This uses the same Lean kernel as the original build. The permitted axioms are `propext`, `Classical.choice` and `Quot.sound`. A passed audit checks each declaration with its premises. The open counterexample supplies both physical solutions. It has no unproved radial, disk-response or existence hypothesis. Set `LEAN_JOBS=2` for a smaller parallel build.
