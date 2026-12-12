# Reading the Lean proofs

Both manuscripts use the [same scattering problem](Scattering.lean). A solid is the closure of the material. Its complement is connected. Each boundary point has a one-sided C¹ chart with a Dini modulus for the derivative. The class allows several material components. A candidate must be nonempty. A solution is a continuous total field extended by zero on the solid, real analytic in the exterior, solving Helmholtz there and obeying the decay, Sommerfeld and full complex far-field limits. The wave vector has the form $kd$ with $k>0$ and $\|d\|=1$.

## The two main statements

Open [SchifferResults.lean](SchifferResults.lean) first. `Schiffer.Incidence.planar` combines the two results as statements about the same forward map. For every positive wave number and unit direction in the plane there are distinct nested solids with a **nonzero** common observation, every observation has a finite list, and all but finitely many second directions separate the list. A suitable second direction can be chosen arbitrarily close to the first.

[WaveMeasurement.lean](WaveMeasurement.lean) defines the map. Its domain at each incidence consists of the solids admitting a classical solution with the [uniform inverse-radius error](WaveExpansion.lean). The output is a function on the unit sphere. `Incidence.farField_eq` shows that any solution gives exactly that output. For the second measurement, injectivity is asserted on those members of the first list which admit a solution for that measurement. Existence is proved for both members of the constructed pair. General forward existence for arbitrary solids is a separate question in Lean.

## Finite list

For the full asymptotic expansion, [`Schiffer.Wave.measured_list`](WaveMeasurement.lean) gives both witness bounds. Given one solution satisfying this expansion, Rellich makes every matching solution equal to it near infinity. Thus all candidates inherit the same remainder estimate. `measured_eq_graph` proves equality of the two lists for attained patterns, preserving inclusion-minimality.

The underlying theorem is [`Schiffer.Wave.one_wave_graph`](FinitePaper.lean). It takes a wave with a fixed pattern and the dimension condition $N\ge2$. The companion theorem `Wave.graph_list` gives the full [ListResult](FiniteList.lean). The proof derives the required scattering and boundary estimates in Lean. Writing $F$ for the candidate family, $b(H)$ for the number of bounded connected components of the nonzero set of the field of $H$, and $F_c$ for candidates with connected material, this gives

- $F$ is finite and there is a common finite $m$ with $b(H)\le m$ on $F$.
- $|F|\le 2^m$ and $|F_c|\le m+1$.
- If $F$ is nonempty, some inclusion-minimal $H\in F$ satisfies $|F|\le 2^{b(H)}$.
- If $F_c$ is nonempty, some $J\in F_c$ satisfies $|F_c|\le b(J)+1$.

An inclusion-minimal candidate has no strictly smaller candidate contained in it. The proof does not require a smallest member of the whole list.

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

Start with [`OneWave.Open.counterexample`](OneWaveOpen.lean) for the exact open-obstacle statement. Each central piece is a strictly convex Jordan domain. Their closures and the common family of disks have the required separations. The full exterior is connected in each experiment. The [uniform expansion](WaveExpansion.lean) includes the paper's $O(1/r)$ remainder inside the far-field parentheses.

Use [`OneWave.counterexample`](OneWaveCounterexample.lean) for the same construction in the finite-list convention. Its only inputs are $k>0$ and a unit direction $d$ in the plane. It gives a pattern, two strictly nested solids with analytic walls, and their total fields. Both solve the same scattering problem and agree throughout the larger solid's exterior. The list for this pattern is finite and has at least two members.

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
import SchifferResults

#check OneWave.Open.counterexample
#check Schiffer.Wave.measured_list
#check Schiffer.Incidence.planar
#print axioms OneWave.Open.counterexample
#print axioms Schiffer.Wave.measured_list
#print axioms Schiffer.Incidence.planar
```

The runner checks every local module from source, then collects axiom dependencies for all safe declarations. Finally [the replay script](../kernel_replay.lean) submits each module's compiled proof objects to Lean's kernel again in an environment containing just its imports. This uses the same Lean kernel as the original build. The permitted axioms are `propext`, `Classical.choice` and `Quot.sound`. A passed audit verifies each implication with its declared premises. It cannot certify that a premise holds for a physical configuration. Set `LEAN_JOBS=2` for a smaller parallel build.
