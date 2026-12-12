# Reading the Lean proofs

Both manuscripts use the [same scattering problem](Scattering.lean). A solid is the closure of the material. Its complement is connected, and each boundary point admits a regular one-sided C² defining function. The class allows several material components. A candidate must be nonempty. A solution is a continuous total field extended by zero on the solid, real analytic in the exterior, solving Helmholtz there and obeying the decay, Sommerfeld and full complex far-field limits. The wave vector has the form $kd$ with $k>0$ and $\|d\|=1$.

## Finite list

Start with [`Schiffer.Wave.one_wave_list`](FiniteTheorem.lean). It takes a wave with a fixed pattern and the dimension condition $N\ge2$. The companion theorem `Wave.finite_list` gives the full [ListResult](FiniteList.lean). All boundary and scattering estimates needed here are proved in the project. Writing $F$ for the candidate family, $b(H)$ for the number of bounded connected components of the nonzero set of the field of $H$, and $F_c$ for candidates with connected material, this gives

- $F$ is finite and there is a common finite $m$ with $b(H)\le m$ on $F$.
- $|F|\le 2^m$ and $|F_c|\le m+1$.
- If $F$ is nonempty, some inclusion-minimal $H\in F$ satisfies $|F|\le 2^{b(H)}$.
- If $F_c$ is nonempty, some $J\in F_c$ satisfies $|F_c|\le b(J)+1$.

An inclusion-minimal candidate has no strictly smaller candidate contained in it. The proof does not require a smallest member of the whole list.

| Step | Checked content |
|---|---|
| [Rellich](WaveRellichConclusion.lean) | Green tests and polar integration give radial equations for angular moments. A weighted energy estimate at infinity, induction over polynomial degree and [density](FiniteRellichDensity.lean) prove equality beyond a ball. |
| [Free space](WaveFreeSpace.lean) | For an entire outgoing solution each mode has zero flux at the center. The outgoing condition then forces both weighted Cauchy data to vanish. |
| [Reduction](FiniteFarField.lean) | One reference solution confines every rival and gives a common exterior field. No common size or pairwise agreement radius is assumed. |
| [Geometry](FiniteShape.lean) and [charts](FiniteGraphCharts.lean) | C² defining functions supply the local geometry. Connectedness of each material boundary follows from the exterior topology and a covering-space argument. |
| [Green identities](FiniteWeakEnergy.lean) | Smooth signed truncations give finite energy and allow testing across the zero set. This avoids assuming a classical normal derivative on the wall. |
| [Dilation](FiniteDilationEnergy.lean) and [convexity](FiniteMassConvex.lean) | Mixed tests on nested fluid regions give a differential inequality for the weighted mass. A correction for the Helmholtz term makes its logarithm convex in log radius. |
| [Doubling](FiniteBoundaryDoubling.lean) | Shift the center slightly into the fluid to get a [star-shaped region](FiniteStar.lean). Compare the masses of nested balls and iterate the resulting estimates at smaller scales. |
| [Thin layer](FiniteStripEnergy.lean) and [contact](FiniteStripContact.lean) | A vertical integration by parts bounds mass by squared gap width times energy. If two exposed walls separated, the mass in their gap would have to grow faster than the doubling bound allows. |
| [Replacement](FiniteFields.lean) and [comparison](FiniteComparison.lean) | Replace the same piece of all owners of a shared wall before descending that branch. The replacements stay admissible and distinct. Each child has more accessible fluid. |
| [Chamber witnesses](FiniteWitness.lean) | A branch charges distinct chambers to one terminal candidate. Induction uses the size of the finite subfamily, allowing replacements outside the starting subfamily. |
| [Physical bound](FinitePhysicalCost.lean) | Positive material and both signs of the real field yield a strict volume bound using a proved [Sobolev cost](FiniteChamberCost.lean). The sharper version explicitly assumes the variational Faber–Krahn comparison. |

The count applies to every pattern, including an unattainable one. It quantifies over classical solutions and requires no forward existence theorem. `Wave.candidates_empty_of_zero` checks the zero-pattern case. `Wave.Solves.same_pattern_unique` makes the chamber count independent of the chosen solution for a given solid and pattern. The alternative [expansion proof](FiniteScattering.lean) still takes a one-wall expansion as a premise. The main theorem uses the doubling proof above. The broader wall regularity, sharp spectral estimates and second-direction statements in the paper have separate proof obligations.

## Proposed counterexample

In [Scattering.lean](Scattering.lean), `Schiffer.Wave.nonunique_of_extra_wall` checks the final implication from a smaller field vanishing on a larger wall to two distinct physical candidates. The proof preserves the whole complex pattern, including the radiation condition. Producing the field with both walls is the remaining existence problem.

[OneWaveDerivative.lean](OneWaveDerivative.lean) proves partial surjectivity from a Fourier trace formula and modal hypotheses. [OneWaveRealization.lean](OneWaveRealization.lean) proves that the ring approximation and derivative hypotheses yield an exact zero of the reduced equation for an actual finite configuration. [OneWaveDensity.lean](OneWaveDensity.lean) and [OneWaveSingleRing.lean](OneWaveSingleRing.lean) cover the illumination approximation and phase tuning under their displayed kernel estimates. [OneWaveExterior.lean](OneWaveExterior.lean) proves path connectedness outside the finite disjoint convex layout. See the [other modules and numerical checks](../README.md) for their precise scopes. The physical kernel bounds, the construction of the deformed walls and the identification of the full field with the reduced equations remain essential.

## Replay

Open this directory as a Lean project in VS Code. The [toolchain](lean-toolchain) and [mathlib revision](lakefile.toml) are pinned. For a fresh project, run `lake update`, `lake exe cache get` and `lake build` here. With the pinned mathlib checkout already built, the audit from the repository root is

```sh
bash verification/check_lean.sh /absolute/path/to/mathlib4
```

The runner checks every local module from source, then collects axiom dependencies for all safe declarations. The permitted axioms are `propext`, `Classical.choice` and `Quot.sound`. A passed audit verifies each implication with its declared premises. It cannot certify that a premise holds for a physical configuration. Set `LEAN_JOBS=2` for a smaller parallel build.
