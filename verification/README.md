# What has been verified

Both scattering arguments are research drafts. Start with the [Lean proof map](lean/README.md) for the exact statements and their scope. The [combined Lean result](lean/SchifferResults.lean) states that the planar far-field map is finite-to-one and fails to be injective for every prescribed incident wave. The interval calculations below are separate from the Lean build.

| Manuscript | What you can check |
|---|---|
| [Planar counterexample](../one_wave_pair.tex) | [Existence proof in Lean](#planar-pair) and [interval checks](#interval-bounds-for-the-prescribed-layouts) for a separate computer-assisted construction |
| [Finite-list theorem](../finite_list_short.tex) | [Finite-list proof in Lean](#finite-list-proof) and [radial estimates](#fixed-cell-of-scaled-radius-12781) for a companion packing argument |
| [One wave with unknown amplitude and phase](../finite-list/projective_column.tex) | [Partial Lean verification](lean/README.md#one-wave-with-unknown-amplitude-and-phase) of the reduction and several analytic estimates. The full theorem is a paper argument. |
| [An uncalibrated second wave](../finite-list/unlabelled_waves.tex) | [Planar inverse theorem in Lean](lean/WaveUnlabelledGreen.lean) given [forward data on individual obstacles](../scratchpad/unconditional-round/361-unlabelled-waves.md) |

## Planar pair

[Schiffer.problem_one](lean/ProblemOne.lean) proves the failure of single-wave uniqueness in the original planar sound-soft class. [OneWave.Open.counterexample](lean/OneWaveOpen.lean) states the result for bounded open obstacles and includes the uniform inverse-radius remainder of the far-field expansion. [OneWave.counterexample](lean/OneWaveCounterexample.lean) takes only a positive wave number and a unit direction in the plane. It produces a pattern with a finite list containing two distinct nested obstacles with analytic walls. Their total fields agree throughout the exterior of the larger one. [OneWave.planar_pair](lean/OneWaveCounterexample.lean) specifies the strictly convex central pieces and the common finite collection of disks. The exterior of each obstacle is connected. The theorem permits disconnected material.

The [forward uniqueness proof](lean/WaveForwardUniqueness.lean) identifies the field and its observation on the sphere for a fixed obstacle and incident wave. The proof constructs all the required fields, including the [central outgoing series](lean/OneWaveAngularEmission.lean) and the [response of one disk](lean/OneWaveIsolated.lean). It uses no interval data. Neither the exact length of this list nor a prescribed number of disks follows from this theorem.

## Arbitrarily large finite lists

[Schiffer.problem_one_exact](lean/ProblemOneExact.lean) proves the full list has exactly $2^q$ open obstacles for the constructed nonzero pattern at any fixed planar incidence and $q\ge1$. [Schiffer.problem_one_compact](lean/ProblemOneCompact.lean) proves the same count for compact sets equal to the closure of their interior with connected exterior and a continuous classical Dirichlet field. Its theorem `Incidence.exact_fibers` gives the inclusion order and exact cardinality on the actual forward map's measured Dini domain.

The [proof guide](../counterexample/one_wave_sharpness.tex) and [verification record](../scratchpad/unconditional-round/358-exact-fibers.md) explain the additional global argument beyond [counting contained matches](../scratchpad/unconditional-round/356-contained-matches.md). The count requires no prescribed enclosure. Arbitrary compact sets can also include thin subsets of the zero set. There are [uncountably many such matches](lean/OneWavePointRival.lean) but just $2^q$ possible interiors. The pointwise zero trace matters for this statement.

For those same first patterns, [Schiffer.problem_one_separation](lean/ProblemOneSeparation.lean) shows that the sole exceptional direction is the original one. At each distinct second direction all compact matches have the same two zero-extended fields and form a [closed inclusion interval](lean/OneWaveJointInterval.lean) when the joint observations are attainable. The [verification ledger](../scratchpad/unconditional-round/359-second-direction.md) lists the dependencies and checks.

The [receiver walkthrough](../counterexample/one_wave_receivers.tex) treats an unknown second direction. The [full pattern theorem](lean/ProblemOneSource.lean) also allows an unknown complex scale. The [three-reading theorem](lean/ProblemOneSensors.lean) fixes unit amplitude and assumes smooth forward angular data and derivative experiments on the fixed obstacles. See the [audit and scope](../scratchpad/unconditional-round/360-unknown-direction.md).

## Finite-list proof

[`Schiffer.Wave.classical_list`](lean/FiniteClassical.lean) proves Theorem 1 with the [classical boundary-value problem](lean/WaveClassical.lean) and its uniform far-field expansion. The [interior regularity proof](lean/WaveHarmonicAnalytic.lean) and [harmonic lift](lean/WaveHarmonicLift.lean) prove that a twice continuously differentiable Helmholtz solution is real analytic in the fluid. [FinitePaper.lean](lean/FinitePaper.lean) proves `Wave.one_wave_graph` for classical solutions with C¹,Dini graph walls in dimension at least two. The list is finite, with an exponential bound witnessed by one inclusion-minimal member and a linear bound for the connected sublist. The [adaptive two-wave proof](lean/FiniteAdaptive.lean) gives a finite exceptional set of second directions. The [proof map](lean/README.md) explains the boundary estimates and distinguishes the checked Sobolev bound from the sharper manuscript constant.

The [original tree-counting file](lean/finite_list_count.lean) is still independently runnable with just the Lean core library. Use `lean verification/lean/finite_list_count.lean` from the repository root.

The [component refinement](lean/README.md#counting-by-material-components) includes the binomial bound and its correction for a small collection of shared components. Lean proves both in the original open $C^2$ class and the closed $C^{1,\mathrm{Dini}}$ class. The [frequency selection](lean/FiniteFrequencyWindows.lean) is conditional on spectral mass inequalities. The planar analytic bounds are documented separately in the [research ledger](../scratchpad/unconditional-round/349-component-covers.md).

The [upper-family count](lean/FiniteUpperCount.lean) and [reference cover](lean/FiniteReferenceCover.lean) also apply directly to the specified classical solutions. For the [crossing estimates](../finite-list/component_profiles.tex), Lean verifies the integer arguments from the geometric alternatives. See the [precise boundary](../scratchpad/unconditional-round/350-component-profiles.md). The [spectral packing selection](lean/FiniteSpectralPacking.lean) assumes a finite bound for disjoint windows. The [planar ledger](../scratchpad/unconditional-round/351-fluid-bounds.md) describes the unformalized analytic work.

The [local reference cover](lean/FiniteLocalCover.lean) subtracts the chamber count of an enclosing match in the classical statement. For the [two-component square bound](../finite-list/two_component_square.tex), Lean proves the [global weighted estimate](lean/FinitePhysicalSquare.lean) for both classes. The [crossing costs](lean/FiniteCrossingBudget.lean), [physical graph](lean/FinitePhysicalGraph.lean) and [induction](lean/FiniteOwnerInduction.lean) are included. The separate variable-count result with a frozen outside assembly remains a paper proof. See the [square bound ledger](../scratchpad/unconditional-round/352-two-component-square.md).

To evaluate the crossing comparison at $h=20$ and cutoff three, run `python3 verification/check_profiles.py --count 20 3`. The result is 902. Run `make check-profiles` to compare the recurrences and stopping rule through budget 400, [enumerate triangle-free graphs](check_degree_graph.py) through eight vertices and test the weighted bound through budget 150. The same target checks the product estimate in the [fixed-cutoff paper](../finite-list/all_component_savings.tex) by [integer polynomial expansion](check_product_bernstein.py) and [separate rational subdivision](check_abel_product.py). See the [cutoff ledger](../scratchpad/unconditional-round/353-component-cutoffs.md) for the scope of these checks.

The [total count](../finite-list/connected_total.tex) and the [near-equality theorem](../finite-list/connected_equality.tex) are [proved for both physical lists](lean/FinitePhysicalTotal.lean). One inclusion-minimal member attains the largest chamber count and supplies all bounds. [`TopProfile`](lean/FiniteTopProfile.lean) includes uniqueness of the matching component, the count in each layer and the restrictions on possible totals. The [circle model](../finite-list/circle_pencil.tex) is an independent paper construction. See the [verification record](../scratchpad/unconditional-round/354-connected-total.md).

## Interval bounds for the prescribed layouts

Read [the computer-assisted proof](../counterexample/one_wave_certificate.pdf) alongside [the checker](one_wave/verify.py) and [the local estimates](one_wave/local_bounds.py). From the repository root, in an environment with Python 3.11 and `uv`, run

```sh
cd verification/one_wave
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=1
uv run --no-project --python 3.11 --with numpy==2.4.6 --with scipy==1.17.1 --with python-flint==0.9.0 python verify.py all --threads 4
uv run --no-project --python 3.11 --with numpy==2.4.6 --with scipy==1.17.1 --with python-flint==0.9.0 python -m unittest -v test_controls.py
```

A plain Python environment with those packages also works. Add `--offline` to the `uv run` options if the packages are cached. Each geometry can be checked individually by replacing `all` with `500` or `1790`. The default is the smaller case. The larger one uses dense complex interval matrices. Allow several minutes and several GB of RAM.

For a separate evaluation of each disk-pair interaction, append `--direct` to the verification command. For example, use `python verify.py 500 --threads 4 --direct` within the environment above. The direct path forms the exact integer squared distance from the coordinates and evaluates the order-zero Hankel function with Arb at 320 bits after rescaling. This bypasses the Taylor expansion and its remainder bound. Both paths use the same fixed-point inequalities and analytic tail estimates.

The two CSV files give integer coordinates in units of \(2^{-48}\), with SHA-256 checks in the program. The plane is \(e^{ix}\). The floating-point solves only propose vectors and matrices. The verifier treats the proposed entries as exact binary numbers and encloses the required quantities with Arb and Acb. Pass/fail decisions use ball comparisons. Rounded console numbers are diagnostics.

Both checks passed on the saved inputs. In the two product balls of radius \(10^{-8}\) the bounds were

| Centers | Enclosing radius in scaled units | First output norm below | Second output norm below |
|---:|---:|---:|---:|
| 500 | 52 | \(1.3\cdot10^{-10}\) | \(3.2\cdot10^{-10}\) |
| 1,790 | 40 | \(4.9\cdot10^{-9}\) | \(3.2\cdot10^{-11}\) |

The controls compare the accelerated kernel with direct evaluation near bin boundaries and on exact dyadic center differences, reject coincident centers, and reject a \(10^{-4}\) perturbation of a suggested monopole coefficient. The analytic tail estimates, relation to the PDE, and fixed point argument are in the paper. The proof gives existence of adjusted disk radii and two central walls at those fixed centers. No uniqueness of those adjustments or exact list length for these layouts follows. The [367-disk experiment](../numerics/README.md) uses separate data.

## Fixed cell of scaled radius 12.781

The [planar packing argument](../finite-list/one_wave_packing.pdf) uses three zero brackets, a strict margin for analytic continuation, and thirteen low-order determinants. Two independent calculations reproduce the finite checks. The first uses only integer interval operations and rational series remainder estimates. The second uses Arb's special functions. From the project root run

```sh
python3 -B verification/one_wave/cell_rational.py --controls
uv run --no-project --python 3.11 --with python-flint==0.9.0 python verification/one_wave/cell.py
```

The [integer checker](one_wave/cell_rational.py) and [Arb checker](one_wave/cell.py) both pass. The first also rejects a source circle too far inwards and the original singular column at angular order two. The margin \(T-b^2/h\) lies in \([0.000016983392,0.000016983393]\). The analytical parts of the proof choose the opening, number of disks, and size of the final perturbation by existence. This check certifies the reference radial data only. Section 8 of the paper gives the order of growth without a numerical radius.

## Replay the Lean proofs

With [the local Lean project](lean/README.md#replay) set up, run `make check-lean` from the repository root. The verifier rebuilds the proof in a new directory. Two clean runs of the version introducing `Schiffer.problem_one` each replayed 4,348 declarations across 194 modules. Lean reported only `propext`, `Classical.choice`, and `Quot.sound` for the two main theorems and for the full project. The positive control accepted a proof of `True`. Separate negative controls rejected an unfinished proof using `sorry`, a local axiom, a proof depending on `Lean.ofReduceBool` via `native_decide`, and an attempted proof of `False` using `True.intro`.

For a separate installation, replay with Lean 4.24.0 and a built mathlib4 checkout at commit `f897ebcf72cd16f89ab4577d0c826cd14afaafc7` (v4.24.0). The script checks the commit and compiler, then rebuilds the modules with Python 3.9 or newer and checks their axiom dependencies. With the correct Lean and Lake on the path, from the repository root run

```sh
bash verification/check_lean.sh /absolute/path/to/mathlib4
```

With a prebuilt cache one can export its corresponding `LEAN_PATH` first. Otherwise the script asks `lake env` in the supplied checkout for it. The compiler used here has commit `797c613eb9b6d4ec95db23e3e00af9ac6657f24b`. The [runner](check_lean.py) rebuilds the entire local import graph in a temporary directory and inspects every safe local declaration with Lean's axiom collector. It rejects a new axiom, an unfinished proof, or a dependency outside `propext`, `Classical.choice`, and `Quot.sound`. [Kernel replay](kernel_replay.lean) then rechecks each compiled module in a fresh process against its own imports. The same Lean kernel performs both checks. A theorem can have hypotheses and still pass this audit. See the [proof map](lean/README.md) for the hypotheses of the top-level theorems. Some auxiliary modules below study variants under additional hypotheses.

| File | Scope of checked deduction |
|---|---|
| [Finite-list counting](lean/finite_list_count.lean) | Counting from the comparison tree, chamber assignments and a uniform bound for finite subfamilies |
| [OneWaveModes](lean/OneWaveModes.lean) | Simultaneous selection of the radius for the six-page proof and bounded inversion of the paired Fourier equations, given the stated analytic and asymptotic inputs |
| [OneWaveNicholson](lean/OneWaveNicholson.lean) | Integrability and strict comparison from the integral representation and its hypotheses |
| [OneWaveSubstitution](lean/OneWaveSubstitution.lean) | Summation and evaluation in the normed algebra, given the radial bounds |
| [OneWaveProjection](lean/OneWaveProjection.lean) | Holomorphic filling, maximum principle, constant value and last scalar flux deduction under the stated trace and flux hypotheses |
| [OneWaveArray](lean/OneWaveArray.lean) | Bounds for the weighted interaction of a finite sequence of rings |
| [OneWaveReturn](lean/OneWaveReturn.lean) | Local solvability with a linear return and existence for one actual member of an approximating family, given strict differentiability, partial surjectivity and the approximation property |
| [OneWaveAssembly](lean/OneWaveAssembly.lean) | Closing the feedback equation and counting a list with the specified binary parametrization |
| [OneWaveLayer](lean/OneWaveLayer.lean) | Logarithmic trace at the limiting circle, convergence and coupled inversion under the module's assumptions |
| [OneWaveRow](lean/OneWaveRow.lean) | Summing the interaction bounds along a row and controlling a fixed point |
| [OneWaveWedge](lean/OneWaveWedge.lean) | Interpolation and the real linear algebra behind the auxiliary corner argument |
| [OneWaveFrequency](lean/OneWaveFrequency.lean) | Isolation of frequencies in decaying complex and real-part sums, allowing repetitions outside the target frequency |
| [OneWaveRing](lean/OneWaveRing.lean) | Exact variance bound for selecting a subset, the finite-ring error estimate and cancellation of opposite-incidence contributions |
| [OneWaveHard](lean/OneWaveHard.lean) | Streamline and determinant implications, gauge conversion, modal ratio tests and passage from small-core hypotheses to simultaneous separation |
| [OneWaveStream](lean/OneWaveStream.lean) | On a strictly monotone arc, at most two selected intersections across all rooms given the boundary error bound. Also the phase gain along a backward crossing under current and derivative assumptions |

[OneWaveConstruction.lean](lean/OneWaveConstruction.lean) joins the reference field, the moving-wall equations and the finite array. The radial functions and all-orders separation have proofs from their defining integrals and series. The [top-level theorem](lean/OneWaveCounterexample.lean) supplies the outgoing central series and isolated-disk response. See the [mathematical ledger](../scratchpad/unconditional-round/343-one-wave.md) for the dependencies.
