# What has been verified

The full scattering proofs are mathematical drafts. Two different checks are available here. Neither turns the complete claim into a theorem in Lean.

## Interval bounds for the prescribed layouts

Read [the computer-assisted proof](../one_wave_certificate.pdf) alongside [the checker](one_wave/verify.py) and [the local estimates](one_wave/local_bounds.py). From the repository root, in an environment with Python 3.11 and `uv`, run

```sh
cd verification/one_wave
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=1
uv run --no-project --python 3.11 --with numpy==2.4.6 --with scipy==1.17.1 --with python-flint==0.9.0 python verify.py all --threads 4
uv run --no-project --python 3.11 --with numpy==2.4.6 --with scipy==1.17.1 --with python-flint==0.9.0 python -m unittest -v test_controls.py
```

A plain Python environment with those packages also works. Add `--offline` to the `uv run` options if the packages are cached. Each geometry can be checked individually by replacing `all` with `500` or `1790`. The default is the smaller case. The larger one uses dense complex interval matrices. Allow several minutes and several GB of RAM.

The two CSV files give integer coordinates in units of \(2^{-48}\), with SHA-256 checks in the program. The plane is \(e^{ix}\). The floating-point solves only propose vectors and matrices. The verifier treats the proposed entries as exact binary numbers and encloses the required quantities with Arb and Acb. Pass/fail decisions use ball comparisons. Rounded console numbers are diagnostics.

Both checks passed on the saved inputs. In the two product balls of radius \(10^{-8}\) the bounds were

| Centers | Enclosing radius in scaled units | First output norm below | Second output norm below |
|---:|---:|---:|---:|
| 500 | 52 | \(1.3\cdot10^{-10}\) | \(3.2\cdot10^{-10}\) |
| 1,790 | 40 | \(4.9\cdot10^{-9}\) | \(3.2\cdot10^{-11}\) |

The controls compare the accelerated kernel with direct evaluation near bin boundaries, reject coincident centers, and reject a \(10^{-4}\) perturbation of a suggested monopole coefficient. The analytic tail estimates, relation to the PDE, and fixed point argument are in the paper. The proof gives existence of adjusted disk radii and two central walls at those fixed centers. No uniqueness of those adjustments or exact list length for these layouts follows. The [367-disk experiment](../numerics/README.md) uses separate data.

## Selected Lean proofs

Replay with Lean 4.24.0 and a built mathlib4 checkout at commit `f897ebcf72cd16f89ab4577d0c826cd14afaafc7` (v4.24.0). The script checks the commit, the compiler version, and the axiom reports of the named declarations. With the correct Lean and Lake on the path, from the repository root run

```sh
bash verification/check_lean.sh /absolute/path/to/mathlib4
```

With a prebuilt cache one can export its corresponding `LEAN_PATH` first. Otherwise the script asks `lake env` in the supplied checkout for it. Each module is checked in a temporary directory. The replay here used compiler commit `797c613eb9b6d4ec95db23e3e00af9ac6657f24b`. The named declarations used only standard Lean axioms (`propext`, `Classical.choice`, `Quot.sound`, or a subset).

| File | Scope of checked deduction |
|---|---|
| [OneWaveModes](../OneWaveModes.lean) | Assembly and bounded inversion of the paired Fourier equations given their matrix data |
| [OneWaveNicholson](../OneWaveNicholson.lean) | Integrability and strict comparison from the integral representation and its hypotheses |
| [OneWaveSubstitution](../OneWaveSubstitution.lean) | Summation and evaluation in the normed algebra, given the radial bounds |
| [OneWaveProjection](../OneWaveProjection.lean) | Holomorphic filling, maximum principle, constant value and last scalar flux deduction under the stated trace and flux hypotheses |
| [OneWaveArray](../OneWaveArray.lean) | Bounds for the weighted interaction of a finite sequence of rings |
| [OneWaveAssembly](../OneWaveAssembly.lean) | Closing the feedback equation and counting a list with the specified binary parametrization |
| [OneWaveLayer](../OneWaveLayer.lean) | Logarithmic trace at the limiting circle, convergence and coupled inversion under the module's assumptions |
| [OneWaveRow](../OneWaveRow.lean) | Summing the interaction bounds along a row and controlling a fixed point |
| [OneWaveWedge](../OneWaveWedge.lean) | Interpolation and the real linear algebra behind the auxiliary corner argument |

In particular the PDE, the Bessel identities themselves, all Green kernel estimates, the geometric realization, and exclusion of arbitrary competing solids have not been formalized end to end. See the [mathematical ledger](../scratchpad/unconditional-round/343-one-wave.md) for the dependencies.
