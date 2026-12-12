# Numerical experiments for one incident plane wave

[Counterexample](../counterexample/README.md) · [Finite-list theorem](../finite-list/README.md) · [Interval and Lean checks](../verification/README.md)

For the proposed counterexample, start with the [two obstacle layouts](one_wave_setup.pdf) and their [far fields](one_wave_patterns.pdf). For the finite-list theorem, start with the [incident wave and receivers](finite_list_directions.pdf) and the [measurement instructions](#one-incident-wave-and-full-angular-coverage).

## One-wave construction and controls

The [illustrated walkthrough](../counterexample/one_wave_walkthrough.pdf) uses three separate planar layouts. The following commands use the 367-disk example in [one_wave_centers.csv](one_wave_centers.csv). Run from the repository root. We used Python 3.11.13, NumPy 2.4.6, SciPy 1.17.1, Matplotlib 3.10.9 and mpmath. The dense solves can take several minutes.

```sh
export OPENBLAS_NUM_THREADS=1
python numerics/one_wave_demo.py --save /tmp/one-wave-demo.npz
python numerics/one_wave_direct.py /tmp/one-wave-demo.npz
python numerics/one_wave_plots.py /tmp/one-wave-demo.npz
python numerics/one_wave_certificate_plot.py
```

The first solver uses translated cylindrical expansions to solve for the two central radius graphs, then fits each exterior field. The second solver independently fits the wave equation to the supplied geometry using direct evaluation. Its two forward problems have no matching constraint. The largest sampled complex differences in the two far fields were

| Solver | Angles | Central circles held fixed | Adjusted graphs |
|---|---:|---:|---:|
| Translated | 1,440 | 3.92e−4 | 3.55e−15 |
| Direct | 4,093 | 3.93e−4 | 1.28e−14 |

The peak far-field magnitude was about 31.86. The adjusted differences are at floating-point precision and can vary with the machine. This simulation does not certify equality. [Geometry and pressure](one_wave_setup.pdf) · [Reference radial profiles](one_wave_profile.pdf) · [Complex far fields](one_wave_patterns.pdf) · [Displacements and convergence](one_wave_verification.pdf)

The last command plots the exact center locations for the separate 500- and 1,790-disk calculations. It does not run the proof checker. [Layouts](one_wave_certified.pdf) · [Replay instructions and scope of the computer checks](../verification/README.md)

## Finite-list experiments

Appendix A of the [finite-list paper](../finite_list_short.pdf) gives the planar experiments below. Run the commands from the repository root. The reference environment used Python 3.11, NumPy 2.4.2, SciPy 1.17.0 and Matplotlib 3.10.8.

## One incident wave and full angular coverage

```sh
python numerics/finite_list_measurement.py
python numerics/finite_list_setup_field.py
```

In the opening figure the plane travels from left to right at wavenumber 1. The continuous ring represents all listening directions. The two angular curves give the real and imaginary parts of the complex far field. At 60 degrees the corrected scattered tone has amplitude 0.716 and peaks 0.488 cycles after the outgoing reference. The second script computes the pattern with interior point sources, checks the wall pressure at independent points, and compares the result with another discretization and the exact disk solution. [One plane wave, its angular pattern, and the tone heard at 60 degrees](finite_list_directions.pdf)

For the same obstacle and incident wave, the second script moves a full circle of receivers from radius 1 to 4 to 16. After correcting each scattered reading for spreading and travel time, the maximum difference from the limiting pattern at 721 angles falls from 0.121 to 0.0326 to 0.00828. [How the receiver circles approach the far field](finite_list_receiver_radii.pdf)

The disk has radius 0.45 and the wavenumber is 1. The incident and scattered pressure snapshots use the same source phase and scale. The angular plot gives the real and imaginary parts of the far field around the entire disk. [Fields and angular pattern](finite_list_measurement.pdf)

The second script also puts 5, 9, 17, or 33 microphones at radius 2 around the opening figure's obstacle. After subtracting the incident pressure, it expands the ring samples in angular Fourier modes and propagates them outward. With nine microphones the largest error against the point-source far field at 721 angles is about 0.0000029. [Pressure readings on a finite ring and the recovered far field](finite_list_ring.pdf)

Along the disk's 60-degree ray the numerical pressure peaks approach those predicted from its single far-field coefficient. The first script checks the complex relative error at the plotted radii between 10 and 20. [Experiment setup and pressure along one ray](finite_list_setup.pdf)

At the marked 60-degree receiver, two samples a quarter period apart recover the real and imaginary parts of the total field. The script prints both the total and incident fields at distance 10 and the corrected scattered readings at distances 10, 100 and 1,000. It checks the time samples, sound-soft wall condition, angular cutoff and far-field normalization. [One receiver through a cycle and at increasing distances](finite_list_range.pdf)

## Moving the disk with the source fixed

```sh
python numerics/finite_list_translation.py
```

The [translation figure](finite_list_translation.pdf) compares the centered disk with the same disk displaced downstream by a quarter wavelength. Its backscattered field reverses phase while its magnitude agrees at every angle. The script also evaluates the translated disk at fixed laboratory receivers on five rays and checks the convergence of their range-corrected readings.

## Disk and resonant annulus

```sh
python numerics/finite_list_disks.py
```

This regenerates the two disk-test panels, solves for the resonant outer radius and prints the exterior amplitude bound, the RMS field on the outer wall and the relative far-field difference at four angular cutoffs. It checks the finest-cutoff RMS values against direct evaluation at 2,048 angles. The uniform exterior bound follows analytically in the paper.

## Two obstacles compared with three

```sh
python numerics/finite_list_insert.py
python numerics/finite_list_insert.py --verify 1400 1900 2400
python numerics/finite_list_insert.py --verify 1680 2100 2580 --adapt
```

The first command draws the full geometry and central detail from the [stored geometry and incident wave](../scratchpad/counterexample_direct_far_candidate.json). The second recomputes the refinement table. In the output, the `independent` record's `relative_far_rms` and `wall_rms` give the two reported columns. The third command repeats the far-field calculation with a different boundary parametrization. Its final `far_relative` is the cross-check quoted below the table. The forward solves keep the geometry fixed and use dense complex matrices. The [original fit](../scratchpad/counterexample_direct_far_control.md) describes how the parameters were chosen.
