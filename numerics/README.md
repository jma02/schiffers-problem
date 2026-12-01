# Reproducing the finite-list experiments

Appendix A of the [short paper](../finite_list_short.pdf) gives the planar experiments below. Run the commands from the repository root. The reference environment used Python 3.11, NumPy 2.4.2, SciPy 1.17.0 and Matplotlib 3.10.8.

## One incident wave and full angular coverage

```sh
python numerics/finite_list_measurement.py
```

The [opening figure](finite_list_measurement.pdf) shows the incident and scattered pressure at the same source phase and on the same scale. The disk has radius 0.45. The circle of radius 10 marks all observation directions, and the two curves give the limiting real and imaginary parts at each angle. A [second figure](finite_list_range.pdf) shows the total pressure around the disk, the total pressure heard over one period at the marked 60-degree receiver, and the range-corrected complex readings along that ray. Two samples a quarter period apart recover the real and imaginary parts of the total field. The script prints both the total and incident fields at distance 10 and the corrected readings at distances 10, 100 and 1,000. It checks the time samples, sound-soft wall condition, angular cutoff and far-field normalization.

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
