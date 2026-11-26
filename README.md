# Schiffer's Problem

Research notes and numerical experiments on inverse obstacle scattering:
can finitely many incident plane waves at one fixed frequency determine an
obstacle from its far-field patterns?

- [Problem setup](problem_setup.pdf)
- [Research notes and reproduction instructions](scratchpad/README.md)

The notes report partial results, not a general proof or counterexample.

In the plane, one prescribed traveling wave at any positive frequency
identifies a sound-soft obstacle known to be a finite intersection of
disks. The centers, radii and number of disks are all unknown.
[Proof for arbitrary disk intersections](scratchpad/one-wave-for-intersections-of-planar-disks.md)

For an open dense set of finite lists of planar convex obstacles, the
same pairwise distinction holds even if each entry varies throughout
a small Hausdorff neighborhood. All frequencies and incident directions
share the same neighborhoods, and the perturbed obstacles may have corners.
[Uniform finite-list separation](scratchpad/hausdorff-neighborhoods-separated-by-one-wave-at-all-frequencies.md)

Finitely many isolated nonanalytic wall points suffice for a deterministic
selection rule on the full sound-soft one-wave list. The proof allows
disconnected and nonconvex obstacles of arbitrary size.
[Geometric selection rules](scratchpad/finite-ellipsoid-contacts-order-connected-candidates.md)

Through every smooth obstacle there is an inward deformation whose
sufficiently small nonzero parameters all give one-wave uniqueness
at every frequency and incidence. The deformation can preserve the
obstacle's minimum-volume enclosing ellipsoid.
[Proof and rival regularity](scratchpad/isolated-marks-and-singleton-one-wave-lists.md)

In the plane, one wave identifies every sound-soft reference contained in
a disk with \(kR<0.92\) among all admissible sound-soft rivals.
[Small-reference proof](scratchpad/quantitative-trace.md). Reproduce its exact rational certificate with
`python3 -I scratchpad/quantitative_m2_cert.py` (standard library only).

For a quick check with no third-party dependencies, run
`python3 -I scratchpad/experiment.py` from the repository root.
For the experiments that use NumPy and SciPy, install the pinned
dependencies with `python3 -m pip install -r requirements.txt` in a
Python 3.10 virtual environment.
