# Schiffer's Problem

Research notes and numerical experiments on inverse obstacle scattering:
can finitely many incident plane waves at one fixed frequency determine an
obstacle from its far-field patterns?

- [Problem setup](problem_setup.pdf)
- [Research notes and reproduction instructions](scratchpad/README.md)

The notes report partial results, not a general proof or counterexample.

Latest result: [one wave identifies every planar sound-soft reference with
\(kR<0.92\)](scratchpad/quantitative-trace.md), among all admissible
sound-soft rivals. Reproduce its exact rational certificate with
`python3 -I scratchpad/quantitative_m2_cert.py` (standard library only).

For a quick check with no third-party dependencies, run
`python3 -I scratchpad/experiment.py` from the repository root.
For the experiments that use NumPy and SciPy, install the pinned
dependencies with `python3 -m pip install -r requirements.txt` in a
Python 3.10 virtual environment.
