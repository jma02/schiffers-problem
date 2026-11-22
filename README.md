# Schiffer's Problem

Research notes and numerical experiments on inverse obstacle scattering:
can finitely many incident plane waves at one fixed frequency determine an
obstacle from its far-field patterns?

- [Problem setup](problem_setup.pdf)
- [Research notes and reproduction instructions](scratchpad/README.md)
- [Ansh Desai's research notes and experiments](Schiffer_Ansh/README.md),
  including [bounds on the number of compatible sound-soft obstacles](Schiffer_Ansh/scratchpad/soft-fiber-binary-bound.md)
  and [one-wave uniqueness at small capacitary radius](Schiffer_Ansh/scratchpad/uniform-soft-capacitary-radius.md).

The notes report partial results, not a general proof or counterexample.

For a quick check with no third-party dependencies, run
`python3 -I scratchpad/experiment.py` from the repository root.
For the experiments that use NumPy and SciPy, install the pinned
dependencies with `python3 -m pip install -r requirements.txt` in a
Python 3.10 virtual environment.
