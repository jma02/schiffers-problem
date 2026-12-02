"""Verify the two-candidate bound on seven support cones at native radius 2.355."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import redirect_stdout
from fractions import Fraction as F
from importlib import import_module
from io import StringIO
from pathlib import Path
import re
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
native = import_module("206-contact-cones")
energy = import_module("208-conditional-monopole")
spectrum = import_module("205-symmetric-count")
RADIUS = F(471, 200)
FACETS = [(x, y, h + (1 / 8 if i == 4 else 0))
          for i, (x, y, h) in enumerate(native.FACETS)]


def certify_support(job):
    face, strip = job
    nx, ny, cap = facet = FACETS[face]
    guards = [(cap * x - c * nx, cap * y - c * ny, native.PAD)
              for x, y, c in native.native.previous.grid.reflected(FACETS) if (x, y, c) != facet]
    if face == 0:
        low, high = native.AXIAL_CUTS[strip:strip + 2]
        if low is not None:
            guards.append((0, -1, -low + native.PAD))
        if high is not None:
            guards.append((0, 1, high + native.PAD))
    energy.polygon.RADIUS = RADIUS  # Used to choose additional dual multipliers.
    output = StringIO()
    with redirect_stdout(output):
        energy.certify_support(RADIUS, facet, guards)
    levels = re.findall(r"level (\d+), (\d+) boxes, (\d+) unresolved", output.getvalue())
    assert levels and int(levels[-1][2]) == 0
    return face, strip, int(levels[-1][0]), sum(int(level[1]) for level in levels)


def certify_spectrum():
    counts, cells = spectrum.count(FACETS, F(1, 14), F(1))
    assert sum(counts) <= 5
    print(f"{cells} upper-half cells, at most {counts} even and odd modes through one.", flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--face", type=int, choices=range(len(FACETS)))
    parser.add_argument("--strip", type=int, choices=range(len(native.AXIAL_CUTS) - 1))
    parser.add_argument("--spectrum", action="store_true")
    args = parser.parse_args()
    if args.strip is not None and args.face != 0:
        parser.error("--strip requires --face 0")
    if args.spectrum and args.face is not None:
        parser.error("--spectrum takes no face")
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    energy.w.wall.verify_constants()
    if args.spectrum:
        certify_spectrum()
        sys.exit()
    if args.face is None:
        assert native.native.previous.far.certify_far_guard(RADIUS)
        certify_spectrum()
    jobs = [(i, 0) for i in range(1, len(FACETS))]
    jobs.extend((0, s) for s in range(len(native.AXIAL_CUTS) - 1))
    if args.face is not None:
        jobs = [(i, s) for i, s in jobs if i == args.face and (args.strip is None or s == args.strip)]
    if args.jobs == 1:
        for job in jobs:
            print("face, strip, depth, boxes:", *certify_support(job), flush=True)
    else:
        with ProcessPoolExecutor(args.jobs) as pool:
            futures = [pool.submit(certify_support, job) for job in jobs]
            for future in as_completed(futures):
                print("face, strip, depth, boxes:", *future.result(), flush=True)
    if args.face is None:
        print(f"Every candidate lies in the five-mode polygon for kR <= {RADIUS}.", flush=True)
