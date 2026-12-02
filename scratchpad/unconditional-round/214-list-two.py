"""The rebalanced seven supports at electrical radius 2.36."""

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
proof = import_module("208-conditional-monopole")
previous = import_module("206-contact-cones")
reflected = previous.native.previous.grid.reflected
RADIUS = F(59, 25)


def offset_polygon(offsets):
    assert len(offsets) == len(previous.FACETS)
    return [(nx, ny, cap + offset)
            for (nx, ny, cap), offset in zip(previous.FACETS, offsets)]


FACETS = offset_polygon((5/32, 0, 1/32, 1/32, 3/32, -1/16, -1/4))
OBLIQUE_CUTS = (None, 2, 3, 3.5, 4, 4.5, 5, 5.5, 6, 7, 8, 10, 12, 16, None)


def certify_face(task):
    face, strip = task
    nx, ny, cap = facet = FACETS[face]
    guards = [(cap*x - h*nx, cap*y - h*ny, previous.PAD)
              for x, y, h in reflected(FACETS) if (x, y, h) != facet]
    if face in (0, 1):
        cuts, axis = (previous.AXIAL_CUTS, (0, 1)) if face == 0 else (OBLIQUE_CUTS, (1, 0))
        ux, uy = axis
        low, high = cuts[strip:strip+2]
        if low is not None:
            guards.append((-ux, -uy, -low + previous.PAD))
        if high is not None:
            guards.append((ux, uy, high + previous.PAD))
    proof.polygon.RADIUS = RADIUS  # Used to choose multipliers only.
    with redirect_stdout(StringIO()) as output:
        proof.certify_support(RADIUS, facet, guards)
    levels = re.findall(r"level (\d+), (\d+) boxes, (\d+) unresolved", output.getvalue())
    assert levels and int(levels[-1][2]) == 0
    return face, strip, int(levels[-1][0]), sum(int(line[1]) for line in levels)


def certify_spectrum(mesh):
    spectral = import_module("205-symmetric-count")
    counts, cells = spectral.count(FACETS, F(1, mesh), F(1))
    assert sum(counts) <= 5
    print(f"Even and odd upper counts {counts}, {cells} upper-half cells.", flush=True)


def check_outward_polygon():
    # One-sided cap increases leave an actual sixth mode, independently of
    # how accurately one counts by a cut-cell upper estimate.
    trial = import_module("207-inner-modes")
    caps = offset_polygon((1/4, 0, 1/16, 1/16, 1/8, 0, 0))
    points, triangles, free, scale = trial.mesh(reflected(caps), None, 32, 32)
    terms = list(trial.local_data(points, triangles))
    values = trial.choose_trials(terms, free, scale, 6)
    threshold = F(999, 1000)
    trial.verify(terms, values, 6, scale, threshold)
    print(f"Six modes strictly below {threshold} on {len(triangles)} inscribed triangles.", flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--mesh", type=int, choices=(16, 20), default=16)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--face", type=int, choices=range(len(FACETS)))
    group.add_argument("--spectrum", action="store_true")
    group.add_argument("--outward-polygon", action="store_true")
    parser.add_argument("--strip", type=int, choices=range(len(previous.AXIAL_CUTS)-1))
    args = parser.parse_args()
    if args.strip is not None and args.face not in (0, 1):
        parser.error("--strip requires --face 0 or --face 1")
    if args.face == 1 and args.strip is not None and args.strip >= len(OBLIQUE_CUTS) - 1:
        parser.error("strip outside the oblique face")
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    if args.outward_polygon:
        check_outward_polygon()
        sys.exit()
    proof.w.wall.verify_constants()
    if args.face is None:
        certify_spectrum(args.mesh)
        if args.spectrum:
            sys.exit()
        assert previous.native.previous.far.certify_far_guard(RADIUS)
    tasks = [(i, 0) for i in range(2, len(FACETS))]
    tasks.extend((1, s) for s in range(len(OBLIQUE_CUTS) - 1))
    tasks.extend((0, s) for s in range(len(previous.AXIAL_CUTS) - 1))
    tasks = [(i, s) for i, s in tasks if (args.face is None or i == args.face)
             and (args.strip is None or s == args.strip)]
    if args.jobs == 1:
        for task in tasks:
            print("face, strip, depth, boxes:", *certify_face(task), flush=True)
    else:
        with ProcessPoolExecutor(args.jobs) as pool:
            futures = [pool.submit(certify_face, task) for task in tasks]
            for future in as_completed(futures):
                print("face, strip, depth, boxes:", *future.result(), flush=True)
    if args.face is None:
        print(f"At most two candidates for kR <= {RADIUS}.", flush=True)
