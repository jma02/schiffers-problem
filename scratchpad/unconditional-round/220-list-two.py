"""Check the 2.365 seven-face list bound and a six-mode outward comparison."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from contextlib import redirect_stdout
from fractions import Fraction as F
from functools import lru_cache
from importlib import import_module
from io import StringIO
import re
from pathlib import Path
import json
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
base = import_module("214-list-two")
fitted = import_module("208-fitted-polygon")
trained = import_module("216-shared-supports")
RADIUS = F(473, 200)
COARSE = [(1, 0, 10.5), (-1, 0, 32), (0, 1, 7)]
SMALL = {(0, 1), (0, 8), (1, 3)} | {(1, j) for j in range(8, 14)}
NORMAL_BANK = base.proof.bank
WEIGHTS = json.loads(Path(__file__).with_name("220-weights.json").read_text())


def configure(refined):
    if refined:
        fitted.configure()
    else:
        base.proof.w = base.proof.polygon.walls
    base.RADIUS = base.proof.polygon.RADIUS = RADIUS
    NORMAL_BANK.cache_clear()
    rows = WEIGHTS["refined" if refined else "base"]

    @lru_cache(maxsize=64)
    def bank(radius, nx, ny):
        return trained.augment(radius, NORMAL_BANK(radius, nx, ny),
                               rows.get(f"{nx:g},{ny:g}", ()))

    base.proof.bank = bank


def cone_guards(polygon, facet):
    nx, ny, cap = facet
    return [(cap*x-c*nx, cap*y-c*ny, base.previous.PAD)
            for x, y, c in base.reflected(polygon) if (x, y, c) != facet]


def pre_enclosure():
    # The strict radius-32 guard already gives the rear side of this rectangle.
    configure(False)
    for i in (0, 2):
        facet = COARSE[i]
        base.proof.certify_support(RADIUS, facet, cone_guards(COARSE, facet))


def verify(task):
    face, strip, part = task
    refined = face <= 2 and not (face == 1 and strip <= 2)
    configure(refined)
    if (face, strip) in SMALL:
        facet = base.FACETS[face]
        guards = cone_guards(base.FACETS, facet) + [(1, 0, 10.5), (0, 1, 7), (0, -1, 7)]
        cuts, axis = ((base.previous.AXIAL_CUTS, (0, 1)) if face == 0
                      else (base.OBLIQUE_CUTS, (1, 0)))
        lower, upper = cuts[strip:strip+2]
        ux, uy = axis
        if lower is not None:
            guards.append((-ux, -uy, -lower + base.previous.PAD))
        if upper is not None:
            guards.append((ux, uy, upper + base.previous.PAD))
        if part is not None:
            guards.extend([(-1, 0, -6-part/8 + base.previous.PAD),
                           (1, 0, 6+(part+1)/8 + base.previous.PAD)])
        with redirect_stdout(StringIO()) as output:
            base.proof.certify_support(RADIUS, facet, guards)
        levels = re.findall(r"level (\d+), (\d+) boxes, (\d+) unresolved", output.getvalue())
        assert levels and int(levels[-1][2]) == 0
        result = face, strip, int(levels[-1][0]), sum(int(row[1]) for row in levels)
    else:
        result = base.certify_face((face, strip))
    part_label = "" if part is None else f", part {part}"
    print(f"face {face}, strip {strip}{part_label}, order {24 if refined else 16}, "
          f"depth {result[2]}, {result[3]} boxes", flush=True)
    return result


def stretch_limitation():
    trial = import_module("207-inner-modes")
    caps = base.offset_polygon((F(13, 32), F(1, 8), F(5, 32), F(5, 32),
                                F(7, 32), F(1, 16), -F(1, 4)))
    points, triangles, free, scale = trial.mesh(base.reflected(caps), None, 32, 32)
    terms = list(trial.local_data(points, triangles))
    values = trial.choose_trials(terms, free, scale, 6)
    trial.verify(terms, values, 6, scale, F(99, 100))
    print(f"Six modes below 0.990 on {len(triangles)} inscribed triangles.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--face", type=int, choices=range(7))
    parser.add_argument("--strip", type=int)
    parser.add_argument("--part", type=int, choices=range(8))
    parser.add_argument("--stretch-limitation", action="store_true")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    if args.stretch_limitation:
        stretch_limitation()
        sys.exit()
    all_tasks = ([(face, 0) for face in range(2, 7)]
                 + [(1, j) for j in range(len(base.OBLIQUE_CUTS)-1)]
                 + [(0, j) for j in range(len(base.previous.AXIAL_CUTS)-1)])
    if args.part is not None and (args.face, args.strip) != (1, 8):
        parser.error("--part applies to face 1, strip 8")
    tasks = [(i, j, part) for i, j in all_tasks
             for part in (range(8) if (i, j) == (1, 8) else (None,))
             if (args.face is None or i == args.face) and (args.strip is None or j == args.strip)
             and (args.part is None or args.part == part)]
    if not tasks or (args.strip is not None and args.face not in (0, 1)):
        parser.error("invalid face and strip")
    base.proof.w.wall.verify_constants()
    if args.face is None:
        assert base.previous.native.previous.far.certify_far_guard(RADIUS)
        base.certify_spectrum(16)
    if any(task[:2] in SMALL for task in tasks):
        pre_enclosure()
    if args.jobs == 1:
        for task in tasks:
            verify(task)
    else:
        with ProcessPoolExecutor(args.jobs) as pool:
            list(pool.map(verify, tasks))
    if args.face is None:
        print(f"At most two candidates through native electrical radius {RADIUS}.")
