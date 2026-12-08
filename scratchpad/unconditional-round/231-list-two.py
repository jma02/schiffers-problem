"""Check the seven supporting directions and their spectral enclosure at kR=2.367."""

import re
import sys
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from contextlib import redirect_stdout
from fractions import Fraction as F
from importlib import import_module
from io import StringIO
from itertools import pairwise
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
previous = import_module("220-list-two")
spectrum = import_module("205-symmetric-count")
RADIUS = F(2367, 1000)
FACETS = [
    (x, y, F(cap) * F(257, 256) + (F(1, 32) if index in (2, 4) else 0))
    for index, (x, y, cap) in enumerate(previous.base.FACETS)
]
DILATIONS = (F(9, 8), F(33, 32), F(1))
RECTANGLE = [(1, 0, 10.5), (0, 1, 7), (0, -1, 7)]
DIRECT_CUTS = {
    2: (None, -1, 0, 0.5, 1, 2, None),
    3: (None, 0, 2, 3, 4, 5, None),
    4: (None, -3, -2, -1, 0, 1, None),
    5: (None, -5, -4, -3, None),
}
LAYERS = (
    {0: (None, 1, 2, 3, None), 1: (None, 4, 5, 6, 7, 8, None)},
    {0: (None, 0.5, 1, 1.5, 2, 2.5, 3, None), 1: (None, 3, 4, 5, 6, 7, 8, None)},
    {
        0: (None, *(i / 4 for i in range(1, 17)), None),
        1: (None, *(i / 4 for i in range(9, 33)), None),
    },
)


def dilated_rows(factor):
    result = []
    for x, y, cap in FACETS:
        height = float(factor * cap)
        assert F(height) == factor * cap
        result.append((x, y, height))
    return result


def panels():
    pieces = []
    for level, cuts in enumerate(LAYERS):
        # Four of the final faces have a direct proof on the whole rectangle.
        # Include all faces on the preceding dilations to keep each step independent.
        for face in range(7) if level < 2 else (0, 1, 6):
            for left, right in pairwise(cuts.get(face, (None, None))):
                pieces.append((level, face, left, right))
    for face, cuts in DIRECT_CUTS.items():
        pieces.extend((3, face, left, right) for left, right in pairwise(cuts))
    return pieces


def check_piece(task, final_scale=F(1), prior_enclosure=False, max_depth=15):
    level, face, left, right = task
    previous.RADIUS = RADIUS
    previous.configure(True)
    direct = level == 3
    rows = dilated_rows(F(1) if direct else DILATIONS[level])
    facet = rows[face]
    outer = (
        RECTANGLE
        if direct or level == 0
        else previous.base.reflected(dilated_rows(DILATIONS[level - 1]))
    )
    if direct and prior_enclosure:
        # All faces at level 1 are certified before the final enclosure deduction.
        outer = previous.base.reflected(dilated_rows(DILATIONS[1]))
    guards = previous.cone_guards(rows, facet) + outer
    if level >= 2 and final_scale != 1:
        # Uniform dilation preserves the maximizing-face cone in the original guards.
        nx, ny, height = facet
        relaxed = F(height) * final_scale
        assert F(float(relaxed)) == relaxed
        facet = (nx, ny, float(relaxed))
    x, y = (0, 1) if face == 0 else (1, 0)
    if left is not None:
        guards.append((-x, -y, -left + 2**-20))
    if right is not None:
        guards.append((x, y, right + 2**-20))
    with redirect_stdout(StringIO()) as output:
        previous.base.proof.certify_support(RADIUS, facet, guards, max_depth=max_depth)
    levels = re.findall(
        r"level (\d+), (\d+) boxes, (\d+) unresolved", output.getvalue()
    )
    assert levels and levels[-1][-1] == "0"
    boxes = sum(int(row[1]) for row in levels)
    guard_description = f", prior enclosure {DILATIONS[1]}" if direct and prior_enclosure else ""
    scale_description = f", final scale {final_scale}" if level >= 2 and final_scale != 1 else ""
    print(
        f"stage {level}, face {face}, strip {(left, right)}, "
        f"{boxes} boxes, depth {levels[-1][0]}{guard_description}{scale_description}",
        flush=True,
    )
    return boxes


def check_spectrum():
    # The true disk is strictly inside every tested supporting line.
    assert all(
        cap > 0 and cap**2 > RADIUS**2 * (F(x) ** 2 + F(y) ** 2) for x, y, cap in FACETS
    )
    counts, cells = spectrum.count(FACETS, F(1, 18), F(1))
    assert (counts, cells) == ([3, 2], 18169)
    print(f"{cells} upper-half cells, even/odd upper counts {counts}.", flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    independent = parser.add_mutually_exclusive_group()
    independent.add_argument("--spectrum", action="store_true")
    independent.add_argument("--opposite-supports", action="store_true")
    independent.add_argument("--rival-radius", action="store_true")
    parser.add_argument("--stage", type=int, choices=range(4))
    parser.add_argument("--face", type=int, choices=range(7))
    options = parser.parse_args()
    previous.RADIUS = RADIUS
    if options.jobs < 1:
        parser.error("--jobs must be positive")
    if options.spectrum:
        check_spectrum()
        sys.exit()
    if options.opposite_supports:
        opposite = import_module("219-opposite-supports")
        opposite.OUTER = opposite.grid.reflected(FACETS)
        opposite.MAX_RADIUS *= F(257, 256)
        opposite.opposite_contacts()
        sys.exit()
    if options.rival_radius:
        disks = import_module("221-two-disks")
        disks.certify(options.jobs, RADIUS, F(3807, 1000))
        sys.exit()
    tasks = [
        task
        for task in panels()
        if (options.stage is None or task[0] == options.stage)
        and (options.face is None or task[1] == options.face)
    ]
    if not tasks:
        parser.error("no pieces have this stage and face")
    full = options.stage is None and options.face is None
    if full:
        previous.base.proof.w.wall.verify_constants()
        assert previous.base.previous.native.previous.far.certify_far_guard(RADIUS)
        previous.pre_enclosure()
        check_spectrum()
    with ProcessPoolExecutor(options.jobs) as pool:
        total = sum(pool.map(check_piece, tasks))
    print(f"Closed {len(tasks)} pieces on {total} polar boxes.", flush=True)
