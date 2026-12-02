"""Replay the radius-32 guard and each coarse support used by the 276 polygon."""

import argparse
import csv
import re
import sys
from concurrent.futures import ProcessPoolExecutor
from contextlib import redirect_stdout
from fractions import Fraction as F
from importlib import import_module
from io import StringIO
from pathlib import Path
from unittest.mock import patch

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
coarse = import_module("186-list-two")
envelope = import_module("276-envelope")
RADIUS = F(461, 200)
BASELINE = F(4601, 2000)
FAR_RADIUS = F(58, 25)
STAGES = (
    ("right", coarse.RIGHT, ()),
    ("rear-oblique", coarse.REAR, ()),
    ("horizontal", coarse.HORIZONTAL, ("right", "rear-oblique")),
    ("left", coarse.LEFT, ("horizontal", "rear-oblique")),
    ("front-oblique", coarse.FRONT, ("horizontal", "right")),
    ("middle-rear", coarse.MIDDLE[0], ("horizontal", "rear-oblique", "front-oblique")),
    ("middle-front", coarse.MIDDLE[1], ("horizontal", "rear-oblique", "front-oblique")),
    (
        "final-right",
        coarse.FINAL_RIGHT,
        ("horizontal", "right", "middle-rear", "middle-front"),
    ),
    (
        "final-rear",
        coarse.FINAL_REAR,
        ("horizontal", "right", "middle-rear", "middle-front"),
    ),
)
FACETS = {name: facet for name, facet, _ in STAGES}


def check_stages():
    known = set()
    for name, facet, prerequisites in STAGES:
        assert set(prerequisites) <= known and name not in known
        x, y, cap = map(F, facet)
        assert cap > 0 and cap**2 > F(5, 2) ** 2 * (x * x + y * y)
        known.add(name)
    # Recover the exact strict clips used by 276, including the two middle faces.
    polygon = envelope.physical.roof.poly
    final = [
        FACETS[k]
        for k in (
            "final-right",
            "left",
            "horizontal",
            "final-rear",
            "front-oblique",
            "middle-rear",
            "middle-front",
        )
    ]
    clips = set(coarse.grid.reflected(final))
    assert clips <= set(polygon.OUTER) and set(polygon.OUTER) - clips == {
        (-1, 0, F(21, 4))
    }
    assert len(clips) == 12


def far_guard(radius):
    # The historical entry point evaluates precisely its module's active radius.
    with patch.object(coarse.outer, "RADIUS", radius):
        coarse.outer.certify_far_guard.cache_clear()
        assert coarse.outer.certify_far_guard(radius)


def check_one(task):
    radius, (name, facet, parents) = task
    multipliers = tuple(
        sorted(set(coarse.jets.LAM) | {F(x) for x in (9, 11, 14, 18, 28, 36, 64)})
    )
    guards = coarse.grid.reflected([FACETS[k] for k in parents])
    coarse.walls.wall.verify_constants()
    method = "real-phase" if radius > BASELINE and name == "left" else "scalar"
    with redirect_stdout(StringIO()) as transcript:
        if method == "real-phase":
            coarse.walls.certify_annulus(radius, facet, guards, ranked="adaptive")
        else:
            assert coarse.jets.certify_annulus(
                radius,
                facet,
                max_depth=12,
                box_limit=250000,
                guards=guards,
                multipliers=multipliers,
            )
    levels = [
        tuple(map(int, match))
        for match in re.findall(
            r"level (\d+), (\d+) boxes, (\d+) unresolved", transcript.getvalue()
        )
    ]
    assert [level for level, _, _ in levels] == list(range(len(levels))) and levels[-1][
        2
    ] == 0
    return (name, method, sum(n for _, n, _ in levels), levels[-1][0])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--radius", type=F, default=RADIUS)
    p.add_argument("--facet", choices=FACETS)
    p.add_argument("--radial-only", action="store_true")
    args = p.parse_args()
    assert 0 < args.radius <= FAR_RADIUS
    check_stages()
    far_guard(FAR_RADIUS)
    if args.radial_only:
        return
    tasks = [
        (args.radius, s) for s in STAGES if args.facet is None or args.facet == s[0]
    ]
    with ProcessPoolExecutor(args.jobs) as pool:
        records = list(pool.map(check_one, tasks))
    if args.radius in (RADIUS, BASELINE):
        with (here / "307-coarse-supports.tsv").open() as stream:
            saved = {
                r["guard"]: (r["method"], int(r["polar_boxes"]), int(r["depth"]))
                for r in csv.DictReader(stream, delimiter="\t")
                if F(r["native_radius"]) == args.radius
            }
        assert saved.keys() == FACETS.keys()
        for name, method, n, depth in records:
            assert (method, n, depth) == saved[name]
    for row in records:
        print(*row, sep="\t")
    print(
        f"{len(records)} conditional guards passed at {args.radius} on {sum(r[2] for r in records)} polar boxes."
    )


if __name__ == "__main__":
    main()
