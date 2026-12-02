"""Certify a pair of opposite support contacts for each possible planar rival."""

import sys
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from importlib import import_module
from math import isqrt
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
grid = import_module("178-cut-cells")
fitted = import_module("177-fitted-grid")
previous = import_module("214-list-two")
OUTER = grid.reflected(previous.FACETS)
BOUND = F(31, 10)
MAX_RADIUS = F(1105, 128)
AXES = [(1, 0), (0, 1)] + [
    (x, sign * y)
    for x, y in (
        (1, 1),
        (2, 1),
        (1, 2),
        (4, 1),
        (3, 2),
        (2, 3),
        (1, 4),
        (1, 8),
        (1, 16),
        (1, 32),
        (1, 64),
        (1, 128),
        (2, 5),
    )
    for sign in (1, -1)
]


def signed_cuts(axes, distance):
    for x, y in axes:
        # Outward rounding enlarges both half-planes.
        upper_norm = F(isqrt((x * x + y * y) * 10**12 - 1) + 1, 10**6)
        yield tuple((s * x, s * y, distance * upper_norm) for s in (1, -1))


def opposite_contacts():
    vertices = fitted.polygon_vertices(OUTER)
    assert max(x * x + y * y for x, y in vertices) == MAX_RADIUS**2
    assert set(AXES) == {(x, -y) if x else (0, 1) for x, y in AXES}
    cuts = list(signed_cuts(AXES, BOUND))
    depths = Counter()

    def check(rows, depth):
        if depth >= 2:
            count, _ = grid.cut_count(rows, F(1, 6))
            if count <= 2:
                depths[depth] += 1
                return
        if depth == len(cuts):
            raise ValueError("a signed enclosure still admits a third mode")
        options = cuts[depth]
        if depth == 1:
            # Reflect the entire configuration if the negative y cut was chosen.
            options = options[:1]
        for row in options:
            check(rows + [row], depth + 1)

    check(OUTER, 0)
    print(
        f"{len(AXES)} possible axes, {sum(depths.values())} terminal enclosures, "
        f"largest depth {max(depths)}. Every terminal count is at most two."
    )
    angle = F(1, 12)
    transverse = F(81, 10)
    assert MAX_RADIUS**2 - BOUND**2 < transverse**2
    assert BOUND * (1 - angle**2 / 2) - transverse * angle > F(12, 5)
    print(
        "Both supporting distances exceed 3.10 on a listed axis and 2.40 "
        "throughout a centered angle interval of length 1/6 radian."
    )


def three_mode_example():
    """An inscribed domain with three modes but short projection in every axis."""
    from itertools import pairwise

    fem = import_module("207-inner-modes")
    radius = F(33, 10)
    # Forward half-strip plus the rear half of a disk. Chords inscribe its rear cap.
    points = []
    for i in range(-12, 13):
        t = F(i, 12)
        points.append(
            (-radius * (1 - t * t) / (1 + t * t), radius * 2 * t / (1 + t * t))
        )
    rows = OUTER + [(0, 1, radius), (0, -1, radius)]
    for (x, y), (u, v) in pairwise(points):
        nx, ny = y - v, u - x
        rows.append((nx, ny, nx * x + ny * y))
    points, triangles, free, scale = fem.mesh(rows, None, 32, 30)
    terms = list(fem.local_data(points, triangles))
    trials = fem.choose_trials(terms, free, scale, 3)
    threshold = F(199, 200)
    fem.verify(terms, trials, 3, scale, threshold)
    print(
        f"Three independent Dirichlet trials below {threshold} "
        f"on {len(triangles)} inscribed triangles."
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--example",
        action="store_true",
        help="also check the variational limit of the argument",
    )
    args = parser.parse_args()
    opposite_contacts()
    if args.example:
        three_mode_example()
