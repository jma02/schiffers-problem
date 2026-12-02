"""Check the two-mode comparison on both axial slabs up to native radius 2.30."""

import sys
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
curve = import_module("287-fitted-curve")
slabs = import_module("288-axial-caps")
grid = import_module("281-local-lifts")


def polygon(radius, lift):
    curve.wall.guard.configure()
    # At 2.30 the lowest ordinate bands have the extra inner rectangles of 288.
    left = -slabs.axial.SIDE_CAP[-1] - (F(1, 64) if radius == slabs.HIGH else 0)
    right = slabs.axial.SIDE_CAP[1] + slabs.OFFSETS[radius][1]
    tip = slabs.axial.SIDE_CAP[1] + slabs.OFFSETS[slabs.LOW][1]
    start = curve.KNOTS[0]
    nodes = set(curve.cuts()) | {tip}
    nodes.update(F(i, 8) for i in range((8 * start).__ceil__(), (8 * tip).__floor__() + 1))
    rows = [(-1, 0, -left), (1, 0, right)]
    rows.extend((u, v, curve.wall.WIDE * c) for u, v, c in curve.wall.guard.ORIGINAL_ROWS())
    for x in sorted(nodes):
        y, slope, _ = curve.graph(x)
        rows.append((-slope, 1, y - slope * x + lift))
    assert all(c > 0 and c * c > radius**2 * (u * u + v * v) for u, v, c in rows)
    return left, right, rows


def verify(radius, lift, mesh, threshold, expected_cells):
    left, right, rows = polygon(radius, lift)
    # Each call has different facets. Bypass the cached entry for the base polygon.
    with (
        patch.object(grid, "RIGHT", right),
        patch.object(grid.joined, "LEFT", left),
        patch.object(grid.joined, "rows", lambda *args: rows),
    ):
        cells = grid.moments.__wrapped__(F(0), mesh)
    assert len(cells) == expected_cells
    certificate = grid.positive_odd(cells, mesh, threshold)
    assert certificate is not None, (radius, lift, mesh, threshold)
    bits, minimum = certificate
    print(f"kR={radius}, lift={lift}, grid=1/{mesh}, odd threshold={threshold}, "
          f"cells={len(cells)}, witness exponent={bits}, minimum integer row sum={minimum}")


if __name__ == "__main__":
    verify(slabs.LOW, F(0), 48, F(1), 68252)
    verify(slabs.HIGH, F(0), 64, F(32769, 32768), 121489)
    verify(slabs.HIGH, F(1, 32768), 64, F(1), 121490)
