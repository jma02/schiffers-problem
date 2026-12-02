"""Verify two-mode enclosures with finite or infinite axial wings."""

import sys
from fractions import Fraction as F
from importlib import import_module
from itertools import pairwise
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
curve = import_module("271-inward-curve")
wall = curve.shifted
spectral = wall.guard.roof.poly.spectrum
GRID = 32
MESH = F(1, GRID)
FULL_CELL = (F(1), F(1, 2), F(1, 2))


def tangent_rows(right_gridline=False):
    wall.guard.configure()
    rows = wall.guard.ORIGINAL_ROWS()
    left, right = -wall.WIDE * rows[0][2], wall.WIDE * rows[14][2]
    if right_gridline:
        right = F((right*GRID).__ceil__(), GRID)
    nodes = sorted({left, right, *curve.cuts(),
                    *(F(j, 8) for j in range(-44, 55) if left < F(j, 8) < right)})
    tangents = []
    for x in nodes:
        y, slope, _ = curve.graph(x)
        tangents.append((-slope, F(1), y - slope*x))
    for l, r in pairwise(nodes):
        mid = (l + r)/2
        y, slope, second = curve.graph(mid)
        assert second <= 0 and min(curve.graph(t)[0] for t in (l, r)) > 0
        for t in (l, r):
            dx = t-mid
            assert curve.graph(t)[:2] == (y + slope*dx + second*dx**2/2, slope + second*dx)
    return left, right, tangents


def bounds(moments, neumann_ends=()):
    moments = dict(sorted(moments.items()))
    even, seam = spectral.upper_system(moments, MESH, F(1))
    indices = {p: i for i, p in enumerate(moments)}
    for x, width in neumann_ends:
        for j in range(width):
            # Omit the single exterior horizontal edge at a full end cell.
            assert moments[x, j] == FULL_CELL
            i = indices[x, j]
            even[i][i] -= 2 * spectral.SCALE
    odd = [row.copy() for row in even]
    for i, weight in seam:
        odd[i][i] += weight
    return [spectral.fitted.inertia_bound(matrix, spectral.SAFETY) for matrix in (even, odd)]


def full_axis():
    left, right, tangents = tangent_rows()
    moments = spectral.upper_moments([(-1, 0, -left), (1, 0, right), *tangents], MESH)
    assert len(moments) == 30580 and bounds(moments) == [2, 0]
    print(f"Full preliminary axial span: at most two modes on {len(moments)} cells.")


def enlarged_front():
    left, right, tangents = tangent_rows(right_gridline=True)
    moments = spectral.upper_moments([(-1, 0, -left), (1, 0, right), *tangents], MESH)
    added = [(-1, 0, -F(3, 2)), (1, 0, F(3)),
             *((a, b, c + F(1, 64)) for a, b, c in tangents)]
    # The central endpoints are grid lines. Each replacement contains the old slice.
    moments.update(spectral.upper_moments(added, MESH))
    for i in range(19*GRID//4, int(right*GRID)):
        for j in range(19*GRID//8):
            moments[i, j] = FULL_CELL
    assert len(moments) == 31018 and bounds(moments) == [2, 0]
    print(f"Raised central wall and the 19/8-high forward wing: at most two modes on {len(moments)} cells.")


def infinite_strip():
    left, right, tangents = tangent_rows()
    moments = spectral.upper_moments([(-1, 0, -left), (1, 0, right), *tangents], MESH)
    cut = 12 * GRID
    width = 47  # half-width 47/32, in cells
    assert -F(cut, GRID) < left < right < F(cut, GRID)
    for i in range(-cut, cut):
        for j in range(width):
            moments[i, j] = FULL_CELL
    counts = bounds(moments, [(-cut, width), (cut-1, width)])
    assert len(moments) == 50754 and counts == [2, 0]
    print(f"Infinite axial strip of half-width 47/32: at most two modes, {len(moments)} core cells.")


if __name__ == "__main__":
    full_axis()
    enlarged_front()
    infinite_strip()
