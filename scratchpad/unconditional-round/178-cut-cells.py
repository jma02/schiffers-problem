"""Verified spectral count using grid differences weighted at polygon edges."""

import argparse
from fractions import Fraction as F
from importlib import util
from math import floor, lcm
from pathlib import Path

spec = util.spec_from_file_location("grid", Path(__file__).with_name("163-grid.py"))
grid = util.module_from_spec(spec)
spec.loader.exec_module(grid)
DENOMINATOR = 2**16


def clip(vertices, a, b, c):
    """Intersect a counterclockwise polygon with a*x+b*y <= c."""
    result = []
    if not vertices:
        return result
    last = vertices[-1]
    before = a * last[0] + b * last[1] - c
    for point in vertices:
        after = a * point[0] + b * point[1] - c
        if (before > 0 and after < 0) or (before < 0 and after > 0):
            t = before / (before - after)
            result.append(tuple(x + t * (y - x) for x, y in zip(last, point)))
        if after <= 0:
            result.append(point)
        last, before = point, after
    return result


def cell_moments(i, j, cuts):
    """Area and unnormalized first x,y moments in the local unit square."""
    vertices = [(F(0), F(0)), (F(1), F(0)), (F(1), F(1)), (F(0), F(1))]
    for a, b, c in cuts:
        local = c - a * i - b * j
        if local < max(0, a) + max(0, b):
            vertices = clip(vertices, a, b, local)
            if not vertices:
                return (0, 0, 0)
    area2 = x6 = y6 = 0
    for (x, y), (u, v) in zip(vertices, vertices[1:] + vertices[:1]):
        cross = x * v - y * u
        area2 += cross
        x6 += (x + u) * cross
        y6 += (y + v) * cross
    return area2 / 2, x6 / 6, y6 / 6


def cut_count(rows, h):
    h = F(h)
    assert 0 < h <= F(1, 2)
    cuts = [(F(a), F(b), F(c) / h) for a, b, c in rows]
    possible_cells = grid.covering_cells(rows, h)
    full = (F(1), F(1, 2), F(1, 2))
    zero = (F(0), F(0), F(0))
    # In a strictly interior square both one-sided first moments are 1/2.
    # Clear the cut denominators for the inexpensive integer coverage tests.
    scaled = []
    for a, b, c in cuts:
        m = lcm(a.denominator, b.denominator, c.denominator)
        scaled.append((int(a * m), int(b * m), int(c * m)))
    moments = {}
    for i, j in possible_cells:
        if all(a * i + b * j + max(a, 0) + max(b, 0) <= c for a, b, c in scaled):
            moments[i, j] = full
        else:
            values = cell_moments(i, j, cuts)
            if values[0] > 0:
                moments[i, j] = values
    nodes = {p: i for i, p in enumerate(moments)}
    matrix = [{i: 0} for i in range(len(nodes))]
    for x, y in nodes:
        for axis, (dx, dy) in enumerate(((1, 0), (0, 1)), 1):
            # Include a left/bottom edge when its other endpoint has zero mean.
            edges = [(x, y)]
            if (x - dx, y - dy) not in nodes:
                edges.append((x - dx, y - dy))
            for p in edges:
                q = p[0] + dx, p[1] + dy
                left, right = moments.get(p, zero), moments.get(q, zero)
                theta = left[axis] + right[0] - right[axis]
                assert 0 < theta <= 1
                weight = min(16 * DENOMINATOR, floor(DENOMINATOR / theta))
                ii, jj = nodes.get(p), nodes.get(q)
                if ii is not None:
                    matrix[ii][ii] += weight
                if jj is not None:
                    matrix[jj][jj] += weight
                if ii is not None and jj is not None:
                    assert ii < jj
                    matrix[ii][jj] = -weight
    threshold = h**2 / (1 - h**2 / 9)
    count = grid.shifted_count(matrix, DENOMINATOR, threshold, h**2 / 1000)
    return count, len(nodes)


def reflected(facets):
    return [(x, s * y, c) for x, y, c in facets for s in ((1, -1) if y else (1,))]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--h", type=F, default=F(1, 8))
    args = parser.parse_args()
    facets = [
        (1, 0, 89 / 16),
        (-1, 0, 71 / 16),
        (-5 / 16, 1, 113 / 32),
        (5 / 16, 1, 129 / 32),
    ]
    count, cells = cut_count(reflected(facets), args.h)
    print(
        f"{cells} cells of width {args.h}, eigenvalues at or below 1: upper bound {count}."
    )
