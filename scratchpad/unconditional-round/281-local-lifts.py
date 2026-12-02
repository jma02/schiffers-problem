"""Cut-cell counts for local vertical lifts out to the 2.29 forward axial cap."""

import sys
from fractions import Fraction as F
from functools import cache
from importlib import import_module
from math import ceil, floor
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

sys.path.insert(0, str(Path(__file__).resolve().parent))
joined = import_module("281-joined-spectrum")
spectral = joined.wall.guard.roof.poly.spectrum
RIGHT = joined.axial.axial.SIDE_CAP[1] + joined.axial.RIGHT[joined.axial.HIGH]
FULL_CELL = (F(1), F(1, 2), F(1, 2))


@cache
def moments(lift, grid=32, tangent_grid=8):
    """Intersect each grid column with the clipped rational tangent polygon."""
    facets = joined.rows(lift, RIGHT) if tangent_grid == 8 else joined.rows(lift, RIGHT, tangent_grid)
    rows = [(F(u), F(v), c * grid) for u, v, c in facets]
    axial = [r for r in rows if r[1] == 0]
    upper = [r for r in rows if r[1] > 0]
    assert len(axial) + len(upper) == len(rows)
    result = {}
    for i in range(floor(joined.LEFT * grid), ceil(RIGHT * grid)):
        # In this column each affine upper bound lies between a minimum and
        # maximum ordinate. Rows lying above the lowest maximum cannot cut it.
        spans = []
        for row in upper:
            u, v, c = row
            yl, yr = (c - u * i) / v, (c - u * (i + 1)) / v
            spans.append((min(yl, yr), max(yl, yr), row))
        ceiling = min(hi for lo, hi, row in spans)
        whole = floor(min(lo for lo, hi, row in spans))
        if any(u * i + max(u, 0) > c for u, _, c in axial):
            whole = 0
        active = [*axial, *(row for lo, hi, row in spans if lo <= ceiling)]
        for j in range(ceil(ceiling)):
            cell = FULL_CELL if j < whole else spectral.cut.cell_moments(i, j, active)
            if cell[0]:
                result[i, j] = cell
    return result


def stepped(baseline, sections, grid=32, tangent_grid=8):
    """Assemble contiguous column ranges while keeping all edges across their seams."""
    ranges = []
    for l, r, height in sorted(sections):
        assert l < r and (l * grid).denominator == (r * grid).denominator == 1
        a, b = int(l * grid), int(r * grid)
        assert not ranges or ranges[-1][1] <= a
        ranges.append((a, b, height))

    def column_level(i):
        return next((h for a, b, h in ranges if a <= i < b), baseline)

    result = {}
    for height in {baseline, *(h for _, _, h in ranges)}:
        for p, cell in moments(height, grid, tangent_grid).items():
            if height == column_level(p[0]):
                result[p] = cell
    return dict(sorted(result.items()))


def assembled(baseline, elevated, l, r, grid=32, tangent_grid=8):
    return stepped(baseline, ((l, r, elevated),), grid, tangent_grid)


def count(cells, grid=32, threshold=F(1)):
    even, seam = spectral.upper_system(cells, F(1, grid), threshold)
    odd = [row.copy() for row in even]
    for i, weight in seam:
        odd[i][i] += weight
    return [spectral.fitted.inertia_bound(matrix, spectral.SAFETY) for matrix in (even, odd)]


def positive_odd(cells, grid=32, threshold=F(1)):
    """Seek an exact certificate of positive definiteness for the odd integer form."""
    matrix, seam = spectral.upper_system(cells, F(1, grid), threshold)
    for i, weight in seam:
        matrix[i][i] += weight
    ri, ci, values = [], [], []
    for i, row in enumerate(matrix):
        row[i] -= spectral.SAFETY
        for j, value in row.items():
            assert i == j or value <= 0
            ri.append(i)
            ci.append(j)
            values.append(value / spectral.SCALE)
    system = coo_matrix((values, (ri, ci)), shape=(len(matrix), len(matrix))).tocsc()
    # The floating solve proposes a witness. Only exact positive integer tests accept it.
    solution = spsolve(system, np.ones(len(matrix)))
    if not np.all(np.isfinite(solution)) or min(solution) <= 0:
        return None
    for bits in (36, 48, 60):
        witness = [round(float(v) * 2**bits) for v in solution]
        if min(witness) <= 0:
            continue
        minimum = min(sum(value*witness[j] for j, value in row.items()) for row in matrix)
        if minimum > 0:
            return bits, minimum
    return None


def check(baseline, sections, grid, tangent_grid, expected_cells):
    cells = stepped(baseline, sections, grid, tangent_grid)
    if grid > 32:
        certificate = positive_odd(cells, grid)
        assert certificate is not None
        # The region is inside W, which has at most two even modes through one.
        bounds = [2, 0]
        print(f"Positive odd integer certificate (binary exponent, minimum row sum) {certificate}.", flush=True)
    else:
        bounds = count(cells, grid)
    print(f"Baseline {baseline}, {sections}, mesh 1/{grid}, {len(cells)} cells, counts {bounds}.", flush=True)
    assert bounds == [2, 0] and len(cells) == expected_cells


if __name__ == "__main__":
    check(F(1, 256), [(F(1), F(3), F(1, 64))], 32, 8, 30343)
    check(F(0), [(F(3, 2), F(11, 4), F(1, 32))], 32, 8, 30320)
    check(F(1, 192), [(F(7, 4), F(5, 2), F(1, 32))], 32, 8, 30359)
    check(F(1, 128),
          [(F(-7, 4), F(1), F(0)), (F(1), F(5), F(1, 64))], 32, 8, 30377)
    check(F(1, 128), [(F(7, 4), F(5, 2), F(1, 64))], 64, 32, 120932)
