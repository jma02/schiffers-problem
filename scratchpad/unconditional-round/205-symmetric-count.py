"""Certified square cut-cell count, separated at the incidence axis by reflection.

An upper row (a, b, c) with b > 0 represents both a*x+b*y<c and
a*x-b*y<c. Axial rows have b=0. All geometry is rational.
"""

from argparse import ArgumentParser
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from math import ceil, floor
from pathlib import Path


def load(name):
    spec = spec_from_file_location(name, Path(__file__).with_name(name + '.py'))
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


cut = load('178-cut-cells')
fitted = load('177-fitted-grid')
SCALE = 1 << 62
WEIGHT_UNIT = 1 << 24
SAFETY = 1 << 24


def upper_moments(facets, h):
    rows = [(F(a), F(b), F(c) / h) for a, b, c in facets]
    corners = fitted.polygon_vertices(cut.reflected(rows))
    imin = floor(min(x for x, y in corners))
    imax = ceil(max(x for x, y in corners))
    assert all(b >= 0 for a, b, c in rows)
    oblique = [(a / b, c / b) for a, b, c in rows if b]
    axial = [(a, c) for a, b, c in rows if not b]
    unit = (1, F(1, 2), F(1, 2))
    moments = {}
    for i in range(imin, imax):
        # For j >= 0, the upper cuts imply all reflected cuts.
        cap = min(c - a * i - min(a, 0) for a, c in oblique)
        whole = floor(min(c - a * i - max(a, 0) for a, c in oblique))
        if any(a * i + max(a, 0) > c for a, c in axial):
            whole = 0
        for j in range(ceil(cap)):
            value = unit if j < whole else cut.cell_moments(i, j, rows)
            if value[0]:
                moments[i, j] = value
    return moments


def upper_system(moments, h, threshold):
    nodes = {p: i for i, p in enumerate(moments)}
    empty = (0, 0, 0)
    matrix = [{i: 0} for i in range(len(nodes))]
    seam = []
    for x, y in nodes:
        for axis, (dx, dy) in enumerate(((1, 0), (0, 1)), 1):
            start = [(x, y)]
            previous = (x - dx, y - dy)
            if previous not in nodes and previous[1] >= 0:
                start.append(previous)
            for p in start:
                q = p[0] + dx, p[1] + dy
                left, right = moments.get(p, empty), moments.get(q, empty)
                theta = left[axis] + right[0] - right[axis]
                assert 0 < theta <= 1
                weight = floor(WEIGHT_UNIT / theta) * (SCALE // WEIGHT_UNIT)
                i, j = nodes.get(p), nodes.get(q)
                if i is not None:
                    matrix[i][i] += weight
                if j is not None:
                    matrix[j][j] += weight
                if i is not None and j is not None:
                    matrix[i][j] = matrix[j][i] = -weight
        if y == 0:
            area, _, moment_y = moments[x, y]
            theta = 2 * (area - moment_y)
            assert 0 < theta <= 1
            weight = floor(WEIGHT_UNIT / theta) * (SCALE // WEIGHT_UNIT)
            seam.append((nodes[x, y], 2 * weight))

    # 9869/1000 < pi^2. Every grid weight is rounded downward.
    scaled_frequency = threshold * h**2
    correction = 1 - scaled_frequency / F(9869, 1000)
    assert correction > 0
    shift = ceil(SCALE * scaled_frequency / correction)
    for i, row in enumerate(matrix):
        row[i] -= shift
    return matrix, seam


def count(facets, h=F(1, 20), threshold=F(1)):
    assert h > 0 and threshold > 0
    moments = upper_moments(facets, h)
    even, seam = upper_system(moments, h, threshold)
    odd = [row.copy() for row in even]
    for i, weight in seam:
        odd[i][i] += weight
    counts = [fitted.inertia_bound(matrix, SAFETY) for matrix in (even, odd)]
    return counts, len(moments)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--mesh', type=int, default=20)
    parser.add_argument('--threshold', type=F, default=F(1))
    parser.add_argument('--dilation', type=F, default=F(1))
    parser.add_argument('--drop', type=int, action='append', default=[],
                        help='omit a numbered row of the 2.172 polygon')
    parser.add_argument('--change', nargs=2, action='append', default=[],
                        metavar=('ROW', 'CAP'), help='replace one support level')
    parser.add_argument('--add', nargs=3, type=F, action='append', default=[],
                        metavar=('A', 'B', 'C'), help='add one reflected support')
    args = parser.parse_args()
    previous = load('197-radius')
    changes = {int(i): F(c) for i, c in args.change}
    if any(i not in range(len(previous.FACETS)) for i in set(args.drop) | set(changes)):
        parser.error('unknown support row')
    rows = [(a, b, changes.get(i, c)) for i, (a, b, c) in enumerate(previous.FACETS)
            if i not in args.drop] + args.add
    rows = [(F(a), F(b), F(c) * args.dilation) for a, b, c in rows]
    result, cells = count(rows, F(1, args.mesh), args.threshold)
    print(f'{cells} upper cells, even and odd counts bounded by {result}')
