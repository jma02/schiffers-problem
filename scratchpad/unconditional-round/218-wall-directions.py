"""Count modes in upper-sector cutouts of the radius-2.36 polygon."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from importlib import import_module
from itertools import combinations
from math import ceil, floor
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
grid = import_module("199-disk-union")
A = F(59, 25)
REPORT = F(19, 8)
FACETS = [(F(1), F(0), F(255, 32))] + [
    (x, F(y), b)
    for x, b in ((F(1, 4), F(85, 16)), (-F(3, 16), F(77, 16)),
                 (F(1, 8), F(5)), (-F(3, 8), F(161, 32)),
                 (-F(1), F(231, 32)), (-F(3, 2), F(153, 16)))
    for y in (-1, 1)
]
DIRECTIONS = ([(32, i) for i in range(32)]
              + [(i, 32) for i in range(32, -32, -1)]
              + [(-32, i) for i in range(32, -1, -1)])
WINDOWS = [(0, 3), (1, 6), (4, 18), (14, 40),
           (34, 67), (62, 100), (94, 120), (116, 125), (123, 128)]


def check_geometry():
    vertices = []
    for (u, v, b), (x, y, c) in combinations(FACETS, 2):
        determinant = u*y - v*x
        if determinant:
            X, Y = (b*y-c*v)/determinant, (u*c-x*b)/determinant
            if all(i*X+j*Y <= d for i, j, d in FACETS):
                vertices.append((X, Y))
    assert vertices and max(x*x+y*y for x, y in vertices) < F(35, 4)**2
    assert WINDOWS[0][0] == 0 and WINDOWS[-1][1] == len(DIRECTIONS)-1
    for (_, end), (start, _) in zip(WINDOWS, WINDOWS[1:]):
        u, v = DIRECTIONS[start]
        x, y = DIRECTIONS[end]
        cross, dot = u*y-v*x, u*x+v*y
        assert dot > 0 and 17*cross > dot
    # The enlarged count gives squared frequency (101/100)^2. Compare
    # the angular Poincare and cutoff mass bounds with pi > 3.14.
    frequency = F(101, 100)**2
    for height, angle_denominator in [(F(0), 300), (F(1, 16), 500)]:
        clearance = min(F(251, 100)-REPORT, F(3, 20)-height)
        mass = (frequency-1)/(1/clearance**2+frequency-F(1, 2))
        assert F(314, 100)**2 * mass * angle_denominator**2 > F(35, 2)**2


def clip(left, right, cuts, lo, hi):
    for x, y, c in cuts:
        value = c-min(y*lo, y*hi)
        if x > 0:
            right = min(right, ceil(value/x))
        elif x < 0:
            left = max(left, floor(value/x))
        elif value < 0:
            return right, right
    return left, right


def moments(radius, height, window, h):
    """Cover B_radius plus the polygon below height or inside the wedge."""
    p = grid.P
    scale = p/h
    bound = ceil(9/h)
    polygon = [(x, y, b*scale) for x, y, b in FACETS]
    alternatives = [[(F(0), F(1), height*scale)]]
    if window is not None:
        x, y = DIRECTIONS[window[0]]
        X, Y = DIRECTIONS[window[1]]
        alternatives.append([(F(y), F(-x), F(0)), (F(-Y), F(X), F(0))])
    stores = {}
    radius_squared = (radius*scale)**2
    for j in range(-bound, bound):
        for strip in range(grid.SLICES):
            u, v = strip*p//grid.SLICES, (strip+1)*p//grid.SLICES
            lo, hi = j*p+u, j*p+v
            left, right = clip(-bound*p, bound*p, polygon, lo, hi)
            spans = []
            for cuts in alternatives:
                x0, x1 = clip(left, right, cuts, lo, hi)
                if x0 < x1:
                    spans.append((x0, x1))
            width = grid.reach(radius_squared, max(lo, -hi, 0))
            if width:
                spans.append((-width, width))
            union = []
            for x0, x1 in sorted(spans):
                if union and x0 <= union[-1][1]:
                    union[-1] = (union[-1][0], max(union[-1][1], x1))
                else:
                    union.append((x0, x1))
            for x0, x1 in union:
                grid.add_span(stores, j, u, v, x0, x1)
    return stores


def verify(row):
    radius, height, window, denominator, dilation = row
    h = F(1, denominator)
    count, cells = grid.count_moments(moments(radius, height, window, h), h*dilation)
    print(f"radius {radius}, y <= {height}, wedge {window}, mesh 1/{denominator}, "
          f"dilation {dilation}: {cells} cells, count <= {count}", flush=True)
    assert count <= 2


def verify_limitation():
    """Inscribed square triangles at protection radius 3 and height zero."""
    trial = import_module("207-inner-modes")
    n = 16
    integer_facets = [(int(32*x), int(32*y), int(32*b*n)) for x, y, b in FACETS]
    cells, nodes = set(), set()
    for y in range(-9*n, 9*n):
        for x in range(-9*n, 9*n):
            in_disk = max(x*x, (x+1)**2) + max(y*y, (y+1)**2) <= (3*n)**2
            in_half = y+1 <= 0 and all(
                u*x+v*y+max(u, 0)+max(v, 0) <= b for u, v, b in integer_facets
            )
            if in_disk or in_half:
                cells.add((x, y))
                nodes.update(((x, y), (x+1, y), (x, y+1), (x+1, y+1)))
    interior = sorted((x, y) for x, y in nodes if
                      all((x+i, y+j) in cells for i in (-1, 0) for j in (-1, 0)))
    points = interior + sorted(nodes-set(interior))
    indices = {q: i for i, q in enumerate(points)}
    faces = []
    for x, y in sorted(cells):
        a, b, c, d = (indices[q] for q in ((x, y), (x+1, y), (x+1, y+1), (x, y+1)))
        faces.extend(((a, b, c), (a, c, d)))
    terms = list(trial.local_data(points, faces))
    values = trial.choose_trials(terms, len(interior), n, 3)
    trial.verify(terms, values, 3, n, F(999, 1000))
    print(f"Three modes below 999/1000 on {len(faces)} inscribed triangles.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--limitation", action="store_true")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    check_geometry()
    if args.limitation:
        verify_limitation()
        sys.exit()
    rows = [(F(14, 5), F(0), None, 14, F(1)),
            (A+F(3, 20), F(3, 20), None, 10, F(101, 100))]
    rows.extend((REPORT, F(1, 16), window, 10, F(1)) for window in WINDOWS)
    if args.jobs == 1:
        for row in rows:
            verify(row)
    else:
        with ProcessPoolExecutor(args.jobs) as pool:
            list(pool.map(verify, rows))
