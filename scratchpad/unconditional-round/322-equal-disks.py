"""Certify the critical three-mode radius and both reflection parities for equal disks."""

from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from importlib import import_module
from math import ceil, floor
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
sweep = import_module("199-disk-union")
parity = import_module("205-symmetric-count")
fem = import_module("207-inner-modes")

LOW = F(3345, 1000)
HIGH = F(3349, 1000)
WITNESS_D = F(553, 100)


def bessel_bounds():
    # J0(2.41)<0. The terms decrease from index one and this even partial
    # sum bounds the exact value from above.
    y = (F(241, 100) / 2)**2
    term = total = F(1)
    for n in range(1, 9):
        term *= -y / n**2
        total += term
    assert total < 0
    # 2J1(x)/x >= 1-y/2+y²/12-y³/144, y=x²/4. The cubic is decreasing
    # since 48 times its derivative is -(y-4)^2-8.
    y = (HIGH / 2)**2
    assert 1 - y/2 + y**2/12 - y**3/144 > 0


def quarter_moments(radius, left, right, h):
    """Outward sweep of the positive quadrant of the union, centers at ±d/2."""
    ticks = sweep.P
    radius2 = (radius * ticks / h)**2
    center_lo = floor(left * ticks / (2 * h))
    center_hi = ceil(right * ticks / (2 * h))
    cells = {}
    for j in range(ceil(radius / h)):
        for index in range(sweep.SLICES):
            u = index * ticks // sweep.SLICES
            v = (index + 1) * ticks // sweep.SLICES
            reach = sweep.reach(radius2, j * ticks + u)
            if reach:
                sweep.add_span(cells, j, u, v, max(0, center_lo - reach), center_hi + reach)
    return cells


def double_even_count(radius, left, right, h):
    """Both artificial axes have natural boundary conditions by even reflection."""
    moments = quarter_moments(radius, left, right, h)
    nodes = {p: i for i, p in enumerate(sorted(moments))}
    matrix = [{i: 0} for i in range(len(nodes))]
    for x, y in nodes:
        for axis, (dx, dy) in enumerate(((1, 0), (0, 1)), 1):
            prev = x - dx, y - dy
            edges = [(x, y)]
            if prev not in nodes and min(prev) >= 0:
                edges.append(prev)
            for p in edges:
                q = p[0] + dx, p[1] + dy
                pval = moments.get(p, (0, 0, 0))
                qval = moments.get(q, (0, 0, 0))
                theta = pval[axis] + qval[0] - qval[axis]
                assert 0 < theta <= sweep.MOMENT_SCALE
                weight = (sweep.MOMENT_SCALE * parity.WEIGHT_UNIT // theta
                          * (parity.SCALE // parity.WEIGHT_UNIT))
                i, j = nodes.get(p), nodes.get(q)
                if i is not None:
                    matrix[i][i] += weight
                if j is not None:
                    matrix[j][j] += weight
                if i is not None and j is not None:
                    matrix[i][j] = matrix[j][i] = -weight
    shift = ceil(parity.SCALE * h**2 / (1 - h**2 / F(9869, 1000)))
    for i, row in enumerate(matrix):
        row[i] -= shift
    return parity.fitted.inertia_bound(matrix, parity.SAFETY)


def centerline_counts(radius, left, right, h):
    # Used on coarse intervals to rule out every centerline-odd mode.
    cells = sweep.union_moments(radius, radius, left, right, h)
    upper = {
        p: tuple(F(t, sweep.MOMENT_SCALE) for t in data)
        for p, data in cells.items() if p[1] >= 0
    }
    even, seam = parity.upper_system(upper, h, F(1))
    odd = [row.copy() for row in even]
    for i, pen in seam:
        odd[i][i] += pen
    return tuple(parity.fitted.inertia_bound(m, parity.SAFETY) for m in (even, odd))


def high_trial():
    # The first quadrant lies in the right disk. Chords of its circle
    # inscribe a single convex polygon. Both quarter-axis conditions are even.
    rays, layers = 160, 112
    rim = []
    for j in range(rays + 1):
        x, y = rays - j, j
        qlo, qhi = 0, 16 * fem.TICKS
        while qhi - qlo > 1:
            q = (qlo + qhi) // 2
            length = F(q, fem.TICKS)
            if (x * length - WITNESS_D / 2)**2 + (y * length)**2 <= HIGH**2:
                qlo = q
            else:
                qhi = q
        rim.append((qlo * x, qlo * y))
    points = [(0, 0)] + [(k * x, k * y) for k in range(1, layers + 1) for x, y in rim]
    faces = []
    for j in range(rays):
        faces.append((0, 1 + j, 2 + j))
        for k in range(1, layers):
            a = 1 + (k - 1) * len(rim) + j
            b = a + len(rim)
            faces.extend(((a, b, b + 1), (a, b + 1, a + 1)))
    terms = list(fem.local_data(points, faces))
    denominator = fem.TICKS * layers
    values = fem.choose_trials(terms, len(points) - len(rim), denominator, 2)
    fem.verify(terms, values, 2, denominator, F(1))
    assert HIGH / 2 + WITNESS_D / 4 > F(241, 100)
    print(f"Two strict double-even trials on {len(faces)} quarter triangles.")


def coarse_cover():
    left = F(0)
    active = []
    while left < 2 * HIGH:
        right = min(left + F(1, 8), 2 * HIGH)
        even, odd = centerline_counts(HIGH, left, right, F(1, 6))
        assert even + odd <= 3
        if even + odd == 3:
            assert (even, odd) == (3, 0)
            assert LOW / 2 + left / 4 > F(241, 100)
            active.append((left, right))
        left = right
    print(f"Coarse intervals with a possible third mode: {active}", flush=True)
    return active


def low_task(task):
    left, right, mesh = task
    return double_even_count(LOW, left, right, F(1, mesh))


def low_cover(pool, active):
    counts = Counter()
    pending = active
    for mesh in (10, 16, 22, 32, 42, 52, 64):
        tasks = [(left, right, mesh) for left, right in pending]
        pending = []
        for (left, right, _), count in zip(tasks, pool.map(low_task, tasks)):
            if count <= 1:
                counts[mesh] += 1
            else:
                middle = (left + right) / 2
                pending.extend(((left, middle), (middle, right)))
        print(f"Lower radius at mesh 1/{mesh}: {counts[mesh]} leaves, "
              f"{len(pending)} children", flush=True)
        if not pending:
            break
    assert not pending, pending
    print(f"Lower radius fully covered: {dict(sorted(counts.items()))}")


def locate_task(task):
    i, denominator, mesh = task
    left = F(i, denominator)
    right = F(i + 1, denominator)
    assert double_even_count(HIGH, left, right, F(1, mesh)) <= 1, (left, right)
    return left, right


def angle_cover(pool, active):
    # These three meshes cover both ends of the coarse surviving interval.
    tasks = ([(i, 32, 22) for i in (*range(160, 169), *range(186, 196))]
             + [(i, 128, 28) for i in (*range(676, 686), *range(732, 744))]
             + [(i, 256, 36) for i in (*range(1372, 1379), *range(1457, 1464))])
    checked = list(pool.map(locate_task, tasks))
    d_lo, d_hi = F(1379, 256), F(1457, 256)
    covering = sorted(checked + [(d_lo, d_hi)])
    assert covering[0][0] == active[0][0] and covering[-1][1] == active[-1][1]
    assert all(left[1] == right[0] for left, right in zip(covering, covering[1:]))
    # cos(exterior angle) = d²/(2r²)-1 and cos(75°)<13/50.
    assert d_lo**2 / (2 * HIGH**2) - 1 > F(13, 50)
    assert d_hi**2 / (2 * LOW**2) - 1 < F(1, 2)
    assert F(245, 100)**2 > 6 and F(141, 100)**2 < 2
    print(f"All critical separations are strictly between {d_lo} and {d_hi}.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--quarter", nargs=4, type=F, metavar=("R", "LEFT", "RIGHT", "H"))
    args = parser.parse_args()
    if args.quarter:
        print(double_even_count(*args.quarter))
    else:
        bessel_bounds()
        active = coarse_cover()
        high_trial()
        assert args.jobs > 0
        with ProcessPoolExecutor(args.jobs) as pool:
            angle_cover(pool, active)
            low_cover(pool, active)
