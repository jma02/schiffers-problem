"""Certified upper Dirichlet eigenvalue count at one on a rational convex polygon.

Rows (a, b, c) stand for a*x + b*y <= c. No third-party dependency.
"""

from fractions import Fraction as F
from heapq import heapify, heappop, heappush
from itertools import combinations


def polygon_vertices(rows):
    """Intersect the half-planes and take their exact convex hull."""
    rows = [(F(a), F(b), F(c)) for a, b, c in rows]
    if not rows or any(a == b == 0 for a, b, _ in rows):
        raise ValueError("each row needs a nonzero normal")
    for a, b, _ in rows:
        for sign in (-1, 1):
            if not any(sign * (p * b - q * a) > 0 for p, q, _ in rows):
                raise ValueError("the polygon must be bounded")
    points = set()
    for (a, b, c), (p, q, r) in combinations(rows, 2):
        det = a * q - p * b
        if det:
            x, y = (c * q - r * b) / det, (a * r - p * c) / det
            if all(s * x + t * y <= u for s, t, u in rows):
                points.add((x, y))

    def half(vertices):
        result = []
        for x, y in vertices:
            while len(result) >= 2:
                (a, b), (p, q) = result[-2:]
                if (p - a) * (y - b) > (q - b) * (x - a):
                    break
                result.pop()
            result.append((x, y))
        return result

    points = sorted(points)
    hull = half(points)[:-1] + half(reversed(points))[:-1]
    if len(hull) < 3:
        raise ValueError("the polygon must have nonempty interior")
    return hull


def dot(x, y):
    return x[0] * y[0] + x[1] * y[1]


def difference(x, y):
    return x[0] - y[0], x[1] - y[1]


def edge_system(rows, subdivisions, scale):
    """Assemble scaled integer local stiffness minus shifted local mass."""
    corners = polygon_vertices(rows)
    size = len(corners)
    center = tuple(sum(p[d] for p in corners) / size for d in (0, 1))
    if all(F(c) > 0 for _, _, c in rows):
        center = (F(0), F(0))
    sectors = []
    diameter2 = F(0)
    for i, first in enumerate(corners):
        last = corners[(i + 1) % size]
        sides = [difference(last, first), difference(center, last), difference(first, center)]
        area2 = sides[1][0] * sides[2][1] - sides[1][1] * sides[2][0]
        assert area2 > 0
        diameter2 = max(diameter2, *(dot(s, s) for s in sides))
        sectors.append((sides, area2))
    n = subdivisions
    h2 = diameter2 / n**2
    if h2 >= 8:
        raise ValueError("use a finer triangulation")
    shift = 1 / (1 - h2 / 8)

    edge_id, incidence, entries = {}, [], []

    def edge(j, k):
        key = (j, k) if j < k else (k, j)
        if key not in edge_id:
            edge_id[key] = len(incidence)
            incidence.append(0)
            entries.append({})
        idx = edge_id[key]
        incidence[idx] += 1
        return idx

    for sector, (sides, area2) in enumerate(sectors):
        local = {}
        for j in range(3):
            for k in range(j, 3):
                coefficient = 2 * dot(sides[j], sides[k]) / area2
                if j == k:
                    coefficient -= shift * area2 / (6 * n**2)
                scaled = coefficient * scale
                local[j, k] = scaled.numerator // scaled.denominator

        def node(i, j):
            # First ring indices name radial edges shared with the next fan.
            if j == 0:
                return 0 if i == 0 else sector * n + i
            if i == 0:
                return ((sector + 1) % size) * n + j
            return 1 + size * n + (sector * n + i - 1) * n + j - 1

        def triangle(a, b, c):
            indices = [edge(b, c), edge(c, a), edge(a, b)]
            for (j, k), value in local.items():
                p, q = sorted((indices[j], indices[k]))
                entries[p][q] = entries[p].get(q, 0) + value

        for i in range(n):
            for j in range(n - i):
                a, b, c = node(i, j), node(i + 1, j), node(i, j + 1)
                triangle(a, b, c)
                if i + j + 1 < n:
                    triangle(node(i + 1, j + 1), c, b)

    assert set(incidence) <= {1, 2}
    assert incidence.count(1) == size * n
    interior_edges = (j for j, count in enumerate(incidence) if count == 2)
    interior = {edge: i for i, edge in enumerate(interior_edges)}
    matrix = [{} for _ in interior]
    for p, i in interior.items():
        for q, val in entries[p].items():
            if q in interior:
                j = interior[q]
                matrix[i][j] = val
                matrix[j][i] = val
    return matrix, h2


def inertia_bound(matrix, safety):
    """Eliminate dyadic entries, accounting rigorously for every division rounding."""
    order = len(matrix)
    # Six local coefficient roundings per row at most (two triangles).
    errors = [6] * order
    degrees = []
    for i, row in enumerate(matrix):
        row[i] -= safety
        degrees.append((len(row), i))
    heapify(degrees)
    negatives = 0
    while degrees:
        degree, i = heappop(degrees)
        row = matrix[i]
        if not row or len(row) != degree:
            continue
        pivot = row.pop(i)
        if not pivot:
            raise ArithmeticError("zero pivot; adjust the safety shift or subdivision")
        negatives += int(pivot < 0)
        neighbors = list(row.items())
        for j, _ in neighbors:
            del matrix[j][i]
            errors[j] += len(neighbors)
        # The exact Schur update differs by < 1 integer unit per updated entry.
        # Its error remains on these original coordinates at all subsequent steps.
        for pos, (j, v) in enumerate(neighbors):
            target = matrix[j]
            for k, w in neighbors[pos:]:
                val = target.get(k, 0) - (v * w // pivot)
                target[k] = val
                if j != k:
                    matrix[k][j] = val
        row.clear()
        for j, _ in neighbors:
            heappush(degrees, (len(matrix[j]), j))
    if max(errors, default=0) >= safety:
        raise ArithmeticError("accumulated rounding exceeds the safety shift")
    return negatives


def polygon_count(rows, subdivisions=38):
    """Upper bound for the continuum count at or below one; return (count, interior edges)."""
    if not isinstance(subdivisions, int) or subdivisions < 1:
        raise ValueError("subdivisions should be a positive integer")
    scale = 1 << 62
    matrix, _ = edge_system(list(rows), subdivisions, scale)
    return inertia_bound(matrix, 1 << 28), len(matrix)


def test_rows():
    upper = [(1, 0, 5.5625), (-1, 0, 4.4375),
             (-.3125, 1, 3.53125), (.3125, 1, 4.03125)]
    return upper + [(x, -y, edge) for x, y, edge in upper if y]


if __name__ == "__main__":
    import sys

    n = int(sys.argv[1]) if len(sys.argv) > 1 else 38
    count, edges = polygon_count(test_rows(), n)
    print(f"{edges} interior edges, at most {count} Dirichlet eigenvalues <= 1.")
    assert count <= 2
