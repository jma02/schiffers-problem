"""Independent unsymmetrized spectral check on the 2.18 polygon."""

from fractions import Fraction as F
from importlib import import_module
from math import ceil, floor, lcm
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
contact = import_module('204-face-cones')
cut = import_module('178-cut-cells')
fitted = import_module('177-fitted-grid')


def certify():
    h, unit, scale = F(1, 28), 1 << 16, 1 << 62
    rows = cut.reflected([*contact.FACETS, contact.TRIM])
    cuts = [(a, b, c / h) for a, b, c in rows]
    corners = fitted.polygon_vertices(cuts)
    integral = []
    for a, b, c in cuts:
        k = lcm(a.denominator, b.denominator, c.denominator)
        integral.append((int(k * a), int(k * b), int(k * c)))
    moments = {}
    for i in range(floor(min(x for x, y in corners)), ceil(max(x for x, y in corners))):
        for j in range(floor(min(y for x, y in corners)), ceil(max(y for x, y in corners))):
            if any(a*i + b*j + min(a, 0) + min(b, 0) >= c for a, b, c in integral):
                continue
            if all(a*i + b*j + max(a, 0) + max(b, 0) <= c for a, b, c in integral):
                value = (1, F(1, 2), F(1, 2))
            else:
                value = cut.cell_moments(i, j, cuts)
            if value[0]:
                moments[i, j] = value

    index = {p: i for i, p in enumerate(moments)}
    shift = ceil(scale * h**2 / (1 - h**2 / 9))
    matrix = []
    for (x, y), i in index.items():
        center = moments[x, y]
        row = {i: -shift}
        for dx, dy in [(1, 0), (-1, 0), (0, 1), (0, -1)]:
            neighbor = (x + dx, y + dy)
            other = moments.get(neighbor, (0, 0, 0))
            axis = 1 if dx else 2
            left, right = (center, other) if dx + dy > 0 else (other, center)
            theta = left[axis] + right[0] - right[axis]
            assert 0 < theta <= 1
            weight = floor(unit / theta) * (scale // unit)
            row[i] += weight
            if neighbor in index:
                row[index[neighbor]] = -weight
        matrix.append(row)
    assert all(matrix[j][i] == w for i, row in enumerate(matrix) for j, w in row.items())
    count = fitted.inertia_bound(matrix, 1 << 26)
    assert count == 2 and len(matrix) == 45048
    print(f'{len(matrix)} full-plane cells, at most {count} eigenvalues through one.')


if __name__ == '__main__':
    certify()
