"""Exact lower spectral count for an open polygon given by rational halfspaces.

Run with Python 3, standard library only. Rows (a,b,c) mean a*x+b*y <= c.
polygon_count(rows, h) bounds the count of Dirichlet eigenvalues <= 1 in
any open subset of that polygon. The six-sided example uses h=1/8.
"""

from fractions import Fraction as F
from itertools import combinations
from math import ceil, floor


def covering_cells(rows, h):
    """Return cells whose interiors might meet the full-dimensional polygon."""
    rows = [(F(a), F(b), F(c)) for a, b, c in rows]
    assert rows and all(a or b for a, b, _ in rows)
    # Any nontrivial recession cone has a ray parallel to one of the walls.
    for a, b, _ in rows:
        for sign in (-1, 1):
            if not any(sign * (a * v - b * u) > 0 for u, v, _ in rows):
                raise ValueError("polygon must be bounded")
    corners = []
    for (a, b, c), (u, v, w) in combinations(rows, 2):
        det = a * v - b * u
        if det:
            x, y = (c * v - b * w) / det, (a * w - c * u) / det
            if all(p * x + q * y <= r for p, q, r in rows):
                corners.append((x, y))
    if len(set(corners)) < 3:
        raise ValueError("polygon must have positive area")
    xs, ys = zip(*corners)
    # The minimum of a linear form on each closed square is exact. A square
    # excluded by equality can touch this halfspace only on its boundary.
    cells = []
    for i in range(floor(min(xs) / h), ceil(max(xs) / h)):
        for j in range(floor(min(ys) / h), ceil(max(ys) / h)):
            if all(h * (a * i + b * j + min(a, 0) + min(b, 0)) < c for a, b, c in rows):
                cells.append((i, j))
    return cells


def polygon_count(rows, h=F(1, 2)):
    """Return the count upper bound and the number of cells in its certificate."""
    h = F(h)
    if not 0 < h <= F(1, 2):
        raise ValueError("use a positive mesh size at most 1/2")
    cells = covering_cells(rows, h)
    nodes = {xy: i for i, xy in enumerate(cells)}
    n = len(nodes)
    # Integer B has diagonal 4 and -1 for adjacent cells. Construct a witness
    # for the slightly stronger shift, then check its residual in integers.
    threshold = h * h / (1 - h * h / 9)
    matrix = [{i: 4} for i in range(n)]
    for i, (x, y) in enumerate(cells):
        for p in ((x + 1, y), (x, y + 1)):
            if p in nodes:
                matrix[i][nodes[p]] = -1
    return shifted_count(matrix, 1, threshold, h * h / 1000), n


def shifted_count(integer_matrix, denominator, threshold, slack):
    """Verified upper inertia bound for an integer symmetric upper triangle / denominator."""
    n = len(integer_matrix)
    scale = 2**44
    assert denominator > 0 and scale % denominator == 0 and slack > 0
    shift = ceil(scale * (threshold + slack))
    matrix, residual = [], []
    for i, row in enumerate(integer_matrix):
        scaled = {j: v * (scale // denominator) for j, v in row.items()}
        scaled[i] -= shift
        matrix.append({j: v / scale for j, v in scaled.items()})
        residual.append({j: -v * scale**2 for j, v in scaled.items()})

    # Approximate LDL is used only to choose dyadic coefficients. The witness
    # comprises unit lower triangular L and diagonal D, both scaled by scale.
    negatives = 0
    for i, row in enumerate(matrix):
        pivot = row.pop(i)
        if pivot == 0:
            raise ArithmeticError("choose a different auxiliary shift")
        d = round(pivot * scale)
        if d == 0:
            raise ArithmeticError("increase witness precision or change shift")
        negatives += d < 0
        js = sorted(j for j, v in row.items() if v)
        column = [(i, scale)]
        for pos, j in enumerate(js):
            l = row[j] / pivot
            column.append((j, round(l * scale)))
            for k in js[pos:]:
                matrix[j][k] = matrix[j].get(k, 0.0) - l * row[k]
        row.clear()
        # Add one rank-one term to scale³ [LDL^T - (B - shift/scale)].
        for pos, (j, l) in enumerate(column):
            coefficient = d * l
            buffer = residual[j]
            for k, m in column[pos:]:
                buffer[k] = buffer.get(k, 0) + coefficient * m

    # Symmetric row sums bound the exact spectral norm of the residual.
    row_sums = [0] * n
    for i, row in enumerate(residual):
        for j, v in row.items():
            row_sums[i] += abs(v)
            if i != j:
                row_sums[j] += abs(v)
    norm = F(max(row_sums), scale**3)
    if norm >= F(shift, scale) - threshold:
        raise ArithmeticError("factor witness did not meet the exact residual bound")
    return negatives


def example():
    pairs = [("0.5", "5"), ("-.25", "3"), ("-.5", "3.125")]
    rows = [(a, b, c) for a, c in pairs for b in (-1, 1)]
    count, n = polygon_count(rows, F(1, 8))
    print(f"h=1/8, covered by {n} squares, eigenvalue count at most {count}")
    assert count <= 2


if __name__ == "__main__":
    example()
