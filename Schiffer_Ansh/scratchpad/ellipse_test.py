"""Single-incidence 2-D scattering checks with outgoing point sources inside ellipses.

Uses Python's standard library and the platform C math library for Bessel functions.
"""

import cmath
import ctypes
import ctypes.util
import math
import sys


def load_bessel_functions():
    windows = sys.platform == "win32"
    lib = ctypes.CDLL("msvcrt" if windows else ctypes.util.find_library("m"))
    functions = []
    for name in ("j0", "y0", "j1", "y1"):
        fn = getattr(lib, ("_" if windows else "") + name)
        fn.argtypes = [ctypes.c_double]
        fn.restype = ctypes.c_double
        functions.append(fn)
    return functions


j0, y0, j1, y1 = load_bessel_functions()


def solve(matrix, rhs):
    """Gaussian elimination with partial pivoting for a small complex system."""
    size = len(rhs)
    rows = [row + [value] for row, value in zip(matrix, rhs)]
    for i in range(size):
        pivot = max(range(i, size), key=lambda j: abs(rows[j][i]))
        rows[i], rows[pivot] = rows[pivot], rows[i]
        if abs(rows[i][i]) < 1e-15:
            raise ArithmeticError("small pivot in collocation matrix")
        for j in range(i + 1, size):
            factor = rows[j][i] / rows[i][i]
            for m in range(i + 1, size + 1):
                rows[j][m] -= factor * rows[i][m]
    answer = [0j] * size
    for i in reversed(range(size)):
        tail = sum(rows[i][j] * answer[j] for j in range(i + 1, size))
        answer[i] = (rows[i][-1] - tail) / rows[i][i]
    return answer


def ellipse_point(a, b, t):
    x, y = a * math.cos(t), b * math.sin(t)
    nx, ny = math.cos(t) / a, math.sin(t) / b
    norm = math.hypot(nx, ny)
    return x, y, nx / norm, ny / norm


def traces(point, sources, k, d, hard):
    x, y, nx, ny = point
    incident = cmath.exp(1j * k * (x * d[0] + y * d[1]))
    if hard:
        incident *= 1j * k * (nx * d[0] + ny * d[1])
    row = []
    for sx, sy in sources:
        dx, dy = x - sx, y - sy
        distance = math.hypot(dx, dy)
        z = k * distance
        if hard:
            normal_factor = (dx * nx + dy * ny) / distance
            value = -0.25j * k * complex(j1(z), y1(z)) * normal_factor
        else:
            value = 0.25j * complex(j0(z), y0(z))
        row.append(value)
    return row, incident


def pattern(a, b, count, k, theta, hard):
    d = (math.cos(theta), math.sin(theta))
    # Move to a confocal ellipse inside the physical one for the source nodes.
    f = math.sqrt(a * a - b * b)
    mu = math.acosh(a / f)
    a_src, b_src = f * math.cosh(0.56 * mu), f * math.sinh(0.56 * mu)
    step = 2 * math.pi / count
    sources = [ellipse_point(a_src, b_src, step * j)[:2] for j in range(count)]
    matrix, rhs = [], []
    for j in range(count):
        row, inc = traces(ellipse_point(a, b, step * j), sources, k, d, hard)
        matrix.append(row)
        rhs.append(-inc)
    weights = solve(matrix, rhs)
    residual = 0.0
    for j in range(2 * count):
        pt = ellipse_point(a, b, step * (j + 0.5) / 2)
        row, inc = traces(pt, sources, k, d, hard)
        residual = max(residual, abs(inc + sum(z * w for z, w in zip(row, weights))))
    if hard:
        residual /= k
    far = []
    # Suppress the same nonzero far-field normalization for all candidates.
    for j in range(160):
        angle = 2 * math.pi * j / 160
        vx, vy = math.cos(angle), math.sin(angle)
        far.append(sum(w * cmath.exp(-1j * k * (vx * x + vy * y))
                       for w, (x, y) in zip(weights, sources)))
    return far, residual


def relative_gap(reference, other):
    return math.sqrt(sum(abs(x - y) ** 2 for x, y in zip(reference, other))
                     / sum(abs(x) ** 2 for x in reference))


if __name__ == "__main__":
    k = 4.5
    inner = (1.5, 0.9)
    outer = (1.6, math.sqrt(1.6 ** 2 - 1.2 ** 2))
    print("BC    angle nodes   BC residual  relative gap  refinement drift")
    for hard in (False, True):
        for angle in (0.0, 0.37):
            previous = None
            for count in (24, 40, 64, 88):
                first, r1 = pattern(*inner, count, k, angle, hard)
                second, r2 = pattern(*outer, count, k, angle, hard)
                drift = ("--" if previous is None else
                         f"{max(relative_gap(first, previous[0]), relative_gap(second, previous[1])):.3e}")
                gap = relative_gap(first, second)
                print(f"{'hard' if hard else 'soft':4}  {angle:4.2f}  {count:3d}    "
                      f"{max(r1, r2):9.3e}    {gap:9.6f}   {drift:>9}")
                previous = first, second
