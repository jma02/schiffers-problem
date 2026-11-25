"""One-wave Neumann check for a noncircular inverse-rational exterior map.

Point sources approximate the two genuinely exterior characteristic edge data.
The missing edges are independently propagated by the Neumann Volterra identity.
Uses Python's standard library and the existing physical Bessel/linear solver.
"""

import cmath
import math
from pathlib import Path
import sys

directory = Path(__file__).resolve().parent
solver_directory = directory if (directory / "ellipse_test.py").is_file() else directory.parents[1]
sys.path.insert(0, str(solver_directory))
from ellipse_test import j1, solve, y1


def mapping(t):
    # A translation by q sets the constant coefficient of the exterior map to 0.
    q, c = 0.4, 0.01
    w = t - q
    root = w * cmath.sqrt(1 - 4 * c / w**2)
    return q + (w + root) / 2, (1 + w / root) / 2


def physical_sources(k, count):
    wall = []
    centers = []
    for index in range(count):
        t = cmath.exp(2j * math.pi * index / count)
        z, zprime = mapping(t)
        normal = t * zprime / abs(t * zprime)
        wall.append((z, normal))
        centers.append(0.64 * z)
    matrix, rhs = [], []
    for z, normal in wall:
        row = []
        for source in centers:
            sep = abs(z - source)
            cosine = ((z - source).conjugate() * normal).real / sep
            row.append(-0.25j * k * (j1(k * sep) + 1j * y1(k * sep)) * cosine)
        matrix.append(row)
        rhs.append(-1j * k * normal.real * cmath.exp(1j * k * z.real))
    return list(zip(centers, solve(matrix, rhs)))


def riemann(k, z, w):
    """Return R, R_z and R_w without dividing by either characteristic."""
    factor = -k**2 / 4
    u = factor * z * w
    r, derivative, term = 1.0, 1.0, 1.0
    for n in range(1, 60):
        term *= u / (n * n)
        r += term
        derivative += term / (n + 1)
        if abs(term) < 1e-17 * max(1, abs(r)):
            break
    return r, factor * w * derivative, factor * z * derivative


def green(k, z, w):
    ell = z * w
    u = -k**2 * ell / 4
    r, rz, rw = riemann(k, z, w)
    prefactor = 0.25j - (0.5772156649015329 + math.log(k / 2)
                          + cmath.log(ell) / 2) / (2 * math.pi)
    term, harmonic, total, deriv = 1.0, 0.0, 0.0, 0.0
    for n in range(1, 60):
        term *= u / n**2
        harmonic += 1 / n
        total += harmonic * term
        deriv += n * harmonic * term
        if abs(term) < 1e-17:
            break
    extra = -r / (4 * math.pi) + deriv / (2 * math.pi)
    return prefactor * r + total / (2 * math.pi), prefactor * rz + extra / z, prefactor * rw + extra / w


def layer(k, z, w, sources):
    values = [0j, 0j, 0j]
    for source, amp in sources:
        zc, wc = z - source, w - source.conjugate()
        # Both input paths here remain on the same physical side of the real axis
        # in their respective coordinate, so these products retain the principal log.
        for j, val in enumerate(green(k, zc, wc)):
            values[j] += amp * val
    return values


def weights(grid, end):
    if not end:
        return []
    return [(grid[1] - grid[0]) / 2] + [
        (grid[j + 1] - grid[j - 1]) / 2 for j in range(1, end)
    ] + [(grid[end] - grid[end - 1]) / 2]


def edges(k, grid, xs, ys, dx, dy, given, seed):
    result = []
    for i in range(len(grid)):
        z, w, zs, ws = xs[i], ys[i], dx[i], dy[i]
        def kernel(a, b):
            _, rz, rw = riemann(k, a, b)
            return ws * rw - zs * rz
        forcing = 0.5j * k * (ws - zs) * cmath.exp(0.5j * k * (z + w))
        value = given[i] + forcing + seed * kernel(z - xs[0], w - ys[0])
        denominator = 1
        for j, weight in enumerate(weights(grid, i)):
            left = weight * kernel(z - xs[j], w - ys[0])
            value += weight * kernel(z - xs[0], w - ys[j]) * given[j]
            if j == i:
                denominator -= left
            else:
                value += left * result[j]
        result.append(value / denominator)
    return result


def run(k, count=32, panels=300):
    sources = physical_sources(k, count)
    endpoints = [k**-0.5, 0.25 / k, 1 / k, 3 / k]
    grid = sorted(set([1.0] + endpoints + [
        math.exp(math.log(3 / k) * j / panels) for j in range(panels + 1)
    ]))
    xs, ys, dx, dy = [], [], [], []
    for s in grid:
        z, zp = mapping(1j / s)
        w, wp = mapping(-1j * s)
        xs.append(z)
        ys.append(w)
        dx.append(-1j * zp / s**2)
        dy.append(-1j * wp)
    z0, w0 = xs[0], ys[0]
    seed = layer(k, z0, w0, sources)[0]
    beta = [layer(k, z0, w, sources)[2] * ws for w, ws in zip(ys, dy)]
    alpha = edges(k, grid, xs, ys, dx, dy, beta, seed)
    ox, oy = [z.conjugate() for z in xs], [w.conjugate() for w in ys]
    odx, ody = [v.conjugate() for v in dx], [v.conjugate() for v in dy]
    beta2 = [layer(k, z, w0, sources)[1] * zs for z, zs in zip(oy, ody)]
    alpha2 = edges(k, grid, ox, oy, odx, ody, beta2, seed)
    for end in endpoints:
        i = grid.index(end)
        z, w = xs[i], ox[i]
        _, rz, rw = riemann(k, z - z0, w - w0)
        cz, cw = seed * rz, seed * rw
        for j, weight in enumerate(weights(grid, i)):
            _, z1, w1 = riemann(k, z - xs[j], w - w0)
            _, z2, w2 = riemann(k, z - z0, w - ox[j])
            cz += weight * (alpha[j] * z1 + alpha2[j] * z2)
            cw += weight * (alpha[j] * w1 + alpha2[j] * w2)
        incident = 0.5j * k * cmath.exp(0.5j * k * (z + w))
        plus = abs(alpha[i] + dx[i] * (cz + incident)) / k
        minus = abs(alpha2[i] + odx[i] * (cw + incident)) / k
        tau = k * end
        determinant = (plus**2 - minus**2) / (math.sinh(tau) / 2)
        print(f"k={k:.4f} kS={tau:.5f}  positive={2*plus*math.exp(-tau/2):.7f}"
              f"  negative={2*minus*math.exp(tau/2):.7f}  J={determinant:.7f}")


if __name__ == "__main__":
    for frequency in (0.04, 0.01, 0.0025):
        run(frequency)
