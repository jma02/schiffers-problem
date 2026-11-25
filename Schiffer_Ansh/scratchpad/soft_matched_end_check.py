"""Physical soft finite-end check using native sources and scalar Dirichlet reflection."""

import cmath
import math

from hard_matched_end_check import green, layer, mapping, riemann, solve, weights


def soft_sources(k, count):
    wall = [mapping(cmath.exp(2j * math.pi * index / count))[0]
            for index in range(count)]
    centers = [0.64 * z for z in wall]
    matrix = [[green(k, z - center, (z - center).conjugate())[0]
               for center in centers] for z in wall]
    rhs = [-cmath.exp(1j * k * z.real) for z in wall]
    return list(zip(centers, solve(matrix, rhs)))


def reflected_slopes(k, grid, xs, ys, dx, dy, given, corner):
    slopes = []
    for i, (z, w, zs, ws) in enumerate(zip(xs, ys, dx, dy)):
        def kernel(a, b):
            _, rz, rw = riemann(k, a, b)
            return -zs * rz - ws * rw

        incident = cmath.exp(0.5j * k * (z + w))
        value = -given[i] - 0.5j * k * (zs + ws) * incident
        value += corner * kernel(z - xs[0], w - ys[0])
        denom = 1
        for j, weight in enumerate(weights(grid, i)):
            left = weight * kernel(z - xs[j], w - ys[0])
            value += weight * kernel(z - xs[0], w - ys[j]) * given[j]
            if j == i:
                denom -= left
            else:
                value += left * slopes[j]
        slopes.append(value / denom)
    return slopes


def run(k, count=40, panels=350):
    sources = soft_sources(k, count)
    log_scale = math.log(1 / k)
    mass_factor = ((log_scale + math.log(2) - 0.5772156649015329)
                   / (2 * math.pi) + 0.25j)
    rotation = mass_factor / abs(mass_factor)
    eta = 1 / (4 * math.pi * abs(mass_factor))
    endpoints = [k**-0.5, 1 / (k * math.sqrt(log_scale)), 1 / k, 3 / k]
    grid = sorted(set(endpoints + [math.exp(math.log(3 / k) * j / panels)
                                   for j in range(panels + 1)]))
    xs, ys, dx, dy = [], [], [], []
    for s in grid:
        z, zp = mapping(1j / s)
        w, wp = mapping(-1j * s)
        xs.append(z)
        ys.append(w)
        dx.append(-1j * zp / s**2)
        dy.append(-1j * wp)
    z0, w0 = xs[0], ys[0]
    corner = layer(k, z0, w0, sources)[0]
    given = [layer(k, z0, w, sources)[2] * ws for w, ws in zip(ys, dy)]
    left = reflected_slopes(k, grid, xs, ys, dx, dy, given, corner)
    ox, oy = [z.conjugate() for z in xs], [w.conjugate() for w in ys]
    odx, ody = [z.conjugate() for z in dx], [w.conjugate() for w in dy]
    given2 = [layer(k, z, w0, sources)[1] * zs for z, zs in zip(oy, ody)]
    right = reflected_slopes(k, grid, ox, oy, odx, ody, given2, corner)
    for s in endpoints:
        i = grid.index(s)
        z, w = xs[i], ox[i]
        base, rz, rw = riemann(k, z - z0, w - w0)
        inc = cmath.exp(0.5j * k * (z + w))
        field, dz, dw = corner * base + inc, corner * rz, corner * rw
        for j, weight in enumerate(weights(grid, i)):
            r1, z1, w1 = riemann(k, z - xs[j], w - w0)
            r2, z2, w2 = riemann(k, z - z0, w - ox[j])
            field += weight * (left[j] * r1 + right[j] * r2)
            dz += weight * (left[j] * z1 + right[j] * z2)
            dw += weight * (left[j] * w1 + right[j] * w2)
        plus = rotation * (left[i] + dx[i] * (dz + 0.5j * k * inc))
        minus = rotation * (right[i] + odx[i] * (dw + 0.5j * k * inc))
        tau = k * s
        model_plus = -eta / s - rotation * k * math.exp(tau / 2) / 2
        model_minus = -eta / s + rotation * k * math.exp(-tau / 2) / 2
        model_det = abs(model_plus)**2 - abs(model_minus)**2
        determinant = (abs(plus)**2 - abs(minus)**2) / model_det
        real_slope = (plus + minus).real / (model_plus + model_minus).real
        print(f"k={k:.6f} kS={tau:.5f} signed-field={(rotation*field).real:.7f}"
              f"  determinant-ratio={determinant:.7f} slope-ratio={real_slope:.7f}")


if __name__ == "__main__":
    for frequency in (0.04, 0.01, 0.0025, 0.000625):
        run(frequency)
