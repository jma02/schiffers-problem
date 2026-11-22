"""Check a nonlinear pressure identity using two-dimensional soft scattering."""

import math
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
from numpy.polynomial.legendre import leggauss
from hard_convex_current_search import hankel_table
from ellipse_test import j0, j1, y0, y1


def run(count, interpolate):
    width, length, bend, k = 0.072, 1.0, 0.34, 2.0
    focal = math.sqrt(length**2 - width**2)
    wall_mu = math.asinh(width / focal)
    outer_mu = 0.5

    def geometry(mu, theta):
        z = focal * math.sinh(mu) * np.cos(theta)
        y = focal * math.cosh(mu) * np.sin(theta)
        dy = focal * math.cosh(mu) * np.cos(theta)
        dx = -focal * math.sinh(mu) * np.sin(theta) + 2 * bend * y * dy
        # Counterclockwise parametrization. The right normal has length ds/dtheta.
        return z + bend * y**2, y, dy, -dx

    angles = 2 * math.pi * np.arange(count) / count
    sx, sy, _, _ = geometry(0.42 * wall_mu, angles)

    def kernels(x, y):
        dx, dy = x[:, None] - sx, y[:, None] - sy
        radius = np.hypot(dx, dy)
        argument = k * radius
        h0, h1 = interpolate(np.maximum(argument, 0.012))
        near = argument < 0.012
        if np.any(near):
            near_values = argument[near]
            h0[near] = [complex(j0(v), y0(v)) for v in near_values]
            h1[near] = [complex(j1(v), y1(v)) for v in near_values]
        return h0, -k * h1 * dx / radius, -k * h1 * dy / radius

    boundary_angles = 2 * math.pi * (np.arange(3 * count) + 0.13) / (3 * count)
    x, y, _, _ = geometry(wall_mu, boundary_angles)
    coefficients = np.linalg.lstsq(kernels(x, y)[0], -np.exp(1j * k * x), rcond=1e-9)[0]

    def field(mu, theta):
        x, y, nx, ny = geometry(mu, theta)
        val, gx, gy = kernels(x, y)
        incident = np.exp(1j * k * x)
        return (x, y, nx, ny, incident + val @ coefficients,
                1j * k * incident + gx @ coefficients, gy @ coefficients)

    nq = 2 * count
    theta = 2 * math.pi * (np.arange(nq) + 0.37) / nq
    step = 2 * math.pi / nq
    x, y, nx, ny, u, ux, uy = field(wall_mu, theta)
    residual = np.max(abs(u))
    line = np.hypot(nx, ny)
    normal_derivative = (nx * ux + ny * uy) / line
    xnormal = (x + bend * y**2) * nx + y * ny
    pressure = step * np.sum(xnormal * abs(normal_derivative)**2)

    x, y, nx, ny, u, ux, uy = field(outer_mu, theta)
    xu = (x + bend * y**2) * ux + y * uy
    un = nx * ux + ny * uy
    xnormal = (x + bend * y**2) * nx + y * ny
    current = np.imag(np.conj(u) * un)
    flux = (2 * np.real(np.conj(xu) * un) +
            xnormal * (k**2 * abs(u)**2 - abs(ux)**2 - abs(uy)**2) +
            np.real(np.conj(u) * un) - 2 * k * (x + bend * y**2) * current)
    q = step * np.sum(flux)
    nodes, weights = leggauss(32)
    energy = 0.0
    for node, weight in zip(nodes, weights):
        mu = (outer_mu + wall_mu + node * (outer_mu - wall_mu)) / 2
        x, y, _, _, u, ux, uy = field(mu, theta)
        dx = ux - 1j * k * u
        density = abs(dx)**2 + abs(uy)**2 + 4 * bend * y * np.real(np.conj(dx) * uy)
        jacobian = focal**2 * (math.sinh(mu)**2 + np.cos(theta)**2)
        energy += weight * (outer_mu - wall_mu) * step * np.sum(jacobian * density) / 2
    error = abs(q - pressure - energy) / abs(q)
    print(f"sources={count}, boundary residual={residual:.3e}, Q={q:.8f}, "
          f"pressure={pressure:.8f}, energy={energy:.8f}, relative error={error:.3e}")


if __name__ == "__main__":
    table = hankel_table()
    for size in (192, 320):
        run(size, table)
