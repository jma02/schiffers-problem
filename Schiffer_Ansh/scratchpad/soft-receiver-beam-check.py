"""Independent sphere scattering partial waves and focused receiver integration."""

import argparse
import cmath
import math

import numpy as np
from numpy.polynomial.legendre import leggauss, legval


def sphere_modes(ka, k):
    limit = math.ceil(ka + 13 * ka ** (1 / 3) + 16)
    start = limit + 55
    # Miller recursion avoids the growing Neumann solution in j_l.
    j = np.zeros(start + 2)
    j[start] = 1.0
    for ell in range(start, 0, -1):
        j[ell - 1] = (2 * ell + 1) * j[ell] / ka - j[ell + 1]
        if abs(j[ell - 1]) > 1e150:
            j[ell - 1 :] *= 1e-150
    exact = [math.sin(ka) / ka, math.sin(ka) / ka**2 - math.cos(ka) / ka]
    index = int(abs(exact[1]) > abs(exact[0]))
    j = j[: limit + 1] * (exact[index] / j[index])
    y = np.zeros(limit + 1)
    y[:2] = -math.cos(ka) / ka, -math.cos(ka) / ka**2 - math.sin(ka) / ka
    for ell in range(1, limit):
        y[ell + 1] = (2 * ell + 1) * y[ell] / ka - y[ell - 1]
    return 1j / k * (2 * np.arange(limit + 1) + 1) * j / (j + 1j * y)


def sphere_readings(k, radius, impact, length=1, points=220):
    # Here d and a are both +z. Use t=kL(1-cos θ) in the angular integral.
    max_t = min(54, 2 * k * length)
    t, weights = leggauss(points)
    t = (t + 1) * max_t / 2
    weights = weights * (max_t / 2) * np.exp(-t) / (-np.expm1(-2 * k * length))
    u = 1 - t / (k * length)
    far = legval(u, sphere_modes(k * radius, k))
    transverse = k * np.sqrt(np.maximum(0, 1 - u**2))
    angle = 2 * math.pi * np.arange(4 * points) / (4 * points)
    rows = []
    for b in impact:
        phase = b * transverse[:, None] * np.cos(angle)[None, :]
        rows.append(np.dot(weights * far, np.cos(phase).mean(axis=1)))
    return np.array(rows)


def specular_reading(k, beta, length, points):
    # Unit sphere p=(sqrt(1-beta²),0,-beta), a=d+2 beta p, incoming d=+z.
    tangent = math.sqrt(1 - beta**2)
    max_t = min(48, 2 * k * length)
    t, weights = leggauss(points)
    t = (1 + t) * max_t / 2
    weights = weights * max_t / 2 * np.exp(-t) / (-np.expm1(-2 * k * length))
    u = 1 - t / (k * length)
    cos_phi = np.cos(2 * math.pi * np.arange(2 * points) / (2 * points))
    horizontal = np.sqrt(np.maximum(0, 1 - u**2))[:, None] * cos_phi[None, :]
    omega_d = ((1 - 2 * beta**2) * u)[:, None] - (2 * beta * tangent) * horizontal
    omega_minus_d_dot_p = (beta * (u + 1))[:, None] + tangent * horizontal
    far = legval(omega_d, sphere_modes(k, k))
    return np.dot(weights, (far * np.exp(1j * k * omega_minus_d_dot_p)).mean(axis=1))


def blind_translation(radius, points=90):
    """Find a common center of nested spheres with one equal complex reading."""
    k, length = 1.0, 1.0
    nodes, weights = leggauss(points)
    weights = weights * np.exp(nodes) / (2 * math.sinh(1))
    delta_far = (legval(nodes, sphere_modes(2 * radius, k))
                 - legval(nodes, sphere_modes(radius, k))) / radius
    longitudinal = 1 - nodes
    azimuth = 2 * math.pi * np.arange(2 * points) / (2 * points)
    transverse = np.sqrt(1 - nodes**2)[:, None] * np.cos(azimuth)[None, :]
    coord = np.array([math.sqrt(length**2 + math.pi**2), 0.0])
    for iteration in range(12):
        r, z = coord
        envelope = weights * delta_far * np.exp(1j * z * longitudinal)
        phase = r * transverse
        radial = np.cos(phase).mean(axis=1)
        residual = np.dot(envelope, radial)
        if abs(residual) < 1e-13:
            return coord, abs(residual)
        grad = np.array([
            np.dot(envelope, (-np.sin(phase) * transverse).mean(axis=1)),
            np.dot(envelope, (1j * longitudinal) * radial),
        ])
        jacobian = np.vstack((grad.real, grad.imag))
        coord -= np.linalg.solve(jacobian, [residual.real, residual.imag])
    raise AssertionError("The two-coordinate physical receiver zero did not converge")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--max-k", type=int, default=512)
    args = parser.parse_args()
    print("k        hit           tangent         miss      tangent+1/sqrt(k)")
    k = 16
    while k <= args.max_k:
        b = [0.5, 1.0, 1.5, 1 + 1 / math.sqrt(k)]
        values = sphere_readings(k, 1, b)
        other = sphere_readings(k, 1, b, points=254)
        assert max(abs(values - other)) < 5e-8
        print(f"{k:4d}  " + "  ".join(f"{z.real:+.5f}{z.imag:+.5f}i" for z in values))
        k *= 2
    if args.max_k >= 512:
        expected = 0.5 * math.erfc(1 / math.sqrt(2))
        assert abs(values[0] - 1j) < 0.01
        assert abs(values[1] - 0.5j) < 0.22
        assert abs(values[2]) < 0.002
        assert abs(values[3] - expected * 1j) < 0.2
    beta, length = 0.6, 1
    prediction = 1j * beta / (
        cmath.sqrt(beta**2 / length - 2j * beta)
        * cmath.sqrt(1 / length - 2j * beta)
    )
    print(f"Specular limit {prediction:.6f}")
    for k in [32, 128, 256]:
        if k > args.max_k:
            continue
        value = specular_reading(k, beta, length, 100)
        refined = specular_reading(k, beta, length, 128)
        assert abs(value - refined) < 3e-8
        print(f"  k={k:<4d} {value:.6f}   error={abs(value-prediction):.5g}")
        if k == 256:
            assert abs(value - prediction) < 0.023
    for radius in [0.05, 0.1, 0.2]:
        coord, residual = blind_translation(radius)
        other_coord, _ = blind_translation(radius, 130)
        assert np.linalg.norm(coord - other_coord) < 1e-10
        print(f"  nested scalar null t={radius:g}: (r,z)={coord.round(7)}, "
              f"normalized residual {residual:.2g}")


if __name__ == "__main__":
    main()
