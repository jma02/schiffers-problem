"""Check the wall-motion flux and the cancellation space for physical disk modes."""

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import h1vp, hankel1, jv, jvp, yv


def scattering_multiplier(order, radius):
    return 1 - 2 * jv(order, radius) / hankel1(order, radius)


def returning_radii(order, inner):
    def determinant(r):
        return jv(order, r) * yv(order, inner) - yv(order, r) * jv(order, inner)

    radii = np.linspace(inner + 0.01, 12, 300)
    roots = [
        brentq(determinant, left, right, xtol=2e-15)
        for left, right in zip(radii, radii[1:])
        if determinant(left) * determinant(right) < 0
    ]
    return roots[:2]


def layer_energy(order, inner, left, right):
    coeff = jv(order, inner) / hankel1(order, inner)

    def radial_integrand(r):
        value = jv(order, r) - coeff * hankel1(order, r)
        derivative = jvp(order, r) - coeff * h1vp(order, r)
        return r * (abs(derivative) ** 2 + ((order / r) ** 2 - 1) * abs(value) ** 2)

    return quad(radial_integrand, left, right, epsabs=1e-12)[0]


def main():
    inner = 0.45
    roots = {m: returning_radii(m, inner) for m in (1, 2)}
    assert roots[1][0] < roots[2][0] < roots[1][1] < roots[2][1]
    for order, (left, right) in roots.items():
        base = scattering_multiplier(order, inner)
        assert max(abs(scattering_multiplier(order, r) - base) for r in (left, right)) < 1e-13
        energy = layer_energy(order, inner, left, right)
        assert abs(energy) < 1e-12
        print(f"order {order}: radii {left:.9f}, {right:.9f}; layer energy {energy:.3e}")

    outer = roots[1][0]
    predicted = 4 / (np.pi * outer * abs(hankel1(1, outer)) ** 2)
    step = 1.0e-5
    slope = (scattering_multiplier(1, outer + step) - scattering_multiplier(1, outer - step)) / (2 * step)
    signed = -(scattering_multiplier(1, inner).conjugate() * slope).imag
    assert np.isclose(signed, predicted, rtol=1e-9)
    print(f"radial shape derivative: signed flux {signed:.9f}; Wronskian {predicted:.9f}")


if __name__ == "__main__":
    main()
