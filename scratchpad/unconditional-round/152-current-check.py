"""Check (3) of 152-levels.md using a sound-soft disk, k=1, incident exp(ix).

Run with Python, NumPy and SciPy. The determinant uses Cartesian Taylor jets.
The predicted coefficient uses the separate leading Hankel far-field formula.
At r=4,194,304 the computed rD on the +90 and -135 degree rays is +7.75438540
and -10.82876801, against respective limits +7.76342117 and -10.85202661.
"""

from math import comb, factorial

import numpy as np
from scipy.signal import convolve2d
from scipy.special import h1vp, hankel1, jv


RADIUS = 0.45
ORDER = 4
ONE = np.zeros((ORDER + 1, ORDER + 1))
ONE[0, 0] = 1


def multiply(a, b):
    """Product of Taylor coefficients (factorials already divided out)."""
    return convolve2d(a, b)[: ORDER + 1, : ORDER + 1]


def derivative(a, axis):
    result = np.zeros_like(a)
    powers = np.arange(1, ORDER + 1)
    if axis == 0:
        result[:-1] = powers[:, None] * a[1:]
    else:
        result[:, :-1] = powers[None, :] * a[:, 1:]
    return result


def reciprocal(a):
    remainder = ONE - a / a[0, 0]
    inverse = ONE.copy()
    for _ in range(ORDER):
        inverse = ONE + multiply(remainder, inverse)
    return inverse / a[0, 0]


def disk_data(radius, theta, cutoff):
    modes = np.arange(-cutoff, cutoff + 1)
    ratios = jv(modes, RADIUS) / hankel1(modes, RADIUS)
    weights = -(1j ** modes) * ratios
    # The order-dependent outgoing phase cancels the incident i**m.
    far = -np.sqrt(2 / np.pi) * np.exp(-0.25j * np.pi) * np.sum(
        ratios * np.exp(1j * modes * theta)
    )
    shifted = {}
    for shift in range(-ORDER, ORDER + 1):
        order = modes + shift
        shifted[shift] = weights @ (hankel1(order, radius) * np.exp(1j * order * theta))

    # D+ = dx+i dy raises the signed cylindrical order with a minus sign.
    # D- = dx-i dy lowers it with a plus sign. Expand each Cartesian derivative.
    incident = np.exp(1j * radius * np.cos(theta))
    jet = np.zeros_like(ONE, dtype=complex)
    for i in range(ORDER + 1):
        for j in range(ORDER + 1 - i):
            value = 0j
            for a in range(i + 1):
                for b in range(j + 1):
                    # a+b raising operators and j-b negative lowering terms from dy.
                    sign = (-1) ** (a + j)
                    value += comb(i, a) * comb(j, b) * sign * shifted[2 * (a + b) - i - j]
            value /= 2 ** (i + j) * 1j ** j
            if j == 0:
                value += 1j ** i * incident
            jet[i, j] = value / (factorial(i) * factorial(j))
    assert abs(2 * jet[2, 0] + 2 * jet[0, 2] + jet[0, 0]) < 2e-12
    # Check the Cartesian first derivatives independently in polar coordinates.
    angular = np.exp(1j * modes * theta)
    radial = 1j * np.cos(theta) * incident + weights @ (h1vp(modes, radius) * angular)
    tangential = -1j * np.sin(theta) * incident + weights @ (
        1j * modes / radius * hankel1(modes, radius) * angular
    )
    assert abs(radial - np.cos(theta) * jet[1, 0] - np.sin(theta) * jet[0, 1]) < 2e-12
    assert abs(tangential + np.sin(theta) * jet[1, 0] - np.cos(theta) * jet[0, 1]) < 2e-12
    assert abs(np.sqrt(radius) * np.exp(-1j * radius) * shifted[0] - far) < 1 / radius
    return jet, far


def current_determinant(u):
    rho_squared = multiply(u.conj(), u).real
    jx, jy = [multiply(u.conj(), derivative(u, axis)).imag for axis in (0, 1)]
    inverse = reciprocal(multiply(jx, jx) + multiply(jy, jy))
    theta_weight = multiply(rho_squared, inverse)
    dtheta = (multiply(theta_weight, jx), multiply(theta_weight, jy))
    dh = (-multiply(inverse, jy), multiply(inverse, jx))
    amplitude = multiply(rho_squared, rho_squared)

    def apply(vector, field):
        return sum(multiply(vector[a], derivative(field, a)) for a in (0, 1))

    def entries(first, second):
        matrix = np.empty((3, 3))
        column = amplitude
        for j in range(3):
            element = column
            for i in range(3):
                matrix[i, j] = element[0, 0]
                if i < 2:
                    element = apply(first, element)
            if j < 2:
                column = apply(second, column)
        return matrix

    matrix = entries(dtheta, dh)
    assert np.max(np.abs(matrix - entries(dh, dtheta).T)) < 2e-12
    return np.linalg.det(matrix)


def main():
    print("Disk radius 0.45, k=1, d=(1,0), R(x,y)=(-y,x), w ~ F exp(ir)/sqrt(r).")
    for degrees in (90, -135):
        theta = np.deg2rad(degrees)
        alpha, beta = np.cos(theta) - 1, np.sin(theta)
        print(f"\nray {degrees:+d} degrees")
        print("       r       r*determinant      |relative error|")
        for radius in (64, 256, 1024, 4096, 16384, 65536, 262144, 1048576, 4194304):
            u, far = disk_data(radius, theta, 12)
            predicted = -16 * alpha**3 * beta**3 * abs(far)**2
            measured = radius * current_determinant(u)
            u_check, far_check = disk_data(radius, theta, 18)
            assert abs(far - far_check) < 2e-13
            assert abs(measured - radius * current_determinant(u_check)) < 2e-10
            relative = abs(measured / predicted - 1)
            assert np.sign(measured) == np.sign(predicted)
            print(f"{radius:8d}  {measured:+18.10f}    {relative:14.6g}")
        assert relative < 0.02
        print(f"F = {far.real:+.10f}{far.imag:+.10f}i, predicted limit = {predicted:+.10f}")


if __name__ == "__main__":
    main()
