"""Reconstruct a deterministic three-dimensional monopole list from angular jets."""

import math
import numpy as np


def angular_jet(positions, masses, k):
    z = positions[:, 0] + 1j * positions[:, 1]
    h = positions[:, 2]
    b = masses * np.exp(-1j * k * h)
    lam = -1j * k * z
    count = len(masses)
    m = np.array([np.sum(b * lam**q) for q in range(2 * count)])
    mixed = []
    for q in range(1, count + 1):
        gradient = np.conj(z) * lam**q - 2 * q * h * lam ** (q - 1)
        if q >= 2:
            gradient -= q * (q - 1) * z * lam ** (q - 2)
        mixed.append(-1j * k * np.sum(b * gradient))
    return m, np.array(mixed)


def retrieve(m, mixed, k):
    count = len(mixed)
    hankel = np.array([m[row : row + count] for row in range(count)])
    coeff = np.linalg.solve(hankel, -m[count : 2 * count])
    lam = np.roots(np.r_[1, coeff[::-1]])
    matrix = np.vander(lam, N=count, increasing=True).T
    b = np.linalg.solve(matrix, m[:count])
    z = lam / (-1j * k)
    axial = []
    for q in range(1, count + 1):
        value = np.sum(b * np.conj(z) * lam**q) - mixed[q - 1] / (-1j * k)
        if q >= 2:
            value -= q * (q - 1) * np.sum(b * z * lam ** (q - 2))
        axial.append(value / (2 * q))
    h = np.linalg.solve(matrix, axial) / b
    assert max(abs(h.imag)) < 1e-10
    xyz = np.stack((z.real, z.imag, h.real), axis=1)
    masses = b * np.exp(1j * k * h.real)
    assert max(abs(masses.imag)) < 1e-10
    order = np.argsort(xyz[:, 0])
    return xyz[order], masses.real[order]


def main():
    k = 1.0
    xyz = np.array([
        [-0.75, 0.85, -2 * math.pi],
        [0.00, 0.00,  0.50],
        [1.20, 0.30,  0.50 + 4 * math.pi],
        [1.85, -0.6, -0.15],
    ])
    masses = np.array([0.6, 0.9, 1.5, 0.25])
    m, mixed = angular_jet(xyz, masses, k)
    out, weights = retrieve(m, mixed, k)
    print("largest site-coordinate error:", np.max(np.abs(out - xyz)))
    print("largest weight error:", np.max(np.abs(weights - masses)))
    assert np.max(np.abs(out - xyz)) < 1e-10
    assert np.max(np.abs(weights - masses)) < 1e-10

    # In the sharp example, real tangent order is twice depth-moment order.
    for upper in range(1, 9):
        degree = 2 * upper - 1
        coefficients = [(-1) ** j * math.comb(degree, j) for j in range(degree + 1)]
        for power in range(degree):
            assert sum(c * j**power for j, c in enumerate(coefficients)) == 0
        first = sum(c * j**degree for j, c in enumerate(coefficients))
        assert first == (-1) ** degree * math.factorial(degree)
    print("exact sharpness checks passed for 1 through 8 positive atoms per alternative")


if __name__ == "__main__":
    main()
