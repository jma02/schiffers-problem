"""Deterministic checks of spectral identities used in radiation-matched-born-plane-column.md."""

import cmath
from math import prod


def pairing(a, b):
    return sum(x * y.conjugate() for x, y in zip(a, b))


def squared_norm(a):
    return pairing(a, a).real


def check_close(a, b):
    assert abs(a - b) <= 2e-10 * max(1.0, abs(a), abs(b)), (a, b)


def check_model():
    phases = (0.0, 0.07, -0.09, 0.73, -0.73, 1.7, 2.9, -1.4)
    spectrum = [(cmath.exp(1j * angle) - 1) / (2j) for angle in phases]
    v = [complex(n + 1, 1 - (n % 3)) for n in range(len(phases))]
    delta = [z * a for z, a in zip(spectrum, v)]
    energy = squared_norm(delta)
    b1 = [z * z * a for z, a in zip(spectrum, v)]
    check_close(energy, pairing(b1, v).real + 2 * squared_norm(b1))
    h_prev = energy
    for j in range(2, 9):
        jet = [z**j * a for z, a in zip(spectrum, v)]
        h = (pairing(jet, v) - h_prev) / (2j)
        check_close(h, pairing(jet, delta))
        h_prev = h

    for t in (-100.0, -0.9, 0.01, 0.4, 13.0, -0.3j, -7j):
        response = [t * z**2 * a / (1 + t * z) for z, a in zip(spectrum, v)]
        moment = pairing(response, v)
        intensity = squared_norm(response)
        check_close((2j - t) * pairing(response, delta), moment - t * energy)
        if t.imag == 0:
            value = ((1 / t - 0.5j) * moment).real + (0.5 + 2 / t**2) * intensity
        else:
            loss = -t.imag
            value = -moment.imag / loss + (1 + 1 / loss) * (1 + 2 / loss) * intensity
        check_close(value, energy)

    inputs = (0.8, 1.4, 2.3, 3.5, 4.9)
    masses = [abs(a)**2 for a in delta]
    data = [sum(m / (1 + u * abs(z)**2) for m, z in zip(masses, spectrum))
            for u in inputs]
    estimate = sum(y * prod(-v0 / (u - v0) for v0 in inputs if v0 != u)
                   for u, y in zip(inputs, data))
    exact_remainder = sum(m * prod(u * abs(z)**2 / (1 + u * abs(z)**2) for u in inputs)
                          for m, z in zip(masses, spectrum))
    check_close(energy - estimate, exact_remainder)

    singular_values = sorted((abs(z) for z in spectrum if z), reverse=True)
    for count in range(1, len(singular_values) + 1):
        roots = singular_values[:count]
        for z in spectrum:
            residual = z * prod(1 + 2j * z - z**2 / s**2 for s in roots)
            if abs(z) >= roots[-1]:
                check_close(residual, 0)
            else:
                assert abs(residual) <= abs(z) + 1e-12


if __name__ == "__main__":
    check_model()
    print("Passed Taylor and finite-strength correlations, loss extrapolation, and spectral deflation.")
