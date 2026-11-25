"""Separate the Sard and continuation exceptions for a coherent pencil."""

from cmath import exp
from math import pi


def plane_lines():
    for angle in (0., .3, 2.1):
        z = exp(1j * angle)
        balanced = [abs(exp(1j*(y+angle+pi)) + z*exp(1j*y)) for y in (0., .2, 1.5)]
        unbalanced = abs(exp(1j*(angle+pi)) + 1.1*z)
        assert max(balanced) < 1e-14 and abs(unbalanced-.1) < 1e-14
    print("Unit-modulus mixture: whole nodal line. Amplitude 1.1: sharp lower bound 0.1.")


def checked_residue(z):
    errors = []
    for r in (1e-2, 1e-3, 1e-4):
        phi = exp(1j*r)/r
        value = exp(1j*r) + phi + z*(1 + 2*phi)
        errors.append(abs(r*value - (1+2*z)))
    assert errors[2] < .12*errors[1] < .015*errors[0]
    print(f"z={z!s:>10}: limiting source residue {1+2*z}, last error {errors[-1]:.2e}")


if __name__ == "__main__":
    plane_lines()
    for weight in (-.5, .2+.1j):
        checked_residue(weight)
