"""Certify the sign of the relative forward pairing for two sound-soft spheres."""

from fractions import Fraction
from math import factorial, prod


def hankel_polynomial(ell, radius):
    """Return the real and imaginary parts after removing the common radial phase."""
    real = Fraction(1)
    imag = Fraction(0)
    coefficient = Fraction(1)
    for j in range(1, ell + 1):
        coefficient *= Fraction((ell + j) * (ell - j + 1), 2 * radius * j)
        if j % 2:
            imag += (-1) ** ((j - 1) // 2) * coefficient
        else:
            real += (-1) ** (j // 2) * coefficient
    return real, imag


def phase_ratio(ell, a, b):
    ar, ai = hankel_polynomial(ell, a)
    br, bi = hankel_polynomial(ell, b)
    u, v = br * ar + bi * ai, bi * ar - br * ai
    norm_sq = u * u + v * v
    return (u * u - v * v) / norm_sq, -2 * u * v / norm_sq


def taylor_sin_cos(x, degree):
    sine = sum(Fraction((-1) ** ((j - 1) // 2) * x**j, factorial(j))
               for j in range(1, degree + 1, 2))
    cosine = sum(Fraction((-1) ** (j // 2) * x**j, factorial(j))
                 for j in range(0, degree + 1, 2))
    error = Fraction(x ** (degree + 1), factorial(degree + 1))
    return sine, cosine, error


def enclosure(a, b, cutoff):
    delta = b - a
    sine, cosine, trig_error = taylor_sin_cos(2 * delta, 70)
    # Round each rational summand downward on a fine fixed lattice.
    scale = 10**13
    lower_integer = 0
    for ell in range(cutoff + 1):
        real, imag = phase_ratio(ell, a, b)
        term = (2 * ell + 1) * (sine * real - cosine * imag)
        lower_integer += term * scale // 1
    finite_error = 2 * (cutoff + 1) ** 2 * trig_error
    ell = cutoff + 1
    first_tail = Fraction(2 * delta * (2 * ell + 1) * b ** (2 * ell),
                          prod(range(1, 2 * ell, 2)) ** 2)
    ratio = Fraction((2 * ell + 3) * b**2, (2 * ell + 1) ** 3)
    assert ratio < 1
    error = finite_error + first_tail / (1 - ratio)
    lower = Fraction(lower_integer, scale) - error
    upper = Fraction(lower_integer + cutoff + 1, scale) + error
    return lower, upper


if __name__ == "__main__":
    lower, upper = enclosure(15, 18, 48)
    assert Fraction(-6850, 1000) < lower <= upper < Fraction(-6848, 1000)
    print("The normalized relative forward pairing lies in (-6.850, -6.848).")
