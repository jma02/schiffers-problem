"""Rational bounds for the reduced Green form on a quarter-circle at j_{2,2}."""

from fractions import Fraction

from disk_dipole_interface_symbol import (
    Interval,
    cylinder_sequences,
    initial_data,
    log_ratio,
)


def root_box(left, sign):
    width = Fraction(1, 10 ** len(left.split(".")[1]))
    left = Fraction(left)
    for x, expected in [(left, sign), (left + width, -sign)]:
        j0, j1, _, _ = initial_data(Interval(x))
        assert (expected * (2 * j1 / x - j0)).lo > 0
    return Interval(left, left + width)


def paired_fourier_weight(n):
    """Sum of the two squared, unnormalized Fourier integrals, n != 2."""
    cosine_squared = (1, Fraction(1, 2), 0, Fraction(1, 2))[n % 4]
    return Fraction(8 * n**2, (n**2 - 4) ** 2) * cosine_squared


def certify():
    z = root_box("5.135622301840", 1)
    a = root_box("8.417244140399", -1)
    # The common power-series evaluator omits terms from k=75. Here x^2/4
    # is below 18, so the k^2-weighted majorants have ratio <=18/75^2.
    jz, hz = cylinder_sequences(z, 0)
    ja, ha = cylinder_sequences(a, log_ratio(a, z))
    orders = (1, 3, 4, 5, 7, 8, 9)
    low = Interval(0)
    for n in orders:
        green = jz[n] * (jz[n] * ha[n] / ja[n] - hz[n])
        low += paired_fourier_weight(n) * green
    assert low.hi < Fraction(-56, 1000)
    # Parseval gives pi^2/2, of which the resonant pair carries pi^2/8.
    tail_weight = 3 * Fraction(22, 7) ** 2 / 8
    tail_weight -= sum(paired_fourier_weight(n) for n in orders)
    assert tail_weight < Fraction(411, 1000)
    green_tail = 11 / (2 * (121 - a * a))
    assert green_tail.hi < Fraction(11, 100)
    assert (low + tail_weight * green_tail).hi < Fraction(-1, 100)
    print("Certified the negative quarter-circle Green form (sum < -1/100).")


if __name__ == "__main__":
    certify()
