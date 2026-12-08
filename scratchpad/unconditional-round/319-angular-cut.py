"""Certify the fixed-frequency angular-cut example using outward rational bounds."""

import sys
from fractions import Fraction as F
from importlib import import_module
from math import factorial
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
trace = import_module("162-trace")
from disk_equator import I, PI


def main():
    shell_radius = F(479, 200)
    guard_radius = F(241, 100)
    strength = 103
    cut_cotangent = F(-41, 200)
    shell = trace.bessel_rows(shell_radius, 12)
    guard = trace.bessel_rows(guard_radius, 3)

    assert I(*guard[0][0]).hi < 0 < I(*guard[0][1]).lo
    guard_dipole = -I(*guard[1][1]) / I(*guard[1][0])
    assert guard_dipole.lo > cut_cotangent
    for radius, rows in ((guard_radius, guard), (shell_radius, shell)):
        assert I(*rows[3][1]).hi < I(*rows[2][1]).lo
        assert I(*rows[2][1]).hi < 0 and radius < 3
        # The Y recurrence propagates strict decrease from order three on.
        # The J series has decreasing terms from the start for all m >= 1.
        assert radius**2 < 8

    diagonal = I(0)
    off_real = I(0)
    off_imag = I(0)
    factor = I(*PI) * shell_radius * strength
    for m, (j_bounds, y_bounds) in enumerate(shell):
        j, y = I(*j_bounds), I(*y_bounds)
        d = 2 - factor * j * y
        e = factor * j * j
        denominator = d * d + e * e
        real = (d * d - e * e) / denominator
        imag = -2 * d * e / denominator
        weight = 1 if m == 0 else 2
        value = weight * (imag + cut_cotangent * (1 - real))
        diagonal += value
        off_real += (-1)**m * value * real
        off_imag -= (-1)**m * value * imag

    first = (shell_radius / 2)**13 / factorial(13)
    tail = (2 * (1 + abs(cut_cotangent)) * PI[1] * shell_radius
            * strength * first**2 / (1 - (shell_radius / 28)**2))
    assert tail < F(53, 10**16)
    err = I(-tail, tail)
    diagonal += err
    off_real += err
    off_imag += err
    target = F(11, 100) - diagonal
    margin = off_real * off_real + off_imag * off_imag - target * target
    assert target.lo > 0 and margin.lo > F(1, 1000)
    assert diagonal.hi < 0
    print("Certified guard count beyond the cut 0, full turns 1.")
    print("Certified measured block eigenvalues: lower < 0, upper > 0.11.")
    print(f"Maximum individual tail {float(tail):.8g}.")


if __name__ == "__main__":
    main()
