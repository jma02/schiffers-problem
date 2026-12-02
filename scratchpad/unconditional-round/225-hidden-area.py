"""Exact arithmetic for the one-wave hidden-area estimates."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path


def verify():
    previous = run_path(str(Path(__file__).with_name("194-current-area.py")))
    previous["verify_constants"]()
    # Uniform polynomial majorant in 194, before rounding.
    m = 64**3 + 64
    q = 2 * (m + 1) + 1
    guard = 64 * (m + 1)**2
    area = 4*q*q + 36*Fraction(22, 7)*Fraction(200, 49)*m*(guard + 1)
    pi_lower = Fraction(314159, 100000)
    coefficient = area / (12 * pi_lower)
    assert coefficient < 1414 * 10**16

    # The alternating series makes J_0(2.41) no larger than this even sum.
    # All terms decrease starting at index 1. A sign change from J_0(0)=1
    # bounds the first positive zero above by 2.41.
    x = Fraction(241, 100)
    term = Fraction(1)
    bessel_upper = term
    for index in range(1, 9):
        term *= -x*x / (4*index*index)
        bessel_upper += term
    assert bessel_upper < 0
    radius = Fraction(69, 20)
    assert 2 * x**2 < radius**2 < 12
    print("Previous charge < (69/20)^2 pi < 12 pi.")
    print(f"Explicit sixth-power coefficient < {1414 * 10**16:,}.")


if __name__ == "__main__":
    verify()
