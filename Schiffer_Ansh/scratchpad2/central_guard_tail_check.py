"""Rational endpoint and elementary constant checks for the large-k disk guard."""

from fractions import Fraction
from math import factorial


def bessel_interval(order, x):
    """Enclose J_order(x) by consecutive Taylor sums past the decreasing tail."""
    term = (x / 2) ** order / factorial(order)
    total = term
    for j in range(1, 15):
        term *= -(x * x / 4) / (j * (order + j))
        total += term
    next_term = term * (-(x * x / 4) / (15 * (order + 15)))
    assert x * x / 4 < 15 * (order + 15)
    return min(total, total + next_term), max(total, total + next_term)


def main():
    lower, middle, upper = map(Fraction, ("3.82", "3.83", "3.84"))
    for m in (0, 2, 3, 4, 5, 6):
        lo, hi = bessel_interval(m, lower)
        assert lo > Fraction("0.0225") or hi < Fraction("-0.0225")
        print(f"J_{m}(3.82) is separated from zero by more than 0.0225")
    assert bessel_interval(0, lower)[1] < Fraction("-.36")
    assert bessel_interval(2, lower)[0] > Fraction(".36")
    assert bessel_interval(1, middle)[0] > 0
    assert bessel_interval(1, upper)[1] < 0
    assert bessel_interval(1, lower)[0] > Fraction(1, 400)
    for m in range(1, 7):
        assert factorial(m - 1) * (2 / lower) ** m < 3
    assert factorial(6) * (2 / upper) ** 7 > 6
    e_lower = Fraction(271, 100)
    assert (2 * e_lower / upper) / (1 + Fraction(8, 64**2)) > Fraction(7, 5)
    assert Fraction(7, 5) ** 4 > 3
    assert 2**192 > 576 * 9 * 10**5 * 1024**2
    print("All rational guard, slope, factorial and growth inequalities passed.")


if __name__ == "__main__":
    main()
