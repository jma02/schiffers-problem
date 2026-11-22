"""Sphere partial-wave check for an isolated two-mode Herglotz collision."""
from cmath import exp
from fractions import Fraction
from math import pi, sqrt


def riccati_hankel(order, z):
    wave = exp(1j * z)
    if order == 0:
        return -1j * wave
    if order == 3:
        return wave * (1 + 6j / z - 15 / z**2 - 15j / z**3)
    raise ValueError("This experiment uses angular orders 0 and 3.")


def radial_total(order, k, inner, radius):
    ha = riccati_hankel(order, k * inner)
    hr = riccati_hankel(order, k * radius)
    return (hr.real - ha.real * hr / ha) / (k * radius)


def collision_polynomial(x, gap):
    product = x * (x + gap)
    return 2 * product**2 + 15 * product + 75 - 5 * gap**2


if __name__ == "__main__":
    gap = 2 * pi
    p = (sqrt(40 * gap**2 - 375) - 15) / 4
    a = (sqrt(gap**2 + 4 * p) - gap) / 2
    print(f"inner a = {a:.12g}, outer R = {a + gap:.12g}")
    # On the displayed interval the polynomial increases in x. Bound its
    # positive and negative gap dependence separately using 333/106 < pi < 355/113.
    lower_gap = 2 * Fraction(333, 106)
    upper_gap = 2 * Fraction(355, 113)
    lo, hi = Fraction(70, 100), Fraction(72, 100)
    p_lo = lo * (lo + upper_gap)
    p_hi = hi * (hi + lower_gap)
    assert 2*p_lo**2 + 15*p_lo + 75 - 5*lower_gap**2 < 0
    assert 2*p_hi**2 + 15*p_hi + 75 - 5*upper_gap**2 > 0
    for k in (0.99, 1.0, 1.01):
        radius = a + gap / k
        u0 = radial_total(0, k, a, radius)
        u3 = radial_total(3, k, a, radius)
        print(f"k={k:.2f}  |order 0|={abs(u0):.3g}  |order 3|={abs(u3):.7g}")
        assert abs(u0) < 1e-14
        if k == 1:
            assert abs(u3) < 1e-13
        else:
            assert abs(u3) > 1e-4
            assert (collision_polynomial(k*a, gap) > 0) == (k > 1)
