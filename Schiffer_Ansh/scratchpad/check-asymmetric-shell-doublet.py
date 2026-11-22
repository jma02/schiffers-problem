"""Evaluate the first variations of the two analytic nodal walls at k=1."""

from decimal import Decimal, getcontext
from fractions import Fraction
from math import factorial, hypot, pi, sqrt


getcontext().prec = 60


def bessel(order, radius):
    """Ordinary J_order evaluated by its convergent series at radius < 8."""
    half = Decimal(radius) / 2
    term = half**order / factorial(order)
    value = term
    index = 0
    while abs(term) > Decimal("1e-56"):
        index += 1
        term *= -(half**2) / (index * (order + index))
        value += term
    return value


def j1_root(left, right):
    left, right = Decimal(left), Decimal(right)
    left_sign = bessel(1, left) > 0
    assert left_sign != (bessel(1, right) > 0)
    for _ in range(160):
        midpoint = (left + right) / 2
        if (bessel(1, midpoint) > 0) == left_sign:
            left = midpoint
        else:
            right = midpoint
    return (left + right) / 2


def bessel_bounds(order, radius):
    half = Fraction(radius) / 2
    term = half**order / factorial(order)
    total = term
    for index in range(1, 32):
        term *= -(half**2) / (index * (order + index))
        total += term
    other = total - term * half**2 / (32 * (order + 32))
    return min(total, other), max(total, other)


def verify_finite_test():
    # Paired consecutive alternating partial sums enclose each exact value.
    assert bessel_bounds(1, "3.831")[0] > 0 > bessel_bounds(1, "3.832")[1]
    assert bessel_bounds(1, "7.015")[1] < 0 < bessel_bounds(1, "7.016")[0]
    for radius, low, high in (("3.831", "-.419", "-.391"), ("7.015", ".291", ".309")):
        left, right = bessel_bounds(0, radius)
        assert Fraction(low) < left < right < Fraction(high)
    # |J0'| <= 1 extends these bounds to the exact roots.
    pi_upper = Fraction(22, 7)
    inner_low = Fraction("3.8")**2 * Fraction(".39")**2 / 2
    inner_high = Fraction("3.9")**2 * Fraction(".42")**2 / 2
    shell_low = 7**2 * Fraction(".29")**2 / 2 - inner_high
    shell_high = Fraction("7.1")**2 * Fraction(".31")**2 / 2 - inner_low
    assert shell_low > 0
    assert pi_upper * Fraction("3.9")**2 * shell_high / inner_low < 9**2
    assert 4 * pi_upper * Fraction("7.1")**2 * Fraction(".31")**2 / shell_low < 10**2
    radial_factor = Fraction("3.55")**12 / factorial(12)
    assert 1 + (Fraction("3.55") / 13)**2 < Fraction("1.1")**2
    assert Fraction(1, 9) - Fraction(10, 4) * Fraction("1.1") * radial_factor > Fraction(".08")


def main():
    verify_finite_test()
    roots = [j1_root(3, 4), j1_root(6, 8)]
    fifth = [bessel(5, r) / bessel(3, r) for r in roots]
    seventh = [bessel(7, r) / bessel(3, r) for r in roots]
    a = (seventh[0] - seventh[1]) / (fifth[0] - fifth[1])
    b = a * fifth[0] - seventh[0]
    print(f"A = {a:.14f}, B = {b:.14f}")
    for radius in roots:
        residual = -bessel(7, radius) + a * bessel(5, radius) - b * bessel(3, radius)
        assert abs(residual) < Decimal("1e-50")
        base = bessel(0, radius)
        modes = [-2 * bessel(order, radius) / base for order in (9, 4, 7)]
        print(f"r = {radius:.14f}    cos(8 theta) = {modes[0]:.12f}    "
              f"sin(3 theta) = {modes[1]:.12f}    sin(6 theta) = {modes[2]:.12f}")
    gap = bessel(0, roots[0])**2 - bessel(0, roots[1])**2
    print(f"Hadamard radial factor = {gap:.14f}")
    assert gap > 0
    a0, b0 = map(float, roots)
    ja, jb = (float(bessel(0, r)) for r in roots)
    inner = (a0 * ja)**2 / 2
    shell = (b0 * jb)**2 / 2 - inner
    response_bound = sqrt(pi * a0**2 * shell / inner)
    conormal_bound = 2 * pi * b0 * abs(jb) / sqrt(pi * shell)
    corrector = conormal_bound / 4 * (b0 / 2)**12 / factorial(12) * hypot(1, b0 / 26)
    print(f"Orders 12 and 13: response bound = {response_bound:.10f}, "
          f"conormal bound = {conormal_bound:.10f}, threshold = {1/response_bound-corrector:.10f}")


if __name__ == "__main__":
    main()
