"""Rational bounds for the radius-3/2 guard and the off-axis residual."""

from fractions import Fraction as F


def positive_log_bounds(argument, terms=52):
    """Enclose log(argument) for rational argument greater than one."""
    ratio = (argument - 1) / (argument + 1)
    assert 0 < ratio < 1
    lower = 2 * sum(ratio ** (2 * j + 1) / (2 * j + 1) for j in range(terms))
    remainder = 2 * ratio ** (2 * terms + 1) / ((2 * terms + 1) * (1 - ratio**2))
    return lower, lower + remainder


def main():
    radius, frequency = F(3, 2), F(1, 50)
    source_offset, source_weight = F(1, 4), F(1, 1000)
    log3_lower, log3_upper = positive_log_bounds(F(3))
    m_lower, m_upper = 1 / log3_upper, 1 / log3_lower
    sqrt13_upper = F(3605552, 1000000)
    assert sqrt13_upper**2 > 13
    equator = (sqrt13_upper + 2) / (sqrt13_upper - 2)
    least_static_modulus = m_lower * positive_log_bounds(equator)[0] - 1
    greatest_static_modulus = m_upper * positive_log_bounds(F(5))[1] - 1
    least_static_derivative = 2 * m_lower * (radius - 1) / (radius + 1) ** 3
    assert least_static_modulus > F(138, 1000)
    assert greatest_static_modulus < F(465, 1000)
    assert least_static_derivative > F(582, 10000)

    model_value_change = (radius**2 / 2 + m_upper * (radius + 1)) * frequency**2
    model_derivative_change = (radius + 3 * m_upper) * frequency**2
    a = least_static_modulus - model_value_change - F(1, 100)
    A = greatest_static_modulus + model_value_change + F(1, 100)
    b = least_static_derivative - model_derivative_change - F(5, 1000)
    assert a > F(12, 100) and A < F(1, 2) and b > F(5, 100)
    j0_lower = 1 - (frequency * radius) ** 2 / 6
    energy_cost = frequency**2 * radius * F(1, 2) ** 2 / (3 * j0_lower**2)
    assert energy_cost < F(51, 1000000) < F(12, 100) * F(5, 100)

    exp_bound = 1 / (1 - frequency * radius)
    ratio = source_offset / radius
    value_error = source_weight * exp_bound / (radius - source_offset)
    derivative_error = source_weight * exp_bound * (1 + 2 * ratio) / (radius - source_offset)**2
    assert value_error + F(1, 200) < F(1, 100)
    assert derivative_error + frequency * F(1, 200) < F(5, 1000)
    degree = 6
    value_tail = source_weight * exp_bound * ratio**(degree + 1) / (radius * (1 - ratio))
    derivative_tail = source_weight * exp_bound * ratio**(degree + 1) / radius**2 * (
        (3 * degree + 4) / (1 - ratio) + 3 * ratio / (1 - ratio)**2
    )
    print(f"Guard bounds (rounded): a {float(a):.7f}, A {float(A):.7f}, b {float(b):.7f}")
    print(f"Comparison energy bound (rounded): {float(energy_cost):.9f} versus 0.006")
    print(f"Point-source residual bounds (rounded): {float(value_error):.8f} and {float(derivative_error):.8f}")
    print(f"Tail bounds above degree {degree} (rounded): {float(value_tail):.3e} and {float(derivative_tail):.3e}")


if __name__ == "__main__":
    main()
