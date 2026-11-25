"""Check signed changes of angle at a meridian pole from the zonal harmonics."""

from fractions import Fraction
from math import atan2, cos, pi, sin


def zonal_coefficients(degree, transverse_dimension):
    coefficients = [Fraction(1)]
    for j in range(1, degree // 2 + 1):
        previous = coefficients[-1]
        coefficients.append(
            -previous * (degree - 2 * j + 2) * (degree - 2 * j + 1)
            / (2 * j * (2 * j + transverse_dimension - 2))
        )
    return coefficients


def normalized_angular_data(coefficients, theta):
    x, y = cos(theta), sin(theta)
    degree = 2 * (len(coefficients) - 1)
    value, derivative = 0.0, 0.0
    for j, exact in enumerate(coefficients):
        a, b = degree - 2 * j, 2 * j
        c = float(exact)
        value += c * x**a * y**b
        if a:
            derivative -= c * a * x ** (a - 1) * y ** (b + 1)
        if b:
            derivative += c * b * x ** (a + 1) * y ** (b - 1)
    return value, derivative


def angle_increment(values):
    return sum(atan2((b * a.conjugate()).imag, (b * a.conjugate()).real)
               for a, b in zip(values, values[1:]))


def check_pole(dimension, soft):
    mu = dimension - 1
    one = zonal_coefficients(2 + soft, mu)
    two = zonal_coefficients(4 + soft, mu)
    zero_ratio = -1 / one[1]
    assert two[0] + two[1] * zero_ratio + two[2] * zero_ratio**2 < 0

    stationary_one, stationary_two, common, field = [], [], [], []
    for i in range(1001):
        theta = (1000 - i) * pi / 2000
        frame = complex(cos(theta), sin(theta))
        p, dp = normalized_angular_data(one, theta)
        q, dq = normalized_angular_data(two, theta)
        stationary_one.append(frame * complex(2 * p, dp))
        stationary_two.append(frame * complex(4 * q, dq))
        common.append(frame * complex(2 * p * q, p * dq - q * dp))
        field.append(complex(p, 0.05 * q))
    for samples, expected in (
        (stationary_one, pi / 2),
        (stationary_two, 3 * pi / 2),
        (common, pi / 2),
    ):
        assert abs(angle_increment(samples) - expected) < 1e-9
    assert abs(angle_increment(field) - pi) < 0.24


if __name__ == "__main__":
    tested = 0
    for dimension in range(3, 45):
        for soft in (False, True):
            check_pole(dimension, soft)
            tested += 1
    print(f"{tested} pole models passed the exact interlacing and signed-turn checks.")
