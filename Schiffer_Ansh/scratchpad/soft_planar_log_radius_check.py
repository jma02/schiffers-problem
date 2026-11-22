"""Exact arithmetic for the planar logarithmic-radius bound 1/128."""

from fractions import Fraction as F
from math import factorial, isqrt


def sqrt_lower(number, places=7):
    scale = 10 ** places
    return F(isqrt(number.numerator * scale ** 2 // number.denominator), scale)


def exp_upper(number, degree=64):
    tail_ratio = number / (degree + 2)
    assert 0 <= tail_ratio < 1
    partial = sum(number ** j / factorial(j) for j in range(degree + 1))
    return partial + number ** (degree + 1) / factorial(degree + 1) / (1 - tail_ratio)


# Gamma(3/4) = integral of 4 u^2 exp(-u^4). Beyond b the integrand is
# at most b^(-1) times the density 4u^3 exp(-u^4).
b = F(3, 2)
gamma_upper = sum(
    4 * (-1) ** j * b ** (4 * j + 3) / ((4 * j + 3) * factorial(j))
    for j in range(33)
)
gamma_upper += 1 / (b * sum(b ** (4*j) / factorial(j) for j in range(33)))
assert gamma_upper < F(1226, 1000)

# J_0 decreases on [0,2.4] because J_1(x)/(x/2) >= 1 - x^2/8.
# The alternating series for J_0(2.4) after its first negative term
# gives a strict lower bound by stopping after j=5.
assert sum((-F(36, 25)) ** j / factorial(j) ** 2 for j in range(6)) > 0
length_lower = F(24, 5) * sqrt_lower(F(2))
pi_lower, pi_upper = F(223, 71), F(22, 7)
s = F(9, 5)
row_bound = (1 + s ** 2) * gamma_upper ** 2 / (
    4 * sqrt_lower(pi_lower) * s * sqrt_lower(s)
)
projected_bound = 1 / (2 * s * length_lower) + (
    1 + s ** (-2)
) / sqrt_lower(pi_lower * length_lower)
kernel_sum = row_bound + projected_bound

# Euler's constant is H_1000 - log(1000) with a strictly positive
# quantity subtracted. The logarithm lower bound needs no decimal log.
harmonic_sum = sum(F(1, j) for j in range(1, 1001))
log_lower = F(69077, 10000)
assert exp_upper(log_lower) < 1000
euler_upper = harmonic_sum - log_lower
assert euler_upper < F(578, 1000)

# For k cap_log(K) <= 1/128, require log(256/s)-gamma > 2*pi*C.
assert exp_upper(euler_upper + 2 * pi_upper * kernel_sum) < 256 / s
print(f"Verified k cap_log(K) <= 1/128, kernel sum < {float(kernel_sum):.8f}.")
