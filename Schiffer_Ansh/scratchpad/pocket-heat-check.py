"""Rational upper certificates for the two rectangular Dirichlet heat traces."""

from fractions import Fraction as F


def exp_partial(x, order=32):
    term = F(1)
    result = term
    for n in range(1, order + 1):
        term *= x / n
        result += term
    return result, term


def exp_upper(x, order=32):
    partial, last = exp_partial(x, order)
    assert 0 <= x < order + 2
    return partial + last * x / (order + 1) / (1 - x / (order + 2))


def neg_exp_upper(x):
    assert x >= 0
    lower, _ = exp_partial(x)
    return 1 / lower


def theta_upper(a, count=18):
    partial = sum(neg_exp_upper(a * m*m) for m in range(1, count + 1))
    first = neg_exp_upper(a * (count + 1)**2)
    ratio = neg_exp_upper(a * (2 * count + 3))
    return partial + first / (1 - ratio)


def normalized_trace_upper(side_multiple):
    scale = F(99, 2)
    transverse = 1 + neg_exp_upper(3 * scale) / (1 - neg_exp_upper(5 * scale))
    return exp_upper(F(1, 2)) * theta_upper(50 / side_multiple**2) * transverse


outer = normalized_trace_upper(F(301, 10))
pocket = normalized_trace_upper(F(6))
assert outer < F(540, 100)
assert pocket < F(42, 100)
print('Certified upper bounds on exp(50) * heat trace: 5.40 and 0.42.')
