"""Check high-mode height formulas on translated soft and hard spheres."""

from cmath import exp
from math import factorial, log, sqrt

from axis_mode_optics_test import soft_sphere


def divided_associated(m, degree, cosine):
    """Normalized associated Legendre values after removing sin(theta)^m."""
    base = (-1)**m * sqrt(factorial(2*m)) / (2**m * factorial(m))
    values = [base, sqrt(2*m + 1) * cosine * base]
    for ell in range(m+2, degree+1):
        value = ((2*ell-1)*cosine*values[-1]
                 - sqrt((ell-1)**2-m*m)*values[-2]) / sqrt(ell*ell-m*m)
        values.append(value)
    return values[:degree-m+1]


def divided_pattern(m, a, mu, k, height, coefficients):
    degree = len(coefficients) - 1
    test = divided_associated(m, degree, mu)
    incident = divided_associated(m, degree, a)
    # The remaining real common factor h_a^(2m) cancels in every ratio.
    zonal = sum(coefficients[ell]*incident[ell-m]*test[ell-m]
                for ell in range(m, degree+1))
    return exp(1j*k*height*(a-mu)) * zonal


def hard_sphere(k, radius, degree):
    x = k*radius
    soft = soft_sphere(k, radius, degree+1)
    quotient = [k*value/(1j*(2*ell+1)) for ell, value in enumerate(soft)]
    hankel = [-1j*exp(1j*x)/x, -exp(1j*x)*(1+1j/x)/x]
    for ell in range(1, degree+1):
        hankel.append((2*ell+1)*hankel[-1]/x - hankel[-2])
    coefficients = []
    for ell in range(degree+1):
        derivative_j = ell*hankel[ell]*quotient[ell]/x - hankel[ell+1]*quotient[ell+1]
        derivative_h = ell*hankel[ell]/x - hankel[ell+1]
        coefficients.append(1j*(2*ell+1)*derivative_j/(k*derivative_h))
    return coefficients


def check(k, a, height, coefficients, condition):
    for m in (5, 15, 30, 45):
        def amplitude(mu):
            return divided_pattern(m, a, mu, k, height, coefficients)
        forward = amplitude(a)
        mu = -0.18
        error = abs(amplitude(mu) / forward - exp(1j*k*(a-mu)*height))
        tau = k*log(m+2)**2
        ends = [sign * log(abs(amplitude(a+sign*1j*tau/k).real / forward.real)) / tau
                for sign in (-1, 1)]
        gamma = 0.2
        support = log(abs(amplitude(a+1j*gamma*m/k).real / forward.real)) / m
        print(condition, m, f"real-latitude error {error:.4g}, signed heights {ends[0]:.7f}, "
                 f"{ends[1]:.7f}, fixed-tilt support {support:.7f}")
    assert error < 0.02 and max(abs(value-height) for value in ends) < 0.02
    assert abs(support - gamma*height) < 0.002


def main():
    k, radius, a, height = 1.7, 1.0, 0.53, 1.35
    for condition, solve in (("soft", soft_sphere), ("hard", hard_sphere)):
        check(k, a, height, solve(k, radius, 65), condition)


if __name__ == "__main__":
    main()
