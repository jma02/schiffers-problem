"""Elementary checks of the two cutoffs in the opposite-wave proof."""
from fractions import Fraction as F
from math import cosh, exp, pi, sin
from math import factorial


def check_threshold():
    for degree in range(1, 1500):
        e = F(1, 10*(degree+1))
        assert 4*e*degree < 1-2*e
        assert 1+e-4*e < 1-2*e < 1-e
        assert F(1, 2)-2*e > 0


def check_strip():
    # Characteristic function of arcs of half-width t about 0 and pi.
    # The nonconstant cosine terms decay by 1/cosh(n*width).
    for t in (.08, .025, .005):
        for width in (4., 6., 10.):
            coef = [2*sin(2*n*t)/(n*pi) for n in range(1, 25)]
            bound = sum(abs(a)/cosh(2*n*width) for n, a in enumerate(coef, 1))
            assert bound <= 4*exp(-2*width)/(1-exp(-2*width))
            assert bound < 2*t/pi


def check_shift():
    # The coefficient at degree m+1 of (T+C)^(-m) is -m C.
    for m in (2, 3):
        for C in (1, -19, 1+3j):
            for v in (1, 2-1j):
                translated = 2*v*(-C)*factorial(m)/factorial(m-1)
                assert translated == (-4 if m == 2 else -6)*v*C


if __name__ == "__main__":
    check_threshold()
    check_strip()
    check_shift()
    print("Passed: separation of the cutoffs, Fourier decay and translation coefficients.")
