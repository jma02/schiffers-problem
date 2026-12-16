"""Exact coefficient checks and tests of the two deformations. Standard library."""
from fractions import Fraction as Q
from cmath import exp, pi
from math import factorial, log


def lag_average(poly, alpha):
    """Integrate polynomial in the backward lag against exp(-alpha*lag)."""
    return sum(c*Q(factorial(j), alpha**(j+1)) for j, c in enumerate(poly))


def coefficients(m, a, b, lam, shift):
    # y(T) = y0 + a*T^-m + b*T^(-m-1) + ...
    first = -m*a
    second = -(m+1)*b
    curvature = -(m+1)*first
    offsets = []
    for alpha in (3, -3):  # ray changes with the sign
        # (3) in the text, after removing -E. First correction is at T^-m.
        h_corr = lam*lag_average([first], alpha)
        leading = lam*lag_average([first], alpha)
        next_poly = [second, -curvature]
        if 2*m+1 == m+2:
            next_poly[0] += h_corr*first
            next_poly[1] -= lam*first**2
        following = lam*lag_average(next_poly, alpha)
        assert leading == Q(lam*first, alpha)
        assert following == Q(lam*second, alpha)-Q(lam*curvature, alpha**2)
        # Integrate along the bounded horizontal shift and divide by alpha.
        offsets.append((-leading*shift/alpha, -following*shift/alpha))
    assert offsets[0][0] == offsets[1][0]
    diff = offsets[0][1]-offsets[1][1]
    assert diff == Q(2*lam*shift*curvature, 3**3)
    assert (diff == 0) == (shift == 0)


def contours():
    for j in range(-100, 101):
        theta = 2*pi*j/300
        for t in (0, 0.25, 1, 2, 10, 300):
            v, w = 1+exp(-1j*theta)*t, 1+exp(1j*theta)*t
            assert min(abs(v), abs(w)) >= 0.499999*(1+t)
            for rho in (1, 3, 12):
                z = rho*exp(1j*theta)
                exponent = ((1-v)*z+1/z)/2
                assert abs(exponent.real-((1/z).real-rho*t)/2) < 1e-10
                if abs(j) == 100:
                    assert exponent.real <= -1/(4*rho)-rho*t/2+1e-9

    # The integrated Taylor polynomial has no residue at infinity.
    for n in (1, 4, 13):
        total = 0j
        for j in range(512):
            z = 8*exp(2j*pi*j/512)
            total += exp(-1.3/z)*sum((1+1j)**l/z**(l+1) for l in range(n))
        assert abs(total/512) < 1e-12

    d0, M = 0.125, 1024
    assert log(M*d0) > 2  # N! <= R^N in the short Taylor error
    assert d0*(M/2-1/(2*d0)) > 2  # damping on the remaining ray


if __name__ == "__main__":
    for m in range(1, 51):
        for a, b in ((1, 0), (-3, 7), (2, -1)):
            for shift in (-5, 0, 4):
                coefficients(m, a, b, 7, shift)
    contours()
    print("450 signed coefficient checks, 3618 tilted paths and 3 contour sums passed")
