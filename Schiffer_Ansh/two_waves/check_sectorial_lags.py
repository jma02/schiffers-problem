"""Checks of the lag estimates and coefficient comparison at a reflected end."""
from cmath import exp
from math import pi, sin
import numpy as np


def lag_tests():
    eps = pi/48
    alpha = exp(0.31j)
    # Gauss-Legendre on unit panels with exponential damping on both rays.
    x, weights = np.polynomial.legendre.leggauss(16)
    t = np.arange(480)[:, None] + (x+1)/2
    for sign, angle in [(1, -pi/2+2*eps), (-1, 3*pi/2-2*eps)]:
        step = exp(1j*angle)/alpha
        a = sign*alpha
        assert (a*step).real >= 0.99*sin(2*eps)
        for theta in np.linspace(-pi/2+4*eps, pi/2+6*eps, 127):
            T = exp(1j*theta)/alpha
            for length in (0, 0.25, 0.95, 1, 1.1, 2, 10, 100):
                assert abs(T-step*length) >= 0.99*sin(eps)*(1+length)
        lag = t*step
        weight = np.exp(-a*lag)*step*(weights/2)
        assert abs(weight.sum()-1/a) < 1e-12
        assert abs((weight*lag).sum()-1/a**2) < 1e-12
        assert abs((weight*(1/a-lag)).sum()) < 1e-12
        # The two first corrections in the derivative cancel for m=1.
        T = 100*exp(1j*(pi/2+5*eps))/alpha
        yp = -1/T**2
        ypp = 2/T**3
        integrand = yp-lag*ypp+T*yp**2*(1/a-lag)
        assert abs((weight*integrand).sum()-(yp/a-ypp/a**2)) < 1e-15


def shift_tests():
    for m in range(1, 11):
        assert 3*m+1 >= m+3 and 2*m+2 >= m+3
        for alpha in (1, 1j, 1.4-0.3j):
            for n in range(-4, 5):
                C = 2j*pi*n/alpha
                assert abs(exp(alpha*C)-1) < 1e-12
                am = 0.8+0.5j
                anext = -0.7+1j
                coeff = [(m+1)*anext*C/a**2+m*(m+1)*am*C/a**3
                         for a in (alpha, -alpha)]
                assert abs(coeff[0]-coeff[1]-2*m*(m+1)*am*C/alpha**3) < 1e-10
                assert (abs(coeff[0]-coeff[1]) < 1e-10) == (n == 0)


if __name__ == "__main__":
    lag_tests()
    shift_tests()
    print("2032 lag separations, two lag moment tests, 270 shift tests passed")
