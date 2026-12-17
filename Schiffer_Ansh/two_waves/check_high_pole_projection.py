"""Checks of finite-window formulas for a high-order pole. Requires SymPy."""
from fractions import Fraction as F
from math import comb, factorial, log
from cmath import exp
import sympy as sp


def gaussian_coefficients():
    u, v = sp.symbols("u v")
    # Test the recurrence on monomials of the angular amplitude.
    for k in range(8):
        g = sp.series((v+2*sp.I*sp.asin(u/2))**k/sp.sqrt(1-u**2/4),
                      u, 0, 12).removeO().expand()
        a = [sp.factorial2(2*j-1)*g.coeff(u,2*j) for j in range(6)]
        for j in range(5):
            assert sp.expand(2*(j+1)*a[j+1]-(j+sp.Rational(1,2))**2*a[j]
                             +a[j].diff(v,2)) == 0
    print("Gaussian recurrence through order 5 passed")


def powers():
    for m in range(2,501):
        p = F(m+1,2)
        D = 10
        d = F(m-1,2)
        assert p < D*d
        assert d < d+F(1,2) < d+1 == p
        assert m+3-d > 1 and D*(m+3) < 10*(m+5)
        assert F(m,2) < p
        step = 2*m
        assert float(d)*log(2)/step < 1/4
        assert d + F(1,2) - d/step > d
    for N in range(1,31):
        x = 4
        cost = sum(F(comb(N,j)*(N*x)**j, factorial(j)) for j in range(N+1))
        assert cost <= 2**N*sum(F((N*x)**j, factorial(j)) for j in range(N+1))
    print("Moment count, truncation and disk propagation margins passed")


def disk_estimates():
    # Scalar disk Green quotient at non-tangential points.
    def green(z,w):
        return log(abs((1-w.conjugate()*z)/(z-w)))

    for v in [0,0.35j,-0.43,0.87+0.08j]:
        P = (1-abs(v)**2)/abs(1-v)**2
        for c in [-3,0,2]:
            for n in [12,16,20]:
                e = 2.**(-n)
                w = (1-e)*exp(1j*c*e)
                assert abs(green(v,w)/green(0,w)-P) < 1500*e
    # At fixed hyperbolic distance, a disk rescaling preserves the kernel.
    for n in (2,5,9,12):
        a = 1-2.**(-n)
        f = lambda z: (a+z)/(1+a*z)
        v, w = 0.4j, -0.4+0.1j
        assert abs(green(v,w)-green(f(v),f(w))) < 1e-11
    print("Green quotient and disk invariance passed")


if __name__ == "__main__":
    gaussian_coefficients()
    powers()
    disk_estimates()
