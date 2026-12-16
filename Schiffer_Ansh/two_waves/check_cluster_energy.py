"""Scalar checks for isolated-clusters-in-the-limit.md. Standard library."""
from cmath import exp
from fractions import Fraction
from math import log, pi


def rotation():
    for c in [1j, -2, exp(0.75j)]:
        for h in (0.5, 0.01, 0.00001):
            lam = h * c
            numerator = 3.5 * c
            energy = numerator / lam
            assert abs(energy.imag) < 1e-9 and energy.real > 0
            assert abs(lam * c.conjugate() / abs(c) - abs(lam)) < 1e-12


def squares():
    # A single directional derivative, exact rational arithmetic.
    F = Fraction
    for v, y, Y, dv, dy, dY in [(1, -2, 4, 5, 1, -1),
                                 (F(1, 4), 2, -3, -1, 2, 4),
                                 (0, 0, 1, 0, 0, 2)]:
        assert (dv * Y + v * dY)**2 - dv * (
            dv * Y**2 + 2 * v * Y * dY) == v**2 * dY**2
        for eps in [F(1, 10), F(1, 1000)]:
            z = y / (v + eps)
            derivative = 2 * z * dy - z**2 * dv
            assert dy**2 - dv * derivative == (dy - z * dv)**2


def annulus():
    # Unit outer disk, K = closed disk of radius r. Conductivity 1, Y=x.
    # v=log(1/rho)/L, y=r^2(1/rho-rho)cos(theta)/(1-r^2)
    # in the annulus, and v=1, y=Y in K. Include energy inside K.
    for r in [0.01, 0.1, 0.3, 0.6, 0.9, 0.99]:
        L = log(1/r)
        yy = pi*r*r + pi*r*r*(1+r*r)/(1-r*r)
        vvYY = pi*r*r/L
        # Integrate v^2 |grad Y|^2 in polar coordinates.
        upper = pi*r*r + pi*(1-r*r*(1+2*L+2*L*L))/(2*L*L)
        assert 0 < yy - vvYY < upper
        # Independently check the formulas by quadrature.
        n = 50000
        h = (1-r)/n
        sy = su = pi*r*r
        for j in range(n):
            rho = r + (j+0.5)*h
            f = r*r*(1/rho-rho)/(1-r*r)
            df = -r*r*(1/rho**2+1)/(1-r*r)
            sy += pi*h*(rho*df**2 + f**2/rho)
            su += 2*pi*h*rho*(log(1/rho)/L)**2
        assert abs(sy-yy) < 2e-6 * yy
        assert abs(su-upper) < 1e-7 * upper


if __name__ == "__main__":
    rotation()
    squares()
    annulus()
    print("Cluster energy checks passed.")
