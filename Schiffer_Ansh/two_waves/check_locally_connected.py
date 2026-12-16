"""Checks for locally-connected-mixture-limits.md. Standard library only."""
from math import cos, sin, tan
from cmath import exp
from fractions import Fraction as F


def stream_gradient(f, fs, ft):
    return ((f.conjugate() * ft).imag, -(f.conjugate() * fs).imag)


def fields(s, t, a, b):
    # Both solve Helmholtz with k^2 = a^2 + b^2.
    p = exp(1j * a * s)
    u, v = p * cos(b*t), p * sin(b*t)
    return (v, 1j*a*v, b*u), (u, 1j*a*u, -b*v)


def polarization():
    for s in (-0.3, 0.2, 1.0):
        for t in (0, 0.02, 0.45):
            for a, b in ((2, 3), (-4, 1)):
                A, U = fields(s, t, a, b)

                def total(z):
                    return stream_gradient(*(x-z*y for x, y in zip(A, U)))

                f, g = total(0), stream_gradient(*U)
                for z in (1+2j, -0.7j, 3.5-0.001j, tan(b*t)):
                    direct = total(z)
                    for n in (0, 1):
                        c = total(1)[n] - f[n] - g[n]
                        d = total(1j)[n] - f[n] - g[n]
                        pred = f[n]+abs(z)**2*g[n]+z.real*c+z.imag*d
                        assert abs(pred-direct[n]) < 1e-10
                    if t == 0:
                        assert abs(direct[0] - z.imag*b) < 1e-12
                    if z == tan(b*t):
                        assert max(map(abs, direct)) < 1e-10


def bounded_combinations():
    # L1 and L2 proportional. Coefficients can diverge on the circle
    # of lambdas even though the combination has a uniform limit.
    for n in (8, 64, 1024, 2**40):
        a, b = F(n), F(2*n+1)+F(1, n)
        re, im = a/(a*a+b*b), b/(a*a+b*b)
        for k in range(-20, 21):
            s = F(k, 20)
            value = (-2*s*re + s*im)/(re**2 + im**2)
            assert abs(value - s) <= F(1, n)


if __name__ == "__main__":
    polarization()
    bounded_combinations()
    print("Stream polarization, trace sign and dependent coefficients passed.")
