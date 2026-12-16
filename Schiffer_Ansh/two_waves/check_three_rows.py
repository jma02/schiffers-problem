"""Checks for three-real-fields-near-the-crossing.md. Standard library.

The nonvanishing of the radial pair is checked in check_exterior_radii.py.
These tests cover algebraic examples and orientations only.
"""
from math import sinh, cosh, cos, sin, pi, log
from cmath import exp
from fractions import Fraction as F


def flux():
    # u = x^2 + 2xy + 3y^2 + log(r). On the annulus eps < r < R
    # the integral of Delta u is 8 times area. Use the derivative
    # from the central disk INTO the fluid at eps.
    def trace(radius):
        complex_integral = normal = 0
        n = 96
        for j in range(n):
            unit = exp(2j*pi*j/n)
            z = unit*radius
            x, y = z.real, z.imag
            ux = 2*x+2*y+x/radius**2
            uy = 2*x+6*y+y/radius**2
            normal += (ux*x+uy*y)*2*pi/n
            complex_integral += (ux-1j*uy)/2*1j*z*2*pi/n
        assert abs(complex_integral-.5j*normal) < 1e-11
        return normal
    for R in (.1, 1., 2.):
        eps = R/4
        assert abs(trace(R)-trace(eps)-8*pi*(R*R-eps*eps)) < 1e-10
    print("Checked complex derivative orientation and inner flux sign")


def columns():
    offset = log(26.1975756/19.9098813)

    def pair(f, y, m, ratio):
        return f(m*(y+offset)), ratio*f(m*y)

    for y in (0., .00001, .15, .32):
        for a, b in ((1., -1.), (3., -.1), (.2, -4.)):
            c, d = pair(cosh, y, 1, a)
            e, f = pair(cosh, y, 20, b)
            g, h = pair(sinh, y, 1, a)
            i, j = pair(sinh, y, 20, b)
            det = c*f-d*e
            assert det < 0 and (g*j-h*i < 0 if y > 0 else g*j-h*i == 0)
            M = ((g*f-h*e)/det, (h*c-g*d)/det,
                 (i*f-j*e)/det, (j*c-i*d)/det)
            assert M[1] != 0 and M[2] != 0
            # n_c=(cos t,cos(20t)), n_s=(-sin t,-sin(20t)).
            # Sine coefficients at 2 and 40 give the off-diagonal test.
            vals = []
            for k in range(256):
                t = 2*pi*k/256
                p, q = cos(t), cos(20*t)
                vals.append(-sin(t)*(M[2]*p+M[3]*q)
                            +sin(20*t)*(M[0]*p+M[1]*q))
            for m, target in ((2, -M[2]/2), (40, M[1]/2)):
                coef = sum(sin(m*2*pi*k/256)*v for k, v in enumerate(vals))/128
                assert abs(coef-target) < 1e-11*max(map(abs, M))
    print("Checked both harmonic coefficients including at the transition")


def eliminate():
    # Example of (9), D=t^2-r, p=t+1, q=t-1.
    # Eliminate t from (Y-1)t + Y+1 and t^2-r.
    for t in (F(-1), F(3, 7), F(1), F(7, 2)):
        for r in (t*t, F(9, 25), F(4)):
            for Y in (F(1), F(0), F(-4, 7)):
                p, q = t+1, t-1
                A, B = (Y-1)**2, Y+1-(Y-1)*t
                assert A*(t*t-r)+B*(p*Y-q) == (Y+1)**2-r*(Y-1)**2
    print("Checked polynomial elimination example over the rationals")


if __name__ == "__main__":
    flux()
    columns()
    eliminate()
