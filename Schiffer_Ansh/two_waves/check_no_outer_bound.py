"""Finite checks accompanying paired-continuation-without-an-outer-bound.md.

Python 3, standard library only. The analytic estimates are in the note.
"""
import cmath
from math import cos, exp, pi, sin, sqrt


def barrier():
    # Normalize a_T to 1. If |f|>=1, (5) gives |Re f|<=|f|/2.
    checked = 0
    for size in (1.0, 1.001, 2.0, 10.0, 1.e3, 1.e6):
        for j in range(1440):
            z = size * cmath.exp(2j*pi*j/1440)
            if abs(z.real) > size/4 + 0.25:
                continue
            assert (1-z*z).real >= 1+size**2/2 - 1.e-12*size**2
            assert cmath.sqrt(1-z*z).real >= (1-1.e-12)*size/sqrt(2)
            checked += 1
    print("Square-root checks:", checked)


def split():
    # log of the path length times the coefficient bound on the final part
    # and normalized bound on the variation integral on the initial part.
    for c in (0.1, 1.0, 12.0):
        c0 = c+2
        for R in (2, 10, 100, 1.e6):
            for log_depth_ratio in (0.1, 10, 1.e3, 1.e10):
                regular = min(c0*R, log_depth_ratio)
                assert R*regular <= (c0+1.e-12)*R**2
                if log_depth_ratio > c0*R:
                    assert -c0*R+c*R <= -R
    print("Normal segment estimates checked.")


def radial():
    # First summands of the two exponents, multiplied by sqrt(s) and s.
    # Use a cancellation-free denominator for the Poisson kernel.
    lower_inner = lower_outer = 1.
    for j in range(4, 40):
        s = 2.**(-j)
        r = exp(-s)
        for i in range(-100, 101):
            theta = s*i/100
            z = r*complex(cos(theta), sin(theta))
            inner = 0.5*sqrt(s)*((1-z)**(-0.5)).real
            outer = 0.5*s*(1-r)*(1+r)/abs(1-z)**2
            lower_inner = min(lower_inner, inner)
            lower_outer = min(lower_outer, outer)
    assert lower_inner > 0.35 and lower_outer > 0.45
    print("Minimum scaled first terms:", lower_inner, lower_outer)


if __name__ == "__main__":
    barrier()
    split()
    radial()
