"""Finite examples for plane-waves-plus-regular-densities.md.

These tests use k=1 in three dimensions and the probability measure
on the unit sphere, for which H(x)=sin(|x|)/|x|.
"""
from cmath import exp, sin as csin, sqrt as csqrt
from math import sin, cos, pi, sinh


def strip():
    # Average exp(T theta.a) times exp(-T) over the unit sphere.
    for t in (2., 5., 10., 23.):
        cap = (1-exp(-2*t)).real/(2*t)
        assert abs(cap-sinh(t)*exp(-t)/t) < 1e-14
        for s in (-30., .4, 2., 40.):
            r = csqrt(s*s+(.37-1j*t)**2)
            assert abs(csin(r)/r)*exp(-t).real <= cap+1e-12
        if t > 5:
            assert cap+exp(-t*.5).real < .1
    print("Strip domination sampled with a constant spherical density")


def frequencies():
    # Check the mean square in (6) over exact periods.
    for n in (1, 3, 6, 7):
        sigma = n/8
        a, b = 2+3j, -1+2j
        total = 0
        for m in range(256):
            s = 16*pi*m/256
            value = (a*exp(1j*(1-sigma)*s)+b*exp(-1j*(1+sigma)*s)).imag
            total += value**2
        assert abs(total/256-(abs(a)**2+abs(b)**2)/2) < 1e-12
    # When sigma=0, conjugate coefficients can give an exact cancellation.
    for m in range(101):
        assert abs((a*exp(1j*m)+a.conjugate()*exp(-1j*m)).imag) < 1e-14
    print("Separated frequencies and the opposite exception checked")


def radial_zero():
    eps = .01
    radii = []
    for j in range(81):
        projection = j/40-1
        def f(r):
            return sin(r)/r + eps*cos(projection*r+.3)
        lo, hi = pi-.05, pi+.05
        assert f(lo)>0 and f(hi)<0
        for _ in range(50):
            r = (lo+hi)/2
            if f(r) > 0:
                lo = r
            else:
                hi = r
        assert abs(f(r)) < 1e-14
        slope = (r*cos(r)-sin(r))/r**2 - eps*projection*sin(projection*r+.3)
        assert slope < -.28
        radii.append(r)
    assert max(radii)-min(radii) > .04
    print("Standing-wave example, sampled radii:", min(radii), max(radii))


if __name__ == "__main__":
    strip()
    frequencies()
    radial_zero()
