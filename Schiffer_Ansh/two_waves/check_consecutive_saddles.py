"""Checks of lift conventions, pole cases and (11) for opposite waves."""
from math import cos, sin, pi, sqrt, exp, erfc
from cmath import exp as cexp
import numpy as np


def lifts():
    L = np.log(1.7)+1j*pi
    for m in range(-8, 9):
        for x in (0.31+1.3j, -0.2+3.1j, 0.5-6.32j):
            h = 2+1j*pi*m
            z, v = h-x-np.log(2), h+x-np.log(2)-L
            T, s = (-1)**m*cexp(h), (-1)**m*cexp(x)
            assert abs(s*cexp(z)-T/2) < 1e-12
            assert abs(cexp(L+v)/s-T/2) < 1e-12
            assert abs(z.imag+(x-1j*pi*m).imag) < 1e-12
            assert abs(v.imag-(x+1j*pi*m-L).imag) < 1e-12
            assert abs(x+1j*pi-1j*pi*(m+1)-(x-1j*pi*m)) < 1e-12
            assert abs(x+1j*pi+1j*pi*(m+1)-(x+1j*pi*m)-2j*pi) < 1e-12


def pole_cases():
    for ratio in (0.2, 0.9, 1, 1.01, 5):
        for j in range(200):
            r = ratio*cexp(2j*pi*j/200)
            if j in (0, 100):
                if ratio == 1:
                    assert abs(r*r-1) < 1e-13
                    continue
                if ratio > 1:
                    assert (ratio+1/ratio)/2 > 1
                    continue
                r = abs(r)
            elif ratio > 1 and r.real > 0:
                r = -r
            p = 1-(r+1/r)/2
            assert abs(p) > 1e-9 and abs(p-2) > 1e-9
            assert abs(p.imag) > 1e-9 or p.real < 2


def gaussian():
    for b in (-2, -1, 0, 1, 2):
        desired = 0.5*exp(b*b/2)*erfc(b/sqrt(2))
        # Trapezoidal integration in scaled angle with the denominator
        # computed by expm1.  A_*=3 here is already strictly above -b.
        t = np.arange(-16., 16., 0.005)
        a = 3+1j*t
        values = []
        for T in (2500, 10000, 40000):
            power = 2*T*np.sinh(a/(2*sqrt(T)))**2
            denom = sqrt(T)*np.expm1((a+b)/sqrt(T))
            val = np.sum(np.exp(power)/denom)*0.005/(2*pi)
            assert abs(val.imag) < 1e-10
            values.append(abs(val.real-desired))
        assert values[-1] < 0.002 and values[-1] < 0.55*values[0]


def tails():
    rays = [cexp(2j*pi*j/360) for j in range(360)]
    for j in range(360):
        z = cexp(2j*pi*j/360)
        assert any((z*w).real >= 0.5 and w.real >= -cos(pi/4) for w in rays)


if __name__ == "__main__":
    lifts()
    pole_cases()
    gaussian()
    tails()
    print("51 lifted pairs, 1000 pole choices, 5 Gaussian limits and 360 tail rays passed")
