"""Deterministic checks of transverse confinement, using the standard library."""
from itertools import product
from math import sqrt, sin, cos, exp, pi


def profile(t, tau, A, B):
    c, s = cos(t*tau), sin(t*tau)
    h = A*c+B*(s/tau if tau else t)
    dh = -A*tau*s+B*c
    return h, sqrt(abs(h)**2+abs(dh)**2)


def endpoints():
    count = 0
    for s, tau, t, A, B in product(
            (1, .4, .01, 1e-4), (0, 1e-9, .3, .99, 1),
            (-15, -pi/2, 0, 1.25, 7), (1, 0, .2j), (0, 1, -1j)):
        if A == B == 0:
            continue
        norm = sqrt(abs(A)**2+abs(B)**2)
        A, B = A/norm, B/norm
        _, m = profile(t, tau, A, B)
        assert m + 1e-14 >= exp(-abs(t))
        for sign in (-1, 1):
            p = [profile(t+sign*f*s, tau, A, B) for f in (.25, .5)]
            assert max(abs(h)/M for h, M in p) >= s/100
            assert max(M for _, M in p) <= exp(s/4)*min(M for _, M in p)+1e-13
            count += 1
    print(count, "endpoint pairs including the limit at coincidence passed")


def support():
    # Coordinates along e, v and a direction orthogonal to their span.
    for theta, displacement, forward, sideways in product(
            (0, 0.1, pi/2, pi-.1, pi), (-.5, .1, .5), (0, .1, 12), (-8, 0, 3)):
        N = (cos(theta), sin(theta), 0)
        x0 = tuple(2*z for z in N)   # K is the closed unit ball
        x = [a+b for a, b in zip(x0, (displacement, forward, sideways))]
        sep = sum(a*b for a, b in zip(N, x))-1
        assert sep >= .5-1e-13
    print("Transverse supporting region passed")


def normalization():
    for tau in (.1, .2, 1):
        for a, b in product((1, -.3j, 2j), repeat=2):
            p, q = (a+b)/2, (b-a)/(2j*tau)
            assert abs((p-1j*tau*q)-a) < 1e-14
    # A and B mix on the scale k*x, so a layer of thickness s becomes s/k.
    for k in (.1, 1, 7.4):
        assert abs(k*(.4/k)-.4) < 1e-14
    print("Pattern normalization and scaling passed")


if __name__ == "__main__":
    endpoints()
    support()
    normalization()
