"""Local numerical checks for common-material-up-to-the-outer-wall.md.

Only sample calculations are tested here. No obstacles are inferred
from the samples.
"""
from math import cos, pi, log, sqrt
from cmath import exp


def selection():
    # From minimality of b+y0^2, a point with |y-y0|<=M*b obeys
    # d >= b + y0^2 - y^2. Sample a collection on curved profiles.
    for k in range(2, 8):
        h = 10.**(-k)
        grid = [(h*(1 + .8*cos(t*18)) + .1*(t-sqrt(h))**2, t)
                for t in (j/5000 for j in range(-500, 501))]
        b, y0 = min(grid, key=lambda item: item[0]+item[1]**2)
        for d, y in grid:
            assert d >= b+y0*y0-y*y-1e-12
            for M in (1, 3, 10):
                if abs(y-y0) <= M*b:
                    assert d >= b*(1-2*abs(y0)*M-M*M*b)-1e-12
    print("Arclength penalty and relative clearance bounds checked")


def barriers():
    A, B, L = 160, 32, 8
    for l in (1e-4, 1e-6, 1e-8):
        eps = sqrt(l)
        for slope in (0, 1):
            for j in range(81):
                d = 2*l*j/80
                for y in (0., l/2, 1.5*l, 2*l):
                    u = (slope+A*eps)*d-B*eps*d*d/l+L*eps*y*y/l
                    assert u >= 0
                    if d >= l/2 or y >= l/2:
                        assert u >= slope*d+eps*l-1e-14
                    for curvature in (-3., 0., 3.):
                        lap = ((slope+A*eps)*curvature
                               - B*eps/l*(2+2*d*curvature)+2*L*eps/l)
                        assert lap+u < 0
    print("Distance barrier inequalities checked for both slopes")


def kernel():
    # |u(y)| <= C |y| cancels the singular derivative at p=0.
    # For |y| >= 2h use Taylor's formula along a segment of length h.
    for h in (.03, .003, .0003):
        for r in (2*h, 3*h, 10*h, .6):
            for j in range(180):
                y = r*exp(2j*pi*j/180)
                derivative = -y.real/r**2
                remainder = (log(abs(y-h))-log(r))/h-derivative
                assert r*abs(remainder) <= 2*h/r+1e-10
    print("Weighted logarithmic difference quotients checked")


if __name__ == "__main__":
    selection()
    barriers()
    kernel()
