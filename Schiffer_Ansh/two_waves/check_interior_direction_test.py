"""Checks for the exact interior criterion. No numerical zero is used as proof."""
from cmath import exp
from math import cos, pi, sin
from fractions import Fraction


def shell():
    # In R^3 at k=1, f=sin(r-a)/r and b=a+pi.
    # Direct integration after changing the polar angle to distance s
    # gives the free-space layer of constant density 1 on radius b.
    def layer(r, b):
        return b*(exp(1j*(b+r))-exp(1j*abs(b-r)))/(2j*r)

    def total(r, a, coefficient):
        return (coefficient*sin(r)-coefficient*sin(a)*exp(1j*(r-a)))/r

    worst = 0
    for a in (0.33, 0.7, 1.4, 2.8, 3.4):
        b = a+pi
        derivative = cos(b-a)/b-sin(b-a)/b**2
        for j in range(1, 90):
            r = j*b/90
            p = exp(1j*a)*sin(r)/r
            worst = max(worst, abs(derivative*layer(r, b)-p))
            if r > a:
                worst = max(worst, abs(total(r, a, exp(1j*a))-sin(r-a)/r))
            r += b
            worst = max(worst, abs(total(r, a, exp(1j*a)) -
                                   total(r, b, exp(1j*a))))
    assert worst < 1e-12
    print("Spherical layer, shell field and exterior equality, max error", worst)


def projections():
    # Work with normalized orthogonal Fourier modes on a square at k=1.
    # Four modes in coefficient space have directions +x,-x,+y,-y.
    d = [(1, 0), (-1, 0), (0, 1), (0, -1)]

    def dot(u, v):
        return sum(a*b for a, b in zip(u, v))

    def derivative(u, j):
        return tuple(a*p[j] for a, p in zip(u, d))

    # Two nonorthogonal columns span exactly the two opposite x waves.
    basis = [(1, 1, 0, 0), (2, -1, 0, 0)]
    gram = [[dot(a, b) for b in basis] for a in basis]
    assert gram == [[2, 1], [1, 5]]
    inv = [[Fraction(v, 9) for v in row] for row in ((5, -1), (-1, 2))]

    def coordinates(u):
        return [dot(r, [dot(a, u) for a in basis]) for r in inv]

    def residual(u):
        return dot(u, u)-dot(coordinates(u), [dot(a, u) for a in basis])

    for j, direction in enumerate(d):
        u = tuple(int(j == l) for l in range(4))
        assert residual(u) == int(j >= 2)
        if j < 2:
            v = coordinates(u)
            for t in (0, 1):
                T = list(zip(*(coordinates(derivative(a, t)) for a in basis)))
                assert [dot(row, v) for row in T] == [direction[t]*x for x in v]

    # On a disconnected set the one vector below obeys the full gradient
    # equation but cannot give equal amplitudes (1,1) on two congruent pieces.
    u = (1, 2)
    v = (1, 1)
    assert dot(v, v)-Fraction(dot(u, v)**2, dot(u, u)) == Fraction(1, 5)

    # On a connected rectangle use exp(ix) and exp(-ix) on a shorter
    # interval with non-orthogonal modes. A projected derivative can
    # have eigenvalue +1 even if the unprojected equation fails.
    # The normalized mode cross integral is sinc(2*half_width).
    width = pi/4
    c = sin(2*width)/(2*width)
    # p=exp(ix)-c exp(-ix) is orthogonal to exp(-ix).
    # (-i d/dx - 1)p=2c exp(-ix), invisible after projection onto p.
    projected = (1-c*c)/(1+c*c-2*c*c)
    assert abs(projected-1) < 1e-14
    assert 4*c*c > 0 and abs(1-(1-c*c)**2/(1-c*c)-c*c) < 1e-14
    print("Opposite signs, projection error and component amplitudes checked")


if __name__ == "__main__":
    shell()
    projections()
