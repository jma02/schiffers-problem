"""Deterministic checks for the long-gap multiplicity proof."""
from math import cos, cosh, exp, pi, sin, sinh, sqrt


def probes():
    count = 0
    for rate in [-1, -.95, -.25, -.01, 0, .01, .25, 1., 3.]:
        def even(x):
            return cos(rate*x) if rate < 0 else cosh(rate*x)

        def odd(x):
            if rate == 0:
                return x
            return (sin(rate*x) if rate < 0 else sinh(rate*x))/rate

        vals = [(i+.5)/512 for i in range(512)]
        assert min(even(x) for x in vals) > .5
        assert min(odd(x)/x for x in vals) > .8
        assert abs(sum(odd(x)+odd(-x) for x in vals)) < 1e-13
        assert abs(sum(x*(even(x)-even(-x)) for x in vals)) < 1e-13
        assert sum(x*odd(x) for x in vals)/512 > .29
        assert sum(odd(x) for x in vals)/512 > .45
        count += 1
    print("Both probes checked at", count, "signed rates including zero")


def alpha(l, h):
    return sqrt(max(0, (l*pi/h)**2-1))


def beta(r, h):
    return (alpha(r, h)+alpha(r+1, h))/2


def growth():
    for r in (1, 2, 3, 5):
        for j in range(1, 401):
            h = (.5+(r+.49)*j/400)*pi
            b = beta(r, h)
            assert b > alpha(r, h)
            assert b < alpha(r+1, h)
            # Incoming side inequality must fail for a surviving low
            # exponential and outgoing side inequality for a high one.
            assert exp(-2*alpha(r, h)) > exp(-2*b)
            assert exp(2*alpha(r+1, h)) > exp(2*b)
        assert alpha(r+1, (r+1)*pi) == 0
    print("Rate separation: 1600 sections, 4 endpoint degeneracies")


def arcs():
    n = 800
    rates = [beta(1, pi*(1+.35*cos(2*pi*i/n))) for i in range(n)]
    pos = [0.]
    for x in rates:
        pos.append(pos[-1]+x)
    d = [min(x, pos[-1]-x) for x in pos[:-1]]
    orientations = set()
    for i in range(100, n-100):
        direction = 1 if pos[i] <= pos[-1]/2 else -1
        orientations.add(direction)
        for z in range(-50, 51):
            j = i+direction*z
            bound = direction*(pos[j]-pos[i])
            assert d[j]-d[i] <= bound+1e-11
    assert len(orientations) == 2
    print("Signed arc estimate: 60600 windows, both orientations")


if __name__ == "__main__":
    probes()
    growth()
    arcs()
