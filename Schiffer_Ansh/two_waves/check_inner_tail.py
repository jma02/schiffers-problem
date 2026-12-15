"""Finite checks for a-tail-test-at-the-inner-circle.md. Standard library."""
from cmath import log as clog
from math import atan2, cos, exp, log, pi, sin, tan


def first_term():
    lo, hi = 2.0, 0.0
    samples = 0
    for j in range(4, 45):
        theta = 2.0**(-j)
        for i in range(1, 41):
            s = theta**2 * i/40
            a = 1 - exp(-s)*complex(cos(theta), -sin(theta))
            direct = (1j/(a*(4-clog(a)))).real
            alpha = atan2(a.imag, a.real)
            ell = 4-log(abs(a))
            formula = (ell*sin(alpha)-alpha*cos(alpha))/(abs(a)*(ell**2+alpha**2))
            assert abs(formula/direct-1.0) < 1.e-12
            scaled = direct*theta*(4-log(theta))
            lo, hi = min(lo, scaled), max(hi, scaled)
            samples += 1
    assert 0.8 < lo and hi < 1.1
    print("Scaled inner term:", samples, "samples, range", lo, hi)


def mass():
    # Poisson mass of [-h/2,h/2] evaluated at exp(-h) in the disk.
    values = []
    for j in range(40):
        h = 2.0**(-j)
        r = exp(-h)
        values.append(2/pi*atan2((1+r)*tan(h/4), 1-r))
    print("Minimum sampled Poisson mass:", min(values))
    assert min(values) > 0.29


if __name__ == "__main__":
    first_term()
    mass()
