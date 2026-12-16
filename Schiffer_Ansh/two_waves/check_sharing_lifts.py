"""Checks for fixed-lifts-with-shared-poles.md (standard library)."""
from cmath import exp
from math import pi, sqrt


def projected_poles():
    count = 0
    for c_abs in [1.000001, 1.05, 1.5, 40]:
        r = min(.02, (c_abs-1)/20)
        # Triangle inequality bounds, uniform in both phases.
        small = (1/r-r)/2-1
        large = 1+(1/r+r)/2
        assert small > 2
        assert (c_abs/r-r/c_abs)/2-1 > large
        for u in range(81):
            h = r*exp(2j*pi*u/81)
            p = (h+1/h)/2
            for v in range(59):
                j = c_abs*exp(2j*pi*v/59)/h
                q = (j+1/j)/2
                assert min(abs(1+q), abs(1-q)) > max(abs(1+p), abs(1-p))
                assert min(abs(1+p), abs(1-p)) > 2
                count += 1
    print(count, "pairs of inverse angular roots passed")


def subharmonic():
    L = 10**7
    fmin, fmax = 10**6, 10**6+12
    assert pi*fmax/L < 1
    assert 2*pi**2*fmin/2-1 > 8*10**6
    assert 4*2*pi**2*fmax+1 < 8.1*10**7
    assert 140**2/(4*8*10**6) < .001
    assert 280/L+8.1*10**7/L**2 < .001
    assert 2*pi+4*pi**2/L < 10
    assert 16*pi/L+10*pi**2/L**2 < 1.e-4
    for i in range(1001):
        r = i/1000
        # r' and r'' on the transition, given r=sin^2(phi).
        first = pi*sqrt(r*(1-r))/L
        second = .5*pi**2*(1-2*r)/L**2
        assert first <= 4*sqrt(r)/L
        assert second >= -10*r/L**2
    print("Mean estimate constants and interface sign passed")


def angular_cutoff():
    sigma_arg = .713
    eps = .01
    for m in range(-5, 6):
        central_y = pi/2+m*pi-sigma_arg
        omitted_x = pi-central_y
        for j in range(-50, 51):
            angle = (omitted_x+central_y+j*eps/100-pi)/2
            assert abs(angle) < eps
    print("Omitted ray and square root shifts passed")


if __name__ == "__main__":
    projected_poles()
    subharmonic()
    angular_cutoff()
