"""Finite checks for linear-one-wave-enclosure.md. Python standard library."""
from fractions import Fraction as F
from math import ceil


def check_coordinates():
    # Include both axes, two signs for eta, and nonreal coordinates.
    for u in (0, 1, -1, 3+2j, 5-1j):
        for v in (0, 1, -1, 2-2j, 4+1j):
            r = (u*u + v*v)/2
            x = (u*u - v*v)/2
            y = u*v
            assert x*x + y*y == r*r
            assert r-x == v*v
            jac = u*u - (-v)*v
            assert jac == 2*r
    # The real-part margin in the complex distance.
    xi_change = 2*F(1,8) + F(1,8)**2
    eta_square_change = F(1,4)
    assert xi_change == F(17,64)
    assert (1-xi_change-eta_square_change)/2 == F(31,128)


def check_comparison():
    rho = F(999,1000)
    r = F(1,4)
    h_max = (1+rho)/(1-rho) - F(1,4)
    h_start = (1-rho*r)/(1+rho*r) - F(1,4)
    assert h_max < 2000
    assert h_start >= F(3,5)-F(1,4)
    assert 1 - 4*h_start < 0
    # |1-rho*z| >= |1-z| - (1-rho) for |z|=1.
    assert (1-rho**2)/(r-(1-rho))**2 < F(1,4)
    assert 4*h_max < 90**2
    assert 90**2 + 2**2 < 92**2 < 100**2
    assert F(1,4)-F(1,8) == F(1,8)


def check_iteration():
    progress = F(3,32)
    factor = 1+progress
    start_count = ceil(1/progress)
    tail_sum = 1/(1-1/factor)
    assert start_count == 11
    assert tail_sum == F(35,3)
    assert (start_count + tail_sum) * 100 < 2300
    # Use minimum allowed progress and exact rational arithmetic.
    for initial in (F(0), F(1,10), F(1), F(7,5)):
        a = initial
        total = 0
        for _ in range(150):
            P = max(F(1), a)
            total += 1/P
            a += progress*P
            assert total < 23
        assert a > 100000


if __name__ == "__main__":
    check_coordinates()
    check_comparison()
    check_iteration()
    print("Coordinate identities, distance margin, barrier and displacement bounds passed.")
