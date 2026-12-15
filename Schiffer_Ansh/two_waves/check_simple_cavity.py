"""Finite checks for the simple-resonance obstruction. Standard library."""
from itertools import product
from math import comb, factorial


def rotation_and_graph():
    vals = [complex(x, y) for x, y in product(range(-2, 3), repeat=2)]
    n = 0
    for proj in vals:
        c = 1.0 if proj == 0 else 1j*proj.conjugate()/abs(proj)
        assert abs(abs(c)-1) < 1.e-14 and abs((c*proj).real) < 1.e-14
        for t, r in product((0.3+1j, -2j, 1.25), (0.1, -0.2+0.1j, 1.e-5j)):
            gamma = -r/(t-r)
            for a, b in product(vals[::3], vals[::4]):
                first, second = a+t*b, a+r*b
                assert abs((c*(a-gamma*first)).real-(c*t/(t-r)*second).real) < 1.e-12
                n += 1
    print(n, "projection and graph tests")


def estimates():
    n = 0
    for N in range(1, 50):
        for j in range(1, N+1):
            for ell in range(1, j+1):
                assert comb(j, ell)*factorial(ell) <= N**ell
                n += 1
    for m in range(2, 50):
        for q in range(2, m+1):
            for ell in range(m-q+1):
                cost = comb(m-q, ell)*factorial(ell)*factorial(m-ell)
                assert cost <= factorial(m)
                n += 1
    print(n, "factorial inequalities")


def rectangle():
    # For a rectangle with sides pi, pi / 2**(1/4), represent
    # m^2 + sqrt(2) n^2 by its two exact rational coefficients.
    indices = list(product(range(1, 101), repeat=2))
    spectrum = [(i*i, j*j) for i, j in indices]
    assert len(set(spectrum)) == len(indices)
    square = [i*i+j*j for i, j in indices]
    assert square.count(2) == 1 and square.count(5) == 2
    print(len(indices), "distinct irrational-rectangle modes. Square multiplicities at 2 and 5:",
          square.count(2), square.count(5))


if __name__ == "__main__":
    rotation_and_graph()
    estimates()
    rectangle()
