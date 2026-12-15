"""Deterministic finite-dimensional checks for two-hidden-modes-from-above.md."""
from fractions import Fraction as F
from itertools import product


def phases():
    for p, q in product(range(-4, 5), repeat=2):
        if p == q == 0:
            continue
        # An upper band of rank one always misses a real phase.
        assert p*(-q) + q*p == 0
        # A scaled rotation has both singular values growing as m.
        for m in (3, 7, 31):
            y1, y2 = m*(3*p-4*q), m*(4*p+3*q)
            assert y1*y1+y2*y2 == 25*m*m*(p*p+q*q)


def multiply(A, x, y):
    return sum(a*b*c for row, a in zip(A, x) for b, c in zip(row, y))


def projection():
    # Coordinates are a lower mode, an upper mode and the remaining field.
    # The energy is diagonal on the first two coordinates. The total field
    # tests to zero against each of them. Entries use unnormalized data.
    for m in (4, 16, 64, 256):
        gap = F(1, m*m)
        A = ((-1, 0, 1), (0, gap, -gap*m), (1, -gap*m, 0))
        u, low, up = (1,m,1), (1,0,0), (0,m,0)
        r, d = (0,m,1), (0,0,1)
        assert multiply(A,u,low) == multiply(A,u,up) == 0
        assert multiply(A,u,u) == 0
        assert multiply(A,r,r) == multiply(A,u,u)+multiply(A,low,low)
        assert multiply(A,r,up) == 0
        assert multiply(A,d,d) == multiply(A,r,r)+multiply(A,up,up)
        relative_l2_squared = F(1, m*m+1)
        relative_h1_squared = (multiply(A,d,d)+6)*relative_l2_squared
        assert relative_h1_squared <= 6*gap
        print(m, float(gap), float(relative_h1_squared))


if __name__ == "__main__":
    phases()
    projection()
    print("phase, projection and energy checks passed")
