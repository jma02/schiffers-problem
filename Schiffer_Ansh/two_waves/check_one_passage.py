"""Elementary checks for one-passage-through-the-surrounding-material.md."""
from math import pi, sin, cos, sqrt
from itertools import product


def cost(p, width, ell, i, j):
    return (i*pi/width)**2 + ((j*pi/ell)**2 - 0.25)/(p+width)**2


def check_estimates():
    # Bounds enclosing the radial interval from check_center_value.py.
    assert 37.6 < 34.46 + pi
    for p in (34.46, 34.48):
        assert cost(p, pi, 2*pi, 1, 1) == 1
        assert cost(p, pi, 2*pi - 0.01, 1, 1) > 1
        assert cost(p, 3.2, pi/4, 1, 1) < 1
        assert cost(p, 3.2, pi/4, 1, 2) > 1
        assert cost(p, 3.2, pi/4, 2, 1) > 1
        for width, ell in product((pi, 3.2), (pi/4, pi, 2*pi)):
            count = sum(cost(p, width, ell, i, j) <= 1
                        for i, j in product(range(1, 3), range(1, 100)))
            print(f"p={p}, width={width:.6f}, ell/pi={ell/pi:.2f}: {count} entries")


def check_radial_identity():
    for p, width, i in product((1.2, 34.47), (0.8, 3.2), (1, 2, 7)):
        lhs = rhs = 0.0
        n = 20000
        for k in range(n):
            s = (k+0.5)/n
            r = p + width*s
            w = sin(pi*i*s)
            wr = (pi*i/width)*cos(pi*i*s)
            vr = (wr-w/(2*r))/sqrt(r)
            lhs += r*vr*vr
            rhs += wr*wr-w*w/(4*r*r)
        assert abs(lhs-rhs) <= 2e-8*lhs
    print("Radial conjugation and sign of correction passed")


if __name__ == "__main__":
    check_estimates()
    check_radial_identity()
