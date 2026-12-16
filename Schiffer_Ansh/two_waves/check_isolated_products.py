"""Exact arithmetic checks for opposite-waves-and-isolated-products.md."""
from fractions import Fraction as F
from itertools import product


def points(edges):
    return set(product(edges, (-1, 1)))


def check_paths():
    # Coordinate (edge index, sign) names the two possible rates at each edge.
    count = 0
    for m in range(-50, 51):
        for extra in range(6):
            for sign in (-1, 1):
                if m >= 0:
                    end = 2 * (m // 2 + 1 + extra)
                    assert end > m
                else:
                    end = 2 * (m // 2 - extra)
                    assert end <= m
                lo, hi = sorted([0, end])
                crossed = points(range(lo, hi))
                plane = (m, sign)
                far_plane = (m + end, sign)
                # Initial difference lies entirely on the indicated side.
                initial = crossed | {plane, far_plane}
                if m >= 0:
                    assert all(i >= 0 for i, _ in initial)
                    assert all(i < end for i, _ in crossed | {plane})
                    assert far_plane[0] >= end
                else:
                    assert all(i < 0 for i, _ in initial)
                    assert all(i >= end for i, _ in crossed | {plane})
                    assert far_plane[0] < end
                for v in range(lo, hi + 1):
                    near = points(range(min(0, v), max(0, v))) | {plane}
                    far = points(range(min(end, v), max(end, v)))
                    before = v <= m if m >= 0 else v > m
                    assert near & far == ({plane} if before else set())
                count += 1
    print(count, "finite paths checked")


def check_scales():
    a = F(2, 3)
    for d in range(1, 7):
        rho = a**(2*d)
        b, c, p = F(7, 4), F(3, 2), F(9, 4)
        products = set()
        for j in range(-11, 12):
            for l in (j-1, j):
                i = min(2*j, 2*l+1)
                value = -p * (b*rho**j) * (c*rho**l)
                assert value == -p*b*c*rho**i
                assert value not in products
                products.add(value)
                for n in range(-4, 5):
                    assert value * (rho**n)**2 == -p*b*c*rho**(i+2*n)


def check_sign():
    # In the coordinates x=-xi*B/b, y=-xi*C/c take
    # B/b = w^(-D) (1 + u*w^(D/2)), C/c = w^(-D) (1 + v*w^(D/2)).
    # Direct series of R*q^2 gives -xi*(u-v)^2/2.
    for u in range(-5, 6):
        for v in range(-5, 6):
            if u == v:
                continue
            gamma = F(u-v, 2)
            xi = -F(2, (u-v)**2)
            # beta=1 is a root of the degree-two monic Hermite polynomial.
            assert -xi * F((u-v)**2, 2) == -2*xi*gamma**2 == 1
            assert -2*(-xi)*gamma**2 == -1
            # Either square-root convention gives the same constant.
            assert -2*xi*(-gamma)**2 == 1


if __name__ == "__main__":
    check_paths()
    check_scales()
    check_sign()
    print("End rescaling and sign checks passed.")
