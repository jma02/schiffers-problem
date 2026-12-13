"""Exact pointwise sign checks for the real-parameter flux proof."""
from fractions import Fraction as F
from itertools import combinations, product


def add(x, y):
    return tuple(a+b for a, b in zip(x, y))


def scale(r, x):
    return tuple(r*a for a in x)


def dot(x, y):
    # real part of x times conjugate y
    return sum(a*b for a, b in zip(x, y))


def check():
    values = [(F(2, 3), F(-1, 2)), (F(0), F(1)), (F(-2), F(3))]
    params = [F(i, 3) for i in range(-7, 8, 2)]
    count = 0
    signs = set()
    for (i, j, h), (b, da, db) in product(combinations(params, 3),
                                          product(values, repeat=3)):
        # Values of the locally continued pair a,b on an owner wall.
        # da and db are outward derivatives. No collinearity is assumed.
        def flux(owner):
            a = scale(-owner, b)
            p = dot(db, a) - dot(da, b)
            assert p == -dot(add(da, scale(owner, db)), b)
            return p

        def energy(owner, t):
            # Wall contribution of the normalized field for index t.
            dn = scale(1/(t-owner), add(da, scale(t, db)))
            return dot(dn, b)

        delta = 1/(j-i) - 1/(h-i)
        assert delta > 0
        assert energy(i, j) - energy(i, h) == -delta*flux(i)
        # With owner in the middle, a positive integral lowers the energy.
        if flux(j) != 0:
            assert (energy(j, h) - energy(j, i))*flux(j) < 0
        # With owner last, a positive integral raises the energy.
        if flux(h) != 0:
            assert (energy(h, j) - energy(h, i))*flux(h) > 0
        # Contribution at an h-wall to the cross term in a region owned by i.
        dn_h = scale(1/(h-i), add(da, scale(h, db)))
        w = scale((j-h)/(j-i), b)
        assert dot(dn_h, w) == delta*flux(h)
        signs.add((flux(h) > 0) - (flux(h) < 0))
        count += 1
    assert {-1, 1} <= signs
    print(count, "exact boundary and ordering checks passed")


if __name__ == "__main__":
    check()
