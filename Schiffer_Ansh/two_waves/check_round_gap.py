"""Geometric checks for a-round-gap-with-any-number-of-holes.md.

Use exact real points of circles centered on the real axis.
None of these checks assumes a numerically computed Helmholtz field.
"""
from fractions import Fraction as F
from itertools import product

INF = None


def invert(x, circle):
    c, a = circle
    if x is INF:
        return c
    if x == c:
        return INF
    return c + a*a/(x-c)


def act(word, x, circles):
    for i in reversed(word):
        x = invert(x, circles[i])
    return x


def validate(circles):
    c, a = circles[0]
    for i, (z, r) in enumerate(circles[1:], 1):
        assert abs(z-c) + r < a
        for w, t in circles[1:i]:
            assert abs(z-w) > r+t
    for circle in circles:
        for x in (INF, F(0), F(2), F(-7, 9), circle[0], circle[0]+circle[1]):
            assert invert(invert(x, circle), circle) == x


def check_addresses():
    count = 0
    for digits in range(1, 10):
        for address in product(range(3), repeat=digits+1):
            if any(a == b for a, b in zip(address, address[1:])):
                continue
            g = address[:-1]
            extra = next(j for j in range(3) if j not in address[-2:])
            g += (extra,)
            if extra == address[0]:
                g += (next(j for j in range(3) if j not in (extra, address[0])),)
            new = g + address
            assert new[:digits] == address[:digits]
            assert new[digits] != address[digits]
            assert all(a != b for a, b in zip(new, new[1:]))
            count += 1
    print(count, "finite address extensions verified")


def check_two_cases():
    outer = F(0), F(1)
    right = F(2, 3), F(1, 8)
    finite = (outer, (F(-1, 2), F(1, 4)), right)
    validate(finite)
    z = act((0,), INF, finite)
    assert abs(z) < 1 and all(abs(z-c) > a for c, a in finite[1:])
    # Infinity has address 010101... in the second geometry.
    infinite = (outer, (F(0), F(1, 4)), right)
    validate(infinite)
    assert act((0, 1), INF, infinite) is INF
    for n in range(1, 15):
        g = (0, 1)*n + (2,)
        assert act(g, INF, infinite) == 16**n * right[0]
        # The corresponding terminal tail has finite limit with a
        # reciprocal-distance error, even for an arbitrarily long word.
        s = F(10)**(3*n)
        error = act(g, s, infinite) - act(g, INF, infinite)
        assert error * (s - right[0]) == 16**n * right[1]**2
        assert act(g[::-1], act(g, s, infinite), infinite) == s
    print("finite tile and limit set examples passed through word length", len(g))


if __name__ == "__main__":
    check_addresses()
    check_two_cases()
