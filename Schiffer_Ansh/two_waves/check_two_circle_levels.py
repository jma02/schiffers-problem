"""Finite algebraic and scale checks for two supporting circles."""
from fractions import Fraction
from itertools import product
from math import cos, sin, pi, sqrt


def reduced(word):
    stack = []
    for j in word:
        if stack and j == stack[-1]:
            stack.pop()
        else:
            stack.append(j)
    return tuple(stack)


def pole(word):
    # Pole of a composition is the image of infinity by its inverse.
    p = None
    for c in reversed(word):
        p = Fraction(c) if p is None else c + Fraction(1, p-c)
    return p


def test_poles():
    values = []
    for n in range(1, 73):
        for c in (-3, 3):
            word = tuple(c*(-1)**j for j in range(n))
            p = pole(word)
            assert abs(p-c) < 1
            for k, q in values:
                # With integer centers +/-3 every common inversion
                # costs at most a factor 49 in separation. The next
                # distinct images are centers vs offsets of size >=1/7.
                assert abs(p-q) >= Fraction(1, 7 * 49**k)
            values.append((n, p))
    assert len(set(p for _, p in values)) == 144
    first = {p for n, p in values if n <= 12}
    count = 0
    for path in product((-3, 3), repeat=12):
        for i in range(13):
            steps = path[i:]
            simple = reduced(steps)
            # Use a projective calculation even at a return to infinity.
            a, b = 1, 0
            for c in reversed(steps):
                a, b = c*a+(1-c*c)*b, a-c*b
            if b:
                assert Fraction(a, b) == pole(simple)
                assert Fraction(a, b) in first
            else:
                assert not simple
            count += 1
    print(len(values), "deep points,", count, "suffixes checked")


def metric_scales():
    # Discard common r^(-2). For s <= 10(n+1) use 1 as density
    # squared bound. For larger s use 4/s^2. The ratio is O((n+1)^3).
    for n in (1, 2, 8, 30, 150, 1000):
        for s in (1, 4, n+1, 10*(1+n), 11*(1+n), 10**9):
            ratio = (1+n)*sqrt(s)*s**1.5
            if s > 10*(n+1):
                ratio *= 4/s**2
            assert ratio <= 101*(n+1)**3
        # With exponent 3, the resulting second moment costs degree 7.
        assert (n+1)**3.5 / (n+1)**6 <= 1/(n+1)**2


def angles():
    for angle in (0.01, .5, pi/2, 2.5, pi-.01, pi):
        lower = sqrt(max(0., (1-abs(cos(angle)))/2))
        for i in range(512):
            t = i*pi/256
            rate = max(abs(sin(t)), abs(sin(t-angle)))
            assert rate+1e-12 >= lower
        if angle == pi:
            assert lower == 0 and abs(sin(angle)) < 1e-14


if __name__ == "__main__":
    test_poles()
    metric_scales()
    angles()
    print("Metric exponents and angular inequalities passed.")
