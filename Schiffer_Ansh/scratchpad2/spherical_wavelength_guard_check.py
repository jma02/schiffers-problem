"""Exact rational checks for the three-dimensional electrical guard 4.49."""

from fractions import Fraction as F
from math import factorial


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def mul(s, a):
    values = (s * a[0], s * a[1])
    return min(values), max(values)


def trig(x, parity):
    partial = sum((-1) ** j * x ** (2 * j + parity) / factorial(2 * j + parity)
                  for j in range(24))
    error = x ** (48 + parity) / factorial(48 + parity)
    return partial - error, partial + error


def modes(x):
    sin, cos = trig(x, 1), trig(x, 0)
    j = [mul(1 / x, sin), add(mul(1 / x**2, sin), mul(-1 / x, cos))]
    y = [mul(-1 / x, cos), add(mul(-1 / x**2, cos), mul(-1 / x, sin))]
    for n in (1, 2, 3):
        for values in (j, y):
            values.append(add(mul((2 * n + 1) / x, values[n]),
                              mul(-1, values[n - 1])))
    return j, y


def main():
    x = F(449, 100)
    j, y = modes(x)
    assert j[0][1] < 0 and all(z[0] > 0 for z in j[1:])
    assert y[4][1] < y[3][0] < y[3][1] < 0
    for n in range(3):
        assert max(abs(t) for t in y[n]) < 1000 * min(abs(t) for t in j[n])
    assert sum(F(1, factorial(j)) for j in range(6)) > F(271, 100)
    assert 2 * F(271, 100) / (x * (1 + F(10, 64**2))) > F(6, 5)
    assert F(1, 12) - F(1, 64) - F(9, 64**2) > F(1, 16)
    assert F(27, 10)**9 > 5184
    assert F(5, 2)**16 > 10 * 64**2
    print("4.49 endpoint signs, low-mode ratios and large-order constants passed.")


if __name__ == "__main__":
    main()
