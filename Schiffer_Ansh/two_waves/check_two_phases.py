"""Exact arithmetic checks for two-phases-confine-the-whole-list.md.

Run with Python 3. No third-party modules are required. These checks
address the elementary geometry and margins of the proof, not the PDE.
"""

from fractions import Fraction as F
from itertools import product


def dot(v, w):
    return sum(a * b for a, b in zip(v, w))


def diff(v, w):
    return tuple(a - b for a, b in zip(v, w))


def unit_points(n):
    # Inverse stereographic projection of rational points, plus its pole.
    yield (1,) + (0,) * (n - 1)
    for coords in product((-2, -1, 0, 1, 2), repeat=n - 1):
        q = dot(coords, coords)
        yield (F(q - 1, q + 1),) + tuple(F(2*x, q + 1) for x in coords)


def determinants(n):
    theta = (1,) + (0,) * (n - 1)
    points = list(unit_points(n))
    assert all(dot(v, v) == 1 for v in points)
    count = 0
    for d1, d2 in product(points, repeat=2):
        if d1 == d2:
            continue
        h1, h2 = 1 - d1[0], 1 - d2[0]
        v = tuple(h1*b - h2*a for a, b in zip(diff(d1, theta), diff(d2, theta)))
        assert dot(v, theta) == 0
        delta = diff(d1, d2)
        assert dot(v, v) == h1 * h2 * dot(delta, delta)
        count += 1
    return count


def margins():
    kappa, alpha, beta = F(1, 10**5), F(1, 100), F(1, 1000)
    lam = kappa / 32
    # delta/m <= 2, and m/delta <= 1/(1-kappa) in the second case.
    assert 2 * lam < F(1, 20)
    assert max(alpha, beta / (1-kappa)) < F(1, 20)
    # Lower bounds divided by delta^2 r.
    both = kappa * lam / 4 - lam**2
    radial = (alpha/2 - beta - beta**2) / (1+kappa)**2
    tangential = (beta**2/3 - kappa*beta - kappa**2*alpha/2) / (1+kappa)**2
    assert min(both, radial, tangential) > F(1, 10**13)
    print("All boundary margins exceed 1e-13 times delta^2 r.")


if __name__ == "__main__":
    margins()
    for dimension in (2, 3, 4):
        print(dimension, "dimensions,", determinants(dimension), "ordered pairs verified.")
