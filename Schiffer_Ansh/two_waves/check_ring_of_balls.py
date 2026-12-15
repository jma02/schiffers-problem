"""Deterministic checks of the separation and shell estimates."""
from itertools import combinations
from math import cos, dist, pi, sin, sqrt


def shrink(centers, radii, central_distances, steps=120):
    r = list(radii)
    for _ in range(steps):
        nxt = []
        for i, c in enumerate(centers):
            d = min([central_distances[i]] +
                    [dist(c, z) - r[j] for j, z in enumerate(centers) if j != i])
            assert d > radii[i]
            nxt.append(radii[i] ** 2 / d)
        assert all(x <= y + 2e-14 for x, y in zip(nxt, r))
        r = nxt
    return r


def check_threshold():
    spacing = 4 / sqrt(3)
    r = shrink([(0, 0), (spacing, 0)], [1, 1], [10, 10])
    assert abs(max(r) - 1 / sqrt(3)) < 1e-13
    assert spacing + 1e-14 >= 2 * sum(r)
    # The first reflection alone misses this threshold.
    assert 4 / (spacing - 1) > spacing
    for lam in [sqrt(3), 2, 5, 40]:
        for j in range(1, 41):
            b = j / 40
            d = lam + b / lam
            x, y = shrink([(0, 0), (0, d)], [1, b], [lam, 2 * lam * b])
            assert x <= 1 / lam + 1e-14 and y <= b / lam + 1e-14
            assert 2 * (x + y) <= d + 1e-14


def check_ring(n):
    R = 0.8 / sin(pi / (2 * n))
    red = [(R * cos(2 * pi * j / n), R * sin(2 * pi * j / n))
           for j in range(n)]
    blue = [(-x, -y) for x, y in red]
    assert min(dist(c, z) for c, z in combinations(red, 2)) > 3
    assert R - 1 > 2
    r = shrink(red, [1] * n, [R - 1] * n, steps=25)
    assert max(r) <= 0.5
    for c in red:
        # Two neighbors cover the polygon edges with the original disks.
        assert sum(dist(c, z) <= 2 for z in blue) == 2
        assert all(dist(c, z) > 2 * max(r) for z in blue)
    print(n, "per array, center radius", round(R, 5),
          "largest reduced radius", round(max(r), 6))


def check_shell():
    for n in [2, 3, 4, 10]:
        for lam in [3, 4, 8, 32, 128]:
            a = 1.0
            inner = a * (1 - 2 / lam)
            potential = (n - 1) * (n - 3) / 4
            estimate = pi**2 / (a - inner)**2 + min(0, potential) / inner**2
            assert abs(estimate - (pi**2 * lam**2 / 4
                                  + min(0, potential) / inner**2)) < 1e-8
            assert estimate > lam**2


if __name__ == "__main__":
    check_threshold()
    for n in [7, 11, 31]:
        check_ring(n)
    check_shell()
    print("Separation, contraction, ring geometry and shell constants passed.")
