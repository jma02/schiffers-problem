"""Verify the square-root splitting of an angular-mode Neumann disk wall."""

import math

from soft_singular_library_test import j, y


def derivative(function, order, point):
    return (function(order - 1, point) - function(order + 1, point)) / 2


def nearby_walls(order, excess):
    scale = math.pi * order / 2
    jp, yp = derivative(j, order, order), derivative(y, order, order)
    j0, y0 = j(order, order), y(order, order)

    def radial_trace(s):
        dj, dy = derivative(j, order, s), derivative(y, order, s)
        return scale * ((yp - excess * y0) * dj + (-jp + excess * j0) * dy)

    def root(left, right):
        if radial_trace(left) * radial_trace(right) >= 0:
            return None
        for _ in range(52):
            mid = (left + right) / 2
            if radial_trace(left) * radial_trace(mid) > 0:
                left = mid
            else:
                right = mid
        return (left + right) / 2

    distance = 2 * math.sqrt(order * abs(excess))
    return root(order - distance, order), root(order, order + distance)


if __name__ == "__main__":
    m = 2
    for h in [1e-2, 1e-3, 1e-4, 1e-5]:
        left, right = nearby_walls(m, h)
        speed = (right - left) / (2 * math.sqrt(h))
        print(f"k-1={h:.0e}    kr-={left:.9f}    kr+={right:.9f}"
              f"    half-splitting/sqrt(k-1)={speed:.8f}")
        assert abs(speed - math.sqrt(m)) < 0.02
        assert nearby_walls(m, -h) == (None, None)
