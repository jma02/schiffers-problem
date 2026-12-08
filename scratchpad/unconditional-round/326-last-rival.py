"""Certify the two incompatible angular lifts on a three-window reporting disk."""

import sys
from fractions import Fraction as F
from math import factorial
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from disk_equator import I, PI, series, usqrt


def scaled_bessel(order, radius):
    # n! (2/r)^n J_n(r). Successive absolute term ratios in the tail are < 1/2.
    terms = 12
    coefficient = lambda k: F(factorial(order), factorial(k) * factorial(order + k))
    assert radius.hi**2 < 2 * (terms + 1) * (terms + order + 1)
    return series([(-1)**k * coefficient(k) for k in range(terms)],
                  radius.sq() * F(1, 4), coefficient(terms))


def verify():
    pi = I(*PI)
    b = F(119, 50)
    inner, outer = F(1399, 1000), F(1401, 1000)
    dr = I(inner, outer)
    ratio = dr / b
    half_width = F(1, 1000)
    separation = F(1, 8)
    n_max = 24
    root_half = I(F(1, 2) / usqrt(F(1, 2)), usqrt(F(1, 2)))
    assert root_half.lo**2 <= F(1, 2) <= root_half.hi**2
    cosines = [I(1), root_half, I(0), -root_half, I(-1), -root_half, I(0), root_half]
    bound = 2 * ratio.hi**(n_max + 1) / (1 - ratio.hi)
    assert b*b < 2*(n_max+2)
    boxes = []
    for step in (-2, 0, 1):  # The angle interval is step*pi/4 +/- half_width.
        heights = [I(-bound, bound), I(-bound, bound)]
        power = I(1)
        for n in range(1, n_max + 1):
            power *= ratio
            gain = power * scaled_bessel(n, dr) / scaled_bessel(n, I(b))
            angular_error = I(-n * half_width, n * half_width)
            cosine = cosines[n*step % 8] + angular_error
            sine = cosines[(2 - n*step) % 8] + angular_error
            if n % 2:
                heights[0] += gain * cosine * (I(F(4, 4-n*n)) / pi)
            else:
                heights[1] += gain * cosine * (I(F(2, n*n-1)) / pi)
            if n == 2:
                heights[0] += gain * sine * F(1, 2)
            if n == 1:
                heights[1] += gain * sine * F(1, 2)
        boxes.append(heights)

    for i in range(2):
        values = sorted((row[i] for row in boxes), key=lambda value: value.lo)
        assert all(b.lo - a.hi > separation for a, b in zip(values, values[1:]))
    # j_{1,1}>3: its alternating series is positive on (0,3], by the
    # four-term lower polynomial in x=r^2/4. Its derivative is negative there.
    assert 1 - F(9, 8) + (F(9, 4)**2)/12 - (F(9, 4)**3)/144 > 0
    assert -F(1, 2) + F(9, 4)/6 < 0
    gap = 9 / b**2 - 1
    area = (outer**2 - inner**2) * half_width
    floor = gap * area * (separation / 2)**2
    assert floor > F(1, 10**8)
    for j, box in enumerate(boxes):
        print(f"Angular window {j + 1}, lifted intervals",
              [(round(float(v.lo), 5), round(float(v.hi), 5)) for v in box])
    print("Projected energy exceeds 1/100000000.")


if __name__ == "__main__":
    verify()
