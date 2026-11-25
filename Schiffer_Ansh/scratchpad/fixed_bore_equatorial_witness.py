"""Exact checks for k=1, inner radius 10, outer radius 100, and an equatorial bore."""

from fractions import Fraction as F
from math import factorial


def check_cavity():
    radius = F(10)
    degree = 90
    sin_value = sum((-1) ** ((j - 1) // 2) * radius**j / factorial(j)
                    for j in range(1, degree + 1, 2))
    cos_value = sum((-1) ** (j // 2) * radius**j / factorial(j)
                    for j in range(0, degree + 1, 2))
    tail = radius ** (degree + 1) / factorial(degree + 1)
    prev = sin_value / radius
    curr = sin_value / radius**2 - cos_value / radius
    prev_error = tail / radius
    curr_error = tail / radius**2 + tail / radius
    assert abs(prev) > prev_error and abs(curr) > curr_error
    lower = min(abs(prev) - prev_error, abs(curr) - curr_error)
    for ell in range(1, 9):
        ratio = F(2 * ell + 1, radius)
        prev, curr = curr, ratio * curr - prev
        prev_error, curr_error = curr_error, ratio * curr_error + prev_error
        assert abs(curr) > curr_error
        lower = min(lower, abs(curr) - curr_error)
    # At degree l >= 10 the angular potential l(l+1)/r^2 alone exceeds 1.
    return lower


def check_outer_phase():
    z = 100
    last = 310
    scale = 2**90
    # H_l = z exp(-iz) h_l^(1)(z). Degree zero and one are exact.
    hankel = [(F(0), F(-1)), (F(-1), F(-1, z))]
    legendre = [F(1), F(0)]
    for ell in range(1, last):
        a = F(2 * ell + 1, z)
        re, im = hankel[-1]
        re_prev, im_prev = hankel[-2]
        hankel.append((a * re - re_prev, a * im - im_prev))
        legendre.append(-F(ell, ell + 1) * legendre[-2])

    low = [[0, 0], [0, 0]]
    for ell, (re, im) in enumerate(hankel):
        norm2 = re * re + im * im
        # i**ell / H_l, omitting the common nonzero factor in Q and Q'.
        phase_re, phase_im = [(re, -im), (im, re), (-re, im), (-im, -re)][ell % 4]
        derivative = ell * legendre[ell - 1] if ell else F(0)
        for row, harmonic in enumerate((legendre[ell], derivative)):
            weight = (2 * ell + 1) * harmonic / norm2
            low[row][0] += (scale * weight * phase_re).__floor__()
            low[row][1] += (scale * weight * phase_im).__floor__()
    re, im = hankel[-1]
    re_prev, im_prev = hankel[-2]
    assert re * re + im * im >= 4 * (re_prev * re_prev + im_prev * im_prev)
    assert F(2 * last + 1, z) >= F(5, 2)
    # Reverse triangle and the real three-term recurrence now double |H_l| at each step.
    # |P_l(0)| <= 1 and |P'_l(0)|=l |P_(l-1)(0)| <= l.
    tail = F(2 * last**2 + 9 * last + 14, max(abs(re), abs(im)))

    def bounds(row, column):
        start = F(low[row][column], scale)
        return start - tail, start + F(last + 1, scale) + tail

    def product(x, y):
        values = [a * b for a in x for b in y]
        return min(values), max(values)

    positive = product(bounds(0, 0), bounds(1, 1))
    negative = product(bounds(0, 1), bounds(1, 0))
    determinant = positive[0] - negative[1], positive[1] - negative[0]
    assert determinant[0] > 0 or determinant[1] < 0
    return determinant


if __name__ == "__main__":
    lower = check_cavity()
    determinant = check_outer_phase()
    print("Minimum absolute j_l(10), 0 <= l <= 9, certified above", float(lower))
    print("Scaled equatorial phase determinant lies between integers",
          determinant[0].__floor__(), determinant[1].__ceil__())
