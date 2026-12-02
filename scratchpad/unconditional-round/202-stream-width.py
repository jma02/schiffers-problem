"""Exact arc-flux coefficients for the reciprocal unitary angular-channel example."""

from fractions import Fraction as F


def arc_flux(m):
    """Return a,b with limiting excess stream height a+b/pi on [pi/4,3pi/4]."""
    signs = [(1, 0), (0, -1), (-1, 0), (0, 1)]
    twice_q = []
    for n in range(-m, m + 1):
        re, im = signs[abs(n) % 4]
        twice_q.append((re - 1, im))
    norm = F(sum(re*re + im*im for re, im in twice_q), 4)
    correction = F(0)
    for j in range(2, 2*m + 1, 4):
        autocorrelation = F(sum(a*c + b*d for (a, b), (c, d) in
                                zip(twice_q[j:], twice_q)), 4)
        # sin(3*pi*j/4) - sin(pi*j/4) is -2 or +2 at these indices.
        difference = -2 if j % 8 == 2 else 2
        correction += 4 * autocorrelation * F(difference, j)
    return norm, correction


if __name__ == "__main__":
    for modes in (32, 64, 128, 256):
        norm, corr = arc_flux(modes)
        # 3 < pi < 22/7 suffices at each displayed size.
        lower = norm + min(corr/3, corr*F(7, 22))
        assert norm == modes and lower > F(2*modes, 5)
        print(f"m={modes}: scattered coefficient norm squared = {norm}, "
              f"limiting stream-height increment > {2*modes}/5.")
