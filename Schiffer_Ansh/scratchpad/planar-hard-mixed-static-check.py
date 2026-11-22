"""Exact checks of the two componentwise static trace discriminants."""

from fractions import Fraction as Q


def mixed_bipolar(modes):
    # c_m = sinh(m log 2) / [m cosh(2m log 2)].
    def c(m):
        two_m = Q(2)**m
        return (two_m - 1 / two_m) / (m * (two_m**2 + two_m**-2))

    assert c(1) == Q(6, 17)
    curvature = sum(2 * m**2 * c(m) for m in range(1, modes + 1))
    remainder = Q(2 * (modes + 2), 2**modes)
    lower, upper = 2 * curvature**2, 2 * (curvature + remainder)**2
    assert Q(288, 289) < lower < upper
    print(f"mixed bracket in [{float(lower):.11f}, {float(upper):.11f}]")
    assert upper - lower < Q(1, 10**7)


def hard_disk():
    # Check the polynomial identity after dividing by a³ sin(theta).
    for cosine_squared in (Q(0), Q(1, 9), Q(1, 2), Q(5, 6), Q(1)):
        cos_two = 2 * cosine_squared - 1
        first = -2
        mixed = -4 * cos_two + 4 * cosine_squared
        assert first + mixed == -2 * cos_two
    print("all-hard disk value at pi/2 is 2*a**3")


if __name__ == "__main__":
    mixed_bipolar(42)
    hard_disk()
