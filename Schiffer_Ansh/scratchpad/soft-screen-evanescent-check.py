"""Strict interval margins in the physical ka=1/2 screen rejection experiment."""

from fractions import Fraction as Q


def check_ball_sector():
    x = Q(1, 2)
    cosine_lower = 1 - x**2 / 2
    sine_lower = x - x**3 / 6
    assert sine_lower * cosine_lower > Q(2, 5)
    forward_upper = x / ((1 - x**2) * cosine_lower)
    assert forward_upper == Q(16, 21)
    assert 2 * Q(1, 2) == 1  # min radius times cos(pi/3)
    assert 19**2 < 20**2 - 1
    assert 2**2 > 2**2 - 1
    sector_lower = Q(2, 5)**2 * (19 - 2) / 3
    assert sector_lower == Q(68, 75)
    assert sector_lower > forward_upper
    print(f"scaled sector energy > {sector_lower}; forward budget <= {forward_upper}")
    print(f"strict rejection margin > {sector_lower - forward_upper}")


if __name__ == "__main__":
    check_ball_sector()
