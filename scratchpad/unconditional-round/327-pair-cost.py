"""Check the positive margin for the free unit-ball reference in three dimensions."""

from fractions import Fraction as F
from math import factorial


def verify():
    # The alternating sine series has decreasing terms at two.
    sine_upper = sum(F((-1)**j * 2**(2*j + 1), factorial(2*j + 1))
                     for j in range(5))
    constant_density_norm_squared_over_pi = 2 - sine_upper

    # The normalized Fourier transform of the unit ball lies between
    # 1-s²/10 and 1-s²/10+s⁴/280 for 0 <= s <= 2. Both are positive.
    upper = [F(1), -F(1, 10), F(1, 280)]
    weighted_integral = sum(
        a * b * F(2**(2*(i+j)+2), 2*(i+j)+2)
        for i, a in enumerate(upper) for j, b in enumerate(upper)
    )
    native_response_squared_over_pi = F(2, 3) * weighted_integral
    g_over_pi = constant_density_norm_squared_over_pi - native_response_squared_over_pi
    pi_lower, pi_upper = F(314, 100), F(22, 7)
    assert g_over_pi * pi_lower > F(1, 2)
    # c=1/(2pi), m=1/2, M²=4pi/3 and g>1/2.
    margin = 1 / (512 * pi_upper**2)
    assert margin > F(1, 5200)
    print("Unit ball: zero-coupling gap > 1/2; integral margin > 1/5200.")


if __name__ == "__main__":
    verify()
