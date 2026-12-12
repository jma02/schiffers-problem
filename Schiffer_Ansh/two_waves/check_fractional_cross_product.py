"""Test the differentiated Bessel cross product at nonintegral gaps.

All derivatives in the mean order keep the gap fixed. The comparisons
use numerical quadrature and are independent of the proof by continuation.
"""

import mpmath as mp

mp.mp.dps = 34


def compare(alpha, b, x, m):
    alpha, b, x = [mp.mpf(v) for v in (alpha, b, x)]
    def cross(u, v):
        return (mp.besselj(u, x)*mp.bessely(v, x)
                - mp.bessely(u, x)*mp.besselj(v, x))

    def slope(s):
        mu, nu = (s-alpha)/2, (s+alpha)/2
        return x**alpha*(cross(mu, nu-1)-cross(mu+1, nu))

    lhs = mp.diff(slope, b, m)

    def integrand(t):
        return ((-t)**m*mp.sinh(t)*mp.exp(-b*t)
                *mp.besselk(alpha-1, 2*x*mp.sinh(t)))

    rhs = (8*x**alpha*mp.sin(mp.pi*alpha)/mp.pi**2
           *mp.quad(integrand, [0, 1, 3, 5]))
    err = abs(rhs-lhs)/(1+abs(lhs))
    print(alpha, b, m, mp.nstr(lhs, 11), mp.nstr(rhs, 11), mp.nstr(err, 5))
    assert err < mp.mpf("1e-14")
    assert mp.sign(lhs) == mp.sign((-1)**m*mp.sin(mp.pi*alpha))


if __name__ == "__main__":
    print("gap order_sum derivatives Bessel integral normalized_error")
    for row in [("0.5", "-3.5", 3, 0), ("1.5", "4.25", 2, 0),
                ("2.5", "-1.5", 4, 0), ("3.5", "-2.25", 3, 1),
                ("4.5", "1.4", 5, 2)]:
        compare(*row)
