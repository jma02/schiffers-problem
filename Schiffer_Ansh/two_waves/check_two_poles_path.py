"""Checks for two-poles-on-a-path-through-the-gap.md. Requires mpmath.

The contour and remainder calculations test exact local identities.
They do not assume the existence of any pair with identical data.
"""
from fractions import Fraction as F
import mpmath as mp

mp.mp.dps = 45


def compare(label, x, y):
    error = abs(x-y)
    print(label, mp.nstr(error, 6))
    assert error < mp.mpf("1e-30")


def example():
    a = F(1, 2)
    bound = 2*a**4*F(101, 100)+2/F(49, 100)**3+2/F(199, 100)**3
    assert bound < 18
    assert 1-F(1, 1000)*(2/a**3+2/(3+a)**3) > 0
    rho = a**2
    # A_+, A_- with their common epsilon removed.
    A, B = a**6, a**-2
    assert A/(rho**2*B) == rho**2
    for sign in (-1, 1):
        lam = sign*rho
        assert lam/rho == sign
        assert lam*rho == sign*rho**2
        assert 0 < abs(lam*rho) < 1
    print("Example divided differences", float(bound), "rho", float(rho))


def contour():
    x = mp.mpc("1.4", "-0.7")
    v = mp.mpc("2.15", "0.32")
    # The trace e^v-1 contributes its derivative e^v.
    integral = v*mp.quad(lambda u: mp.exp(v*u)*mp.besseli(
        0, 2*mp.sqrt(x*v*(1-u))), [0, 1])

    def circle(theta):
        t = mp.mpf("0.67")*mp.exp(1j*theta)
        return mp.exp(t*x+v/t)*t/(1-t)

    value = mp.quad(circle, [-mp.pi, 0, mp.pi])/(2*mp.pi)
    compare("Vertical trace vs contour error", integral, value)


def aligned():
    for b in (mp.mpf("-2.15"), mp.mpf(0), mp.mpf("0.6")):
        c = mp.mpf("0.8")
        left = mp.quad(lambda u: mp.exp((-c+1j*u+1j*b)**2/2)/(c-1j*u),
                       [-mp.inf, -3, 0, 3, mp.inf])/(2*mp.pi)
        right = mp.quad(lambda s: mp.exp(-s*s/2-1j*b*s), [0, mp.inf])
        right /= mp.sqrt(2*mp.pi)
        compare("Swapped Gaussian error", left, right)
        compare("Real part error", left.real, mp.exp(-b*b/2)/2)


def remainder():
    # A slit with constant jump on [1/2,1], with the initial value removed.
    # r(v) = (e^v-e^(v/2))/v - 1/2.
    for s in (mp.mpc("1.3", "0.4"), mp.mpf("2.5")):
        def integrand(v):
            return mp.exp(-(s-1)*v)*(-mp.expm1(-v/2))/v-mp.exp(-s*v)/2

        actual = mp.quad(integrand, [0, 1, 5, mp.inf])
        compare("Logarithmic slit transform error", actual,
                mp.log((s-mp.mpf("0.5"))/(s-1))-1/(2*s))


if __name__ == "__main__":
    example()
    contour()
    aligned()
    remainder()
