"""Numerical check of the axial integral (7) off the axis. Requires mpmath.

This compares to the outgoing Hankel function including the phase and
normalization fixed by the axial asymptotic. It does not test the
formal-series argument or certify the numerical integration error.
"""

import mpmath as mp

mp.mp.dps = 36
k = mp.mpf("1.7")
a = mp.mpf("2.3")
z = mp.mpf("0.85")
r = mp.sqrt(a*a+z*z)


def check(n):
    p = mp.mpf(n-1)/2

    def integrand(s):
        # t=s^2 removes the integrable singularity at the endpoint.
        t = s*s
        q = t*(t-2j*k)
        mean = mp.hyp0f1(p, -q*z*z/4)
        return (2*s**(n-2)*(t-2j*k)**(p-1)
                * mp.exp(-a*t)*mean)

    value = mp.exp(1j*k*a)*mp.quad(integrand, [0, 1, 2, 4, 6, 8])
    factor = (mp.gamma(p)*(-2j*k)**(p-1)*mp.sqrt(mp.pi*k/2)
              * mp.exp(1j*mp.pi*p/2))
    expected = factor*r**(mp.mpf("0.5")-p)*mp.hankel1(p-mp.mpf("0.5"), k*r)
    err = abs(value/expected-1)
    print(n, mp.nstr(err, 5))
    assert err < mp.mpf("1e-26")


if __name__ == "__main__":
    print("Dimension and relative error")
    for dimension in (2, 3, 4, 5, 8, 11):
        check(dimension)
