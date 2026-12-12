"""Checks for all-algebraic-exterior-levels.md. Python 3 and mpmath.

The curves in the tests illustrate individual integral identities. The
tests do not assume the existence of a scattering pair with two zeros.
"""
import mpmath as mp

mp.mp.dps = 42
a = mp.mpf("0.6")
tol = mp.mpf("1e-24")


def compare(name, x, y):
    error = abs(x-y)
    print(name, "absolute error", mp.nstr(error, 5))
    assert error < tol


# U = exp(P x+y/P) - exp(Q x+y/Q) is zero at x=a^2 y.
P = mp.exp(0.83j)/a
Q = 1/(a*a*P)
N = 1/P-1/Q
rate = a*a*P+1/P
for y in (mp.mpf("1.5"), mp.mpf("4.2")):
    h = mp.quad(lambda t: mp.besselj(0, 2*a*mp.sqrt(t*(y-t))) *
                N*mp.exp(rate*t), [0, y])
    compare("zero curve integral", h, mp.exp(y/P)-mp.exp(y/Q))

# Formula (7) along two different integration rays for a curved
# characteristic graph with derivative a^2 + 0.1/sqrt(t+1).
def transform(s, angle):
    u = mp.exp(1j*angle)

    def integrand(r):
        t = u*r
        b = a*a*t + mp.mpf("0.2")*(mp.sqrt(1+t)-1)
        return u*mp.exp(-s*t-b/s+2*a*t)

    return mp.quad(integrand, [0, 1, 5, 20, mp.inf])


s = mp.mpc("2.5", "1.25")
compare("rotation in (7)", transform(s, 0), transform(s, -mp.pi/2))

# The saddle and pole coalesce. Check both the complex sign
# and the positive real part of the coefficient in (15).
for b in (mp.mpf("-1.2"), mp.mpf(0), mp.mpf("2.1")):
    c = mp.mpf("0.85")
    lhs = mp.quad(lambda u: mp.exp((-c+1j*u-1j*b)**2/2)/(c-1j*u),
                  [-mp.inf, -2, 0, 2, mp.inf])/(2*mp.pi)
    rhs = mp.quad(lambda v: mp.exp(-v*v/2+1j*b*v),
                  [0, mp.inf])/mp.sqrt(2*mp.pi)
    compare("complex identity in (15)", lhs, rhs)
    compare("real part in (15)", lhs.real, mp.exp(-b*b/2)/2)
