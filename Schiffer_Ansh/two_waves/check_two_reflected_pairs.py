"""Identity checks for two-reflected-pairs-at-one-pole.md. Requires mpmath."""
from fractions import Fraction as F
from cmath import exp
from mpmath import mp

mp.dps = 42


def phi(s):
    return 2 / (s + mp.sqrt(s * s - 4))


def derivative(s):
    return -phi(s) / mp.sqrt(s * s - 4)


def check_moment(d, m):
    # Test the gamma integral pointwise in t, with the original density
    # divided out. The final result should be t^(-m/d).
    t = mp.mpf("4.5")
    s, s0 = mp.mpf(3), mp.mpf(6)
    alpha = mp.mpf(m) / d
    z = t ** (-1 / mp.mpf(d))
    mu = mp.mpc("0.2", "0.05") * z + z * z / 10
    v0 = s0 - s + (phi(s0) - phi(s)) * mu
    tail = mp.gammainc(alpha, t * v0, mp.inf, regularized=True) / t**alpha
    coeffs = [mp.binomial(alpha - 1, j) for j in range(22)]

    def kernel(y):
        a = (s0 - s) * y**d
        w = s + a
        # Rationalize the divided difference, including at a=0.
        dd = -phi(w) * phi(s) / (1 - phi(w) * phi(s))
        series = mp.polyval(coeffs[::-1], dd * mu)
        prefactor = d * (s0 - s)**alpha * y**(m-1) / mp.gamma(alpha)
        return (prefactor * (1 + derivative(w) * mu) * series
                * mp.exp(-t * a * (1 + dd * mu)))

    err = abs(tail + mp.quad(kernel, [0, 1]) - t**(-alpha))
    assert err < mp.mpf("1e-23"), err

    # Check the sign and both derivative terms in (11).
    def amplitude(x):
        return (x + z)**2 / (1 + derivative(x) * mu)

    def density(x):
        return mp.exp(-t * (x - s + (phi(x) - phi(s)) * mu))

    rhs = mp.diff(amplitude, s) - mp.diff(lambda x: density(x) * amplitude(x), s)
    assert abs(rhs - t * (s + z)**2) < mp.mpf("1e-35")
    return err


def check_paths():
    # Targets on either side of a critical radius on one common ray.
    for omega2 in (1, -1, 1j, -1j):
        for r1 in (0.2, 0.5, 2, 4):
            r0 = 25
            out = []
            for j in range(101):
                u = j / 100
                r = ((1-u) * r0 + u * r1) * exp(0.1j * u * (1-u))
                s = r + omega2 / r
                assert abs(1 - omega2 / r**2) > 1e-6
                if j:
                    assert (out[0] - s).real > u
                    assert min(abs(s - old) for old in out) > 1e-6
                out.append(s)
    # In particular an undeformed path to 1/2 repeats the image of 2.
    assert 2 + 1/2 == 1/2 + 2


def check_family():
    def cost(d):
        return F(3*d, 10**(2*d + 3)) / F(39, 100)**(d+1)

    assert cost(2) < F(1, 1000)
    assert F(3, 2) / 39 < 1
    for d in range(2, 61):
        assert cost(d + 1) < cost(d)
        c0 = (-F(1, 10))**(-d)
        cm = (-F(1, 40))**(-d)
        assert cm == 4**d * c0
        for ell in range(0, 100):
            n = ((d-1)*ell+d-1)//d
            assert 0 <= d*n - (d-1)*ell < d


if __name__ == "__main__":
    check_paths()
    check_family()
    errors = [check_moment(d, m) for d, m in ((2, 1), (3, 2), (3, 4), (5, 7))]
    print("Maximum absolute fractional integral error", mp.nstr(max(errors), 6))
    print("Derivative, path and collar checks passed.")
