"""Checks on two exact Helmholtz waves with k^2 = alpha^2+beta^2.
Run with Python 3 and mpmath.
"""
import mpmath as mp


def check(alpha, beta):
    def quotient(t):
        return mp.exp(-1j*beta*t)*mp.sin(beta*t)/beta

    for h in (mp.mpf("0.2"), mp.mpf("0.03"), mp.mpf("1e-6")):
        level = quotient(h)
        assert abs(mp.im(level)+beta*abs(level)**2) < mp.mpf("1e-50")
        for t in (h/3, h/2, h):
            # J_t of exp(i(alpha*s+beta*t))*(v(t)-level)
            v = quotient(t)
            dv = mp.exp(-2j*beta*t)
            current = beta*abs(v-level)**2+mp.im(mp.conj(v-level)*dv)
            assert abs(current) < mp.mpf("1e-50")
        # J_s integrated from boundary to level. Here c=1, R=1.
        integral = mp.quad(lambda t: alpha*abs(quotient(t)-level)**2, [0, h])
        exact = alpha*(h/(2*beta**2)-mp.sin(2*beta*h)/(4*beta**3))
        assert abs(integral-exact) < mp.mpf("1e-50")
    ratio = integral/mp.re(level)**3
    assert abs(ratio-alpha/3) < mp.mpf("1e-10")
    print("kappa", -beta, "cubic coefficient", mp.nstr(ratio, 16))


if __name__ == "__main__":
    mp.mp.dps = 65
    for a, b in [(3, 4), (-2, 1), (2, -3)]:
        check(mp.mpf(a), mp.mpf(b))
