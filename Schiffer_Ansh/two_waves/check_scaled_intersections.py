"""Deterministic checks of (5)-(7) in annulus-without-growth-bounds.md.

These are curves of the specified analytic form, not simulated obstacles.
The two parameters in (7) are independent complex variables.
"""

import mpmath as mp

mp.mp.dps = 80
a = mp.mpf("0.65")
I = mp.j
P0 = mp.mpc("0.02", "0.03")
Q0 = mp.mpc("-0.03", "0.02")


def check(name, winding, r, R, lam, M, P, Q, A, B):
    def ell(z):
        return (mp.mpc("0.2", "-0.1") + winding*z
                + P(mp.exp(z)) + Q(mp.exp(-z)))

    def curve(s):
        x = mp.log(r)
        return ell(x+s), mp.conj(ell(x-mp.conj(s)))

    turns = mp.nint(M/(2*mp.pi))
    shift = 2*mp.pi*I*turns
    center = mp.log(R)

    def system(u, v):
        z, y = curve(center+u/lam)
        z2, y2 = curve(-mp.conj(center)-v/lam)
        return (z-z2-shift)/M, (y2-y-shift)/M

    det = abs(A)**2-abs(B)**2
    initial = (mp.log(I*mp.conj(A+B)/det), mp.log(I*(A+B)/det))
    u, v = mp.findroot(system, initial, tol=mp.mpf("1e-65"))
    error = max(map(abs, system(u, v)))
    s, w = center+u/lam, mp.conj(center)+v/lam
    # Recover each actual derivative separately. Signs cancel in (5).
    b, c = [mp.diff(lambda z: curve(z)[i], s)/(M*lam) for i in range(2)]
    d, e = [mp.diff(lambda z: curve(z)[i], -w)/(M*lam) for i in range(2)]
    gap = abs(abs(b*e)-abs(c*d))
    print(name, winding, int(turns), mp.nstr(error, 5), mp.nstr(gap, 8))
    assert turns > 0 and error < mp.mpf("1e-55") and gap > mp.mpf("0.05")


if __name__ == "__main__":
    print("case winding turns scaled_error product_gap")
    for m in (0, 1):
        # Equal leading moduli at the outer rim force the inner choice.
        R = mp.mpf("1e6")
        check("polynomial", m, a, R, 3, R**3,
              lambda t: P0*t**3+Q0*t, lambda t: Q0*t**3-P0*t**2,
              P0*a**3, mp.conj(Q0)/a**3)
        R = mp.mpf(42)
        for name, b, r in (("outer", a**2, 1), ("tie", a, 1),
                           ("inner", 1, a)):
            scale = R if r == 1 else R/a
            M = abs(P0)*mp.expm1(scale)
            check(name, m, r, R, scale, M,
                  lambda t: P0*mp.expm1(t), lambda t: Q0*mp.expm1(b*t),
                  P0/abs(P0) if r == 1 else 0,
                  0 if r == 1 else mp.conj(Q0)/abs(Q0))
